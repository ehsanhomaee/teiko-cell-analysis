"""Part 3: responders vs non-responders to miraclib in melanoma (PBMC only).

Study design matters for the choice of test. Every subject contributes three
PBMC samples (days 0, 7 and 14), so the 1,968 samples are not 1,968
independent observations. Treating them as independent (e.g. a plain
Mann-Whitney test over all samples) understates the standard errors. The
analysis therefore works at the subject level in three ways:

1. Primary test - GEE (generalized estimating equations).
   percentage ~ response + timepoint, with samples clustered by subject and
   an exchangeable working correlation. GEE gives robust (sandwich) standard
   errors that stay valid even if the correlation structure is misspecified,
   and the response coefficient is directly interpretable as the average
   difference in percentage points between responders and non-responders.
   (A linear mixed model with a random intercept per subject is the obvious
   alternative; on this data the between-subject variance is estimated at
   ~0, which puts the mixed model on the boundary of its parameter space and
   makes it fit poorly, so GEE is the more stable choice.)

2. Sensitivity check - Mann-Whitney U on one value per subject (the mean
   frequency over the subject's three samples). No distributional
   assumptions and exactly one independent observation per subject.

3. Per-timepoint Mann-Whitney U - descriptive, to show *when* any difference
   appears. Baseline (day 0) is the timepoint that matters for predicting
   response before treatment.

Five populations are tested, so p-values are corrected with the
Benjamini-Hochberg false discovery rate procedure. A population is called
significant when its BH-adjusted q-value from the primary test is < 0.05.

Finally, a cross-validated logistic regression on the five frequencies checks
whether the populations actually *predict* response (ROC AUC), which is a
different question from whether the group means differ.
"""

import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import chi2_contingency, mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

from .db import POPULATIONS, output_path, query

ALPHA = 0.05
TIMEPOINTS = [0, 7, 14]
GROUP_LABELS = {"yes": "Responder", "no": "Non-responder"}
GROUP_COLORS = {"yes": "#257de0", "no": "#f47230"}
POPULATION_LABELS = {
    "b_cell": "B cells",
    "cd8_t_cell": "CD8 T cells",
    "cd4_t_cell": "CD4 T cells",
    "nk_cell": "NK cells",
    "monocyte": "Monocytes",
}

COHORT_SQL = """
    SELECT sample, subject, population, percentage, response,
           time_from_treatment_start AS day, sex, age, project
    FROM sample_frequencies_annotated
    WHERE condition = 'melanoma'
      AND treatment = 'miraclib'
      AND sample_type = 'PBMC'
      AND response IN ('yes', 'no')
"""


def load_cohort(conn=None):
    """Long table: one row per sample x population for the Part 3 cohort."""
    return query(COHORT_SQL, conn)


def rank_biserial(x, y):
    """Effect size for Mann-Whitney: P(x > y) - P(x < y), in [-1, 1]."""
    u = mannwhitneyu(x, y).statistic
    return 2 * u / (len(x) * len(y)) - 1


def fit_gee(df, formula):
    """GEE on the percentage, samples clustered by subject (exchangeable)."""
    data = df.assign(responder=(df["response"] == "yes").astype(int),
                     male=(df["sex"] == "M").astype(int))
    model = smf.gee(
        formula,
        groups="subject",
        data=data,
        family=sm.families.Gaussian(),
        cov_struct=sm.cov_struct.Exchangeable(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return model.fit()


def _term(fit, term):
    low, high = fit.conf_int().loc[term]
    return fit.params[term], low, high, fit.pvalues[term]


def gee_test(df):
    """Responder effect on one population's percentage, adjusted for day."""
    diff, low, high, p = _term(fit_gee(df, "percentage ~ responder + C(day)"), "responder")
    return {"diff_pct_points": diff, "ci95_low": low, "ci95_high": high, "p_value": p}


def compare_groups(cohort):
    """Primary GEE test plus the subject-level Mann-Whitney check."""
    rows = []
    for pop in POPULATIONS:
        d = cohort[cohort["population"] == pop]

        per_subject = d.groupby(["subject", "response"], as_index=False)["percentage"].mean()
        resp = per_subject.loc[per_subject["response"] == "yes", "percentage"]
        nonresp = per_subject.loc[per_subject["response"] == "no", "percentage"]

        gee = gee_test(d)
        rows.append({
            "population": pop,
            "n_responders": len(resp),
            "n_non_responders": len(nonresp),
            "median_responders": d.loc[d["response"] == "yes", "percentage"].median(),
            "median_non_responders": d.loc[d["response"] == "no", "percentage"].median(),
            "diff_pct_points": gee["diff_pct_points"],
            "ci95_low": gee["ci95_low"],
            "ci95_high": gee["ci95_high"],
            "p_value": gee["p_value"],
            "mwu_subject_p_value": mannwhitneyu(resp, nonresp).pvalue,
            "rank_biserial": rank_biserial(resp, nonresp),
        })

    res = pd.DataFrame(rows)
    res["q_value"] = multipletests(res["p_value"], method="fdr_bh")[1]
    res["mwu_subject_q_value"] = multipletests(res["mwu_subject_p_value"], method="fdr_bh")[1]
    res["significant"] = res["q_value"] < ALPHA
    return res


def compare_by_timepoint(cohort):
    """Mann-Whitney at each day separately (one sample per subject per day)."""
    rows = []
    for day in TIMEPOINTS:
        for pop in POPULATIONS:
            d = cohort[(cohort["population"] == pop) & (cohort["day"] == day)]
            resp = d.loc[d["response"] == "yes", "percentage"]
            nonresp = d.loc[d["response"] == "no", "percentage"]
            rows.append({
                "day": day,
                "population": pop,
                "median_responders": resp.median(),
                "median_non_responders": nonresp.median(),
                "rank_biserial": rank_biserial(resp, nonresp),
                "p_value": mannwhitneyu(resp, nonresp).pvalue,
            })
    res = pd.DataFrame(rows)
    # 15 tests in total (5 populations x 3 days) share one correction.
    res["q_value"] = multipletests(res["p_value"], method="fdr_bh")[1]
    res["significant"] = res["q_value"] < ALPHA
    return res


def predictive_check(cohort, seed=0):
    """Cross-validated ROC AUC of a logistic regression on the 5 frequencies.

    Fitted separately at each day so each subject appears once per model.
    AUC = 0.5 means no better than a coin flip.
    """
    wide = cohort.pivot_table(
        index=["subject", "response", "day"], columns="population", values="percentage"
    ).reset_index()
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=seed)
    model = make_pipeline(StandardScaler(), LogisticRegression())

    rows = []
    for day in TIMEPOINTS:
        d = wide[wide["day"] == day]
        y = (d["response"] == "yes").astype(int)
        scores = cross_val_score(model, d[POPULATIONS], y, cv=cv, scoring="roc_auc")
        rows.append({"day": day, "n_subjects": len(d),
                     "cv_auc_mean": scores.mean(), "cv_auc_sd": scores.std()})
    return pd.DataFrame(rows)


def significance_stars(q):
    """Star code used on the plots: *** q<0.001, ** q<0.01, * q<0.05, ns otherwise."""
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return "ns"


STAR_LEGEND = ("Brackets: BH-adjusted q-value. *** q < 0.001, ** q < 0.01, "
               "* q < 0.05, ns = not significant.")


def _add_bracket(ax, x1, x2, y, text, color="#191919"):
    """Draw a significance bracket between two boxes with a label on top."""
    h = (ax.get_ylim()[1] - ax.get_ylim()[0]) * 0.02
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=color, linewidth=1)
    ax.text((x1 + x2) / 2, y + h * 1.4, text, ha="center", va="bottom", fontsize=9,
            color=color)


# Robustness check: does sex (or age, or project) explain the responder effect?
# A covariate can only bias the responder comparison if it is related both to
# response and to cell composition, so both sides are checked:
#   1. balance  - are sex / age / project distributed alike in the two groups?
#   2. adjusted - responder effect with sex, age and project added to the GEE
#   3. interaction - does the responder effect differ between men and women?
#   4. stratified  - the unadjusted model fitted in women and men separately
ADJUSTED_FORMULA = "percentage ~ responder + C(day) + male + age + C(project)"


def covariate_balance(cohort):
    """Subject-level comparison of sex, age and project between the groups."""
    subj = cohort.drop_duplicates("subject")
    resp, nonresp = subj[subj["response"] == "yes"], subj[subj["response"] == "no"]
    rows = [{
        "variable": "male (%)",
        "responders": 100 * (resp["sex"] == "M").mean(),
        "non_responders": 100 * (nonresp["sex"] == "M").mean(),
        "test": "chi-square",
        "p_value": chi2_contingency(pd.crosstab(subj["sex"], subj["response"]))[1],
    }, {
        "variable": "age (median)",
        "responders": resp["age"].median(),
        "non_responders": nonresp["age"].median(),
        "test": "Mann-Whitney U",
        "p_value": mannwhitneyu(resp["age"], nonresp["age"]).pvalue,
    }]
    for project in sorted(subj["project"].unique()):
        rows.append({
            "variable": f"{project} (%)",
            "responders": 100 * (resp["project"] == project).mean(),
            "non_responders": 100 * (nonresp["project"] == project).mean(),
            "test": "chi-square",
            "p_value": chi2_contingency(pd.crosstab(subj["project"], subj["response"]))[1],
        })
    return pd.DataFrame(rows)


def covariate_check(cohort, results):
    """Responder effect with and without covariates, and by sex."""
    unadjusted = results.set_index("population")
    rows = []
    for pop in POPULATIONS:
        d = cohort[cohort["population"] == pop]
        adj = fit_gee(d, ADJUSTED_FORMULA)
        inter = fit_gee(d, "percentage ~ responder * male + C(day)")
        female = fit_gee(d[d["sex"] == "F"], "percentage ~ responder + C(day)")
        male = fit_gee(d[d["sex"] == "M"], "percentage ~ responder + C(day)")

        a_diff, a_low, a_high, a_p = _term(adj, "responder")
        s_diff, _, _, s_p = _term(adj, "male")
        i_diff, _, _, i_p = _term(inter, "responder:male")
        f_diff, f_low, f_high, f_p = _term(female, "responder")
        m_diff, m_low, m_high, m_p = _term(male, "responder")
        rows.append({
            "population": pop,
            "unadjusted_diff": unadjusted.loc[pop, "diff_pct_points"],
            "unadjusted_ci95_low": unadjusted.loc[pop, "ci95_low"],
            "unadjusted_ci95_high": unadjusted.loc[pop, "ci95_high"],
            "unadjusted_q": unadjusted.loc[pop, "q_value"],
            "adjusted_diff": a_diff, "adjusted_ci95_low": a_low,
            "adjusted_ci95_high": a_high, "adjusted_p": a_p,
            "male_vs_female_diff": s_diff, "male_vs_female_p": s_p,
            "interaction_diff": i_diff, "interaction_p": i_p,
            "female_diff": f_diff, "female_ci95_low": f_low,
            "female_ci95_high": f_high, "female_p": f_p,
            "male_diff": m_diff, "male_ci95_low": m_low,
            "male_ci95_high": m_high, "male_p": m_p,
        })
    res = pd.DataFrame(rows)
    # Each family of 5 tests gets its own BH correction.
    for name in ["adjusted", "male_vs_female", "interaction", "female", "male"]:
        res[f"{name}_q"] = multipletests(res[f"{name}_p"], method="fdr_bh")[1]
    res["adjusted_significant"] = res["adjusted_q"] < ALPHA
    return res


def plot_covariate_check(check, path):
    """Forest plot: responder effect (95% CI) under each model, per population."""
    models = [
        ("unadjusted", "All patients, adjusted for day only", "#191919"),
        ("adjusted", "All patients, + sex, age, project", "#257de0"),
        ("female", "Women only", "#f47230"),
        ("male", "Men only", "#00b894"),
    ]
    fig, ax = plt.subplots(figsize=(10, 6))
    offsets = np.linspace(0.27, -0.27, len(models))
    for (key, label, color), off in zip(models, offsets):
        y = np.arange(len(POPULATIONS))[::-1] + off
        c = check.set_index("population").loc[POPULATIONS]
        diff = c[f"{key}_diff"]
        ax.errorbar(diff, y, xerr=[diff - c[f"{key}_ci95_low"], c[f"{key}_ci95_high"] - diff],
                    fmt="o", color=color, markersize=6, capsize=3, linewidth=1.5, label=label)
    ax.axvline(0, color="#999999", linewidth=1, linestyle="--")
    ax.set_yticks(np.arange(len(POPULATIONS))[::-1],
                  [POPULATION_LABELS[p] for p in POPULATIONS])
    ax.set_xlabel("Responder minus non-responder (percentage points, 95% CI)")
    ax.set_title("Responder effect with and without sex / age / project, and by sex",
                 loc="left", fontsize=11)
    ax.grid(axis="x", color="#e5e5e5", linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def _style_box(bp, color):
    for box in bp["boxes"]:
        box.set(facecolor=color, alpha=0.35, edgecolor=color, linewidth=1.5)
    for part in ("whiskers", "caps"):
        for line in bp[part]:
            line.set(color=color, linewidth=1.2)
    for line in bp["medians"]:
        line.set(color=color, linewidth=2)


def plot_boxplots(cohort, results, path):
    """One panel per population, responders vs non-responders (all samples)."""
    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 4.8), sharey=False)
    rng = np.random.default_rng(0)

    for ax, pop in zip(axes, POPULATIONS):
        d = cohort[cohort["population"] == pop]
        for i, group in enumerate(["yes", "no"]):
            values = d.loc[d["response"] == group, "percentage"]
            bp = ax.boxplot(values, positions=[i], widths=0.55, patch_artist=True,
                            showfliers=False)
            _style_box(bp, GROUP_COLORS[group])
            jitter = rng.uniform(-0.18, 0.18, len(values))
            ax.scatter(i + jitter, values, s=4, color=GROUP_COLORS[group], alpha=0.25,
                       linewidths=0)

        r = results.set_index("population").loc[pop]
        top = d["percentage"].max()
        bottom = d["percentage"].min()
        span = top - bottom
        ax.set_ylim(bottom - span * 0.03, top + span * 0.16)
        _add_bracket(ax, 0, 1, top + span * 0.03,
                     f"{significance_stars(r['q_value'])}  (q = {r['q_value']:.3f})")
        ax.set_title(POPULATION_LABELS[pop], fontsize=11)
        ax.set_xticks([0, 1], [GROUP_LABELS["yes"], GROUP_LABELS["no"]])
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    axes[0].set_ylabel("Relative frequency (% of total cells)")
    fig.suptitle("Melanoma, miraclib, PBMC samples: responders vs non-responders "
                 "(all timepoints)", fontsize=12)
    fig.text(0.5, 0.01, "q = GEE p-value (samples clustered by patient, adjusted for day), "
             "Benjamini-Hochberg corrected across 5 populations. " + STAR_LEGEND.split(". ", 1)[1],
             ha="center", fontsize=9, color="#666666")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_boxplots_by_day(cohort, by_day, path):
    """Same comparison split by day, to show when differences emerge."""
    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 4.8))
    offsets = {"yes": -0.18, "no": 0.18}

    for ax, pop in zip(axes, POPULATIONS):
        d = cohort[cohort["population"] == pop]
        for j, day in enumerate(TIMEPOINTS):
            for group in ["yes", "no"]:
                values = d.loc[(d["response"] == group) & (d["day"] == day), "percentage"]
                bp = ax.boxplot(values, positions=[j + offsets[group]], widths=0.32,
                                patch_artist=True, showfliers=False)
                _style_box(bp, GROUP_COLORS[group])
        # Whisker tops set the bracket height (fliers are hidden in this plot).
        q = by_day.set_index(["population", "day"])["q_value"]
        ymin, ymax = ax.get_ylim()
        span = ymax - ymin
        ax.set_ylim(ymin, ymax + span * 0.10)
        for j, day in enumerate(TIMEPOINTS):
            _add_bracket(ax, j + offsets["yes"], j + offsets["no"], ymax + span * 0.01,
                         significance_stars(q[(pop, day)]))
        ax.set_title(POPULATION_LABELS[pop], fontsize=11)
        ax.set_xticks(range(len(TIMEPOINTS)), [f"Day {t}" for t in TIMEPOINTS])
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    axes[0].set_ylabel("Relative frequency (% of total cells)")
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=GROUP_COLORS[g], alpha=0.5,
                             edgecolor=GROUP_COLORS[g]) for g in ["yes", "no"]]
    fig.legend(handles, [GROUP_LABELS["yes"], GROUP_LABELS["no"]],
               loc="upper right", frameon=False)
    fig.suptitle("Responders vs non-responders by day since treatment start", fontsize=12)
    fig.text(0.5, 0.01, "Mann-Whitney U per day (one sample per patient), Benjamini-Hochberg "
             "corrected across 15 tests. " + STAR_LEGEND.split(". ", 1)[1],
             ha="center", fontsize=9, color="#666666")
    fig.tight_layout(rect=(0, 0.04, 0.93, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def save_to_db(conn, tables):
    """Store the result tables so the dashboard reads them from the database."""
    for name, df in tables.items():
        df.to_sql(name, conn, if_exists="replace", index=False)
    conn.commit()


def run(conn):
    cohort = load_cohort(conn)
    n_subj = cohort.groupby("response")["subject"].nunique()
    print(f"\nPart 3: {cohort['sample'].nunique():,} PBMC samples from "
          f"{n_subj.sum()} melanoma patients on miraclib "
          f"({n_subj.get('yes', 0)} responders, {n_subj.get('no', 0)} non-responders)")

    results = compare_groups(cohort)
    by_day = compare_by_timepoint(cohort)
    prediction = predictive_check(cohort)
    balance = covariate_balance(cohort)
    check = covariate_check(cohort, results)

    results.to_csv(output_path("responder_comparison.csv"), index=False, float_format="%.6g")
    by_day.to_csv(output_path("responder_comparison_by_day.csv"), index=False, float_format="%.6g")
    prediction.to_csv(output_path("response_prediction_auc.csv"), index=False, float_format="%.4f")
    plot_boxplots(cohort, results, output_path("responder_boxplots.png"))
    plot_boxplots_by_day(cohort, by_day, output_path("responder_boxplots_by_day.png"))
    balance.to_csv(output_path("covariate_balance.csv"), index=False, float_format="%.6g")
    check.to_csv(output_path("covariate_adjusted_comparison.csv"), index=False, float_format="%.6g")
    plot_covariate_check(check, output_path("covariate_adjusted_effects.png"))
    save_to_db(conn, {
        "result_covariate_balance": balance,
        "result_covariate_adjusted": check,
        "result_responder_comparison": results,
        "result_responder_comparison_by_day": by_day,
        "result_response_prediction_auc": prediction,
    })

    cols = ["population", "median_responders", "median_non_responders",
            "diff_pct_points", "ci95_low", "ci95_high", "p_value", "q_value",
            "mwu_subject_q_value", "significant"]
    print(results[cols].to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    sig = results.loc[results["significant"], "population"].tolist()
    print(f"  Significant at FDR {ALPHA}: {', '.join(sig) if sig else 'none'}")
    print("  Cross-validated AUC for predicting response from the 5 frequencies:")
    for _, r in prediction.iterrows():
        print(f"    day {int(r['day']):>2}: {r['cv_auc_mean']:.3f} (sd {r['cv_auc_sd']:.3f})")
    print("  Covariate balance between responders and non-responders (subject level):")
    print(balance.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print("  Responder effect adjusted for sex, age and project "
          "(and sex x response interaction):")
    print(check[["population", "unadjusted_diff", "unadjusted_q", "adjusted_diff",
                 "adjusted_q", "interaction_q", "female_diff", "male_diff"]]
          .to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    return {"results": results, "by_day": by_day, "prediction": prediction,
            "balance": balance, "covariate_check": check}
