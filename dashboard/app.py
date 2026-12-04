"""Interactive dashboard for the Loblaw Bio cell-count analysis.

Run with `make dashboard` (or `streamlit run dashboard/app.py`). It reads the
SQLite database built by `make pipeline`; nothing is recomputed here except
lightweight filtering.
"""

import sys
from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

# Streamlit re-executes this script on every interaction but keeps imported
# modules cached for the life of the server. After a code update on a hosted
# deployment that can mix a new app.py with old analysis modules, so drop the
# project's own modules and import them fresh (third-party libraries stay cached).
for _name in list(sys.modules):
    if _name in ("analysis", "run_pipeline", "load_data") or _name.startswith("analysis."):
        del sys.modules[_name]

from analysis import subsets  # noqa: E402
from analysis.db import DB_PATH, POPULATION_COLORS, POPULATIONS, connect  # noqa: E402
from analysis.response_stats import (  # noqa: E402
    COHORT_SQL, GROUP_COLORS, GROUP_LABELS, POPULATION_LABELS, significance_stars,
)

st.set_page_config(page_title="Loblaw Bio - immune cell analysis", layout="wide")

# Make the Part 2/3/4 tabs read as the page's main navigation: larger, bold,
# boxed labels with the selected tab filled in.
st.markdown("""
<style>
/* role-based selectors work across Streamlit versions */
.stTabs [role="tablist"] {
    gap: 0.6rem;
    border-bottom: 2px solid #d9d9d9;
}
.stTabs [role="tab"] {
    height: auto;
    padding: 0.7rem 1.3rem;
    border: 1px solid #d0d7e2;
    border-bottom: none;
    border-radius: 10px 10px 0 0;
    background-color: #f2f5fa;
}
.stTabs [role="tab"] p {
    font-size: 1.2rem;
    font-weight: 700;
    color: #31445f;
}
.stTabs [role="tab"]:hover { background-color: #e3ebf7; }
.stTabs [role="tab"][aria-selected="true"] {
    background-color: #257de0;
    border-color: #257de0;
}
.stTabs [role="tab"][aria-selected="true"] p { color: #ffffff; }
.stTabs .react-aria-SelectionIndicator,
.stTabs [data-baseweb="tab-highlight"] { background-color: #257de0; }
</style>
""", unsafe_allow_html=True)

RESPONSE_COLORS = {GROUP_LABELS[k]: v for k, v in GROUP_COLORS.items()}
POP_ORDER = [POPULATION_LABELS[p] for p in POPULATIONS]


@st.cache_data
def read_sql(sql):
    with connect() as conn:
        return pd.read_sql_query(sql, conn)


# Every result table the dashboard reads. If the pipeline gains a new one, an
# older database is missing it and gets rebuilt.
RESULT_TABLES = {
    "result_responder_comparison",
    "result_responder_comparison_by_day",
    "result_response_prediction_auc",
    "result_covariate_balance",
    "result_covariate_adjusted",
}


def results_ready():
    if not DB_PATH.exists():
        return False
    with connect() as conn:
        present = {row[0] for row in conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")}
    return RESULT_TABLES <= present


# Locally `make pipeline` builds the database first. On a fresh deployment
# (e.g. the hosted copy of this app) it may not exist yet, so build it once.
if not results_ready():
    import run_pipeline

    with st.spinner("Building the database and running the analysis (first start only)..."):
        # Several sessions can get here at once; this waits for a single build
        # instead of each session rebuilding the database.
        run_pipeline.build_if_missing(results_ready)
    st.cache_data.clear()


st.title("Miraclib trial: immune cell populations")
st.caption("Loblaw Bio. Data from cell-count.csv, loaded into "
           f"`{DB_PATH.name}` by the pipeline.")

counts = read_sql("""
    SELECT (SELECT COUNT(*) FROM projects) AS projects,
           (SELECT COUNT(*) FROM subjects) AS subjects,
           (SELECT COUNT(*) FROM samples)  AS samples
""").iloc[0]
c1, c2, c3 = st.columns(3)
c1.metric("Projects", int(counts["projects"]))
c2.metric("Subjects", f"{int(counts['subjects']):,}")
c3.metric("Samples", f"{int(counts['samples']):,}")

tab2, tab3, tab4 = st.tabs([
    "Part 2: Cell frequencies",
    "Part 3: Responders vs non-responders",
    "Part 4: Baseline subset",
])


# ---------------------------------------------------------------- Part 2
with tab2:
    st.subheader("Relative frequency of each population in each sample")
    st.markdown("`percentage` = count / total_count x 100, where `total_count` is "
                "the sum of the five populations in the sample.")

    freq = read_sql("SELECT * FROM sample_frequencies_annotated")

    f1, f2, f3, f4 = st.columns(4)
    projects = f1.multiselect("Project", sorted(freq["project"].unique()))
    conditions = f2.multiselect("Indication", sorted(freq["condition"].unique()))
    treatments = f3.multiselect("Treatment", sorted(freq["treatment"].unique()))
    sample_types = f4.multiselect("Sample type", sorted(freq["sample_type"].unique()))
    sample_search = st.text_input("Sample id contains", "")

    view = freq
    for col, chosen in [("project", projects), ("condition", conditions),
                        ("treatment", treatments), ("sample_type", sample_types)]:
        if chosen:
            view = view[view[col].isin(chosen)]
    if sample_search:
        view = view[view["sample"].str.contains(sample_search.strip(), case=False)]

    st.write(f"{view['sample'].nunique():,} samples, {len(view):,} rows")
    st.dataframe(
        view[["sample", "total_count", "population", "count", "percentage"]],
        hide_index=True, width="stretch",
        column_config={"percentage": st.column_config.NumberColumn(format="%.2f")},
    )
    st.download_button(
        "Download filtered table (CSV)",
        view[["sample", "total_count", "population", "count", "percentage"]]
        .to_csv(index=False),
        file_name="cell_frequencies.csv",
    )

    st.markdown("**Per-sample cell counts and composition**")
    st.caption("Each bar is one sample. Showing every one of thousands of samples "
               "in one chart is unreadable, so this shows the first N samples of the "
               "current filter; narrow the filters or search a sample id to pick others.")
    b1, b2 = st.columns([1, 2])
    measure = b1.radio("Bar height", ["Cell count (total)", "Relative frequency (%)"],
                       horizontal=True)
    n_bars = b2.slider("Number of samples", 5, 200, 30, step=5)
    shown = view["sample"].drop_duplicates().head(n_bars)
    bars = view[view["sample"].isin(shown)].assign(
        population=lambda d: d["population"].map(POPULATION_LABELS))
    y_col = "count" if measure.startswith("Cell count") else "percentage"
    fig = px.bar(
        bars, x="sample", y=y_col, color="population",
        category_orders={"population": POP_ORDER, "sample": list(shown)},
        color_discrete_map={POPULATION_LABELS[p]: c for p, c in POPULATION_COLORS.items()},
        hover_data={"total_count": ":,", "count": ":,", "percentage": ":.2f"},
        labels={"count": "Cell count", "percentage": "Relative frequency (%)",
                "sample": "", "population": "Population"},
    )
    fig.update_traces(marker_line_color="white", marker_line_width=0.5)
    fig.update_layout(barmode="stack", height=430, legend_title_text="")
    if y_col == "percentage":
        fig.update_yaxes(range=[0, 100])
    st.plotly_chart(fig, width="stretch")

    st.markdown("**Distribution of each population across the selected samples**")
    plot_df = view.assign(population=view["population"].map(POPULATION_LABELS))
    fig = px.box(plot_df, x="population", y="percentage", points=False,
                 category_orders={"population": POP_ORDER},
                 labels={"percentage": "Relative frequency (%)", "population": ""})
    fig.update_traces(marker_color="#257de0", line_color="#257de0")
    st.plotly_chart(fig, width="stretch")


# ---------------------------------------------------------------- Part 3
with tab3:
    st.subheader("Melanoma patients on miraclib, PBMC samples")

    cohort = read_sql(COHORT_SQL)
    cohort["group"] = cohort["response"].map(GROUP_LABELS)
    cohort["population_label"] = cohort["population"].map(POPULATION_LABELS)
    n = cohort.groupby("group")["subject"].nunique()
    st.write(f"{cohort['sample'].nunique():,} samples from "
             f"{n.get('Responder', 0)} responders and {n.get('Non-responder', 0)} "
             "non-responders (3 samples per patient: days 0, 7 and 14).")

    results = read_sql("SELECT * FROM result_responder_comparison")
    by_day = read_sql("SELECT * FROM result_responder_comparison_by_day")
    auc = read_sql("SELECT * FROM result_response_prediction_auc")

    sig = results.loc[results["significant"] == 1, "population"].map(POPULATION_LABELS)
    if len(sig):
        st.success(f"Significant difference (BH-adjusted q < 0.05): {', '.join(sig)}")
    else:
        st.info("No population differs significantly after multiple-testing correction.")

    days = st.radio("Samples to show", ["All days", "Day 0", "Day 7", "Day 14"],
                    horizontal=True)
    plot_df = cohort if days == "All days" else cohort[cohort["day"] == int(days.split()[1])]

    fig = px.box(
        plot_df, x="group", y="percentage", color="group",
        facet_col="population_label", facet_col_spacing=0.04,
        category_orders={"population_label": POP_ORDER,
                         "group": ["Responder", "Non-responder"]},
        color_discrete_map=RESPONSE_COLORS, points="outliers",
        labels={"percentage": "Relative frequency (%)", "group": ""},
        hover_data=["sample", "subject", "day"],
    )
    # Put the test result in each panel title: stars plus the BH-adjusted q.
    if days == "All days":
        q_by_pop = results.set_index("population")["q_value"]
        test_note = ("GEE across all days (samples clustered by patient), "
                     "BH-corrected across 5 populations")
    else:
        day = int(days.split()[1])
        q_by_pop = by_day[by_day["day"] == day].set_index("population")["q_value"]
        test_note = f"Mann-Whitney U at day {day}, BH-corrected across 15 tests (5 populations x 3 days)"
    label_to_pop = {v: k for k, v in POPULATION_LABELS.items()}

    def _title(a):
        name = a.text.split("=")[-1]
        q = q_by_pop[label_to_pop[name]]
        a.update(text=f"{name}<br>{significance_stars(q)} (q = {q:.3f})")

    fig.for_each_annotation(_title)
    fig.update_yaxes(matches=None, showticklabels=True)
    fig.update_layout(showlegend=False, height=500, margin=dict(t=70))
    st.plotly_chart(fig, width="stretch")
    st.caption(f"Significance: {test_note}. *** q < 0.001, ** q < 0.01, "
               "* q < 0.05, ns = not significant.")

    st.markdown("**Statistical comparison (all days)**")
    show = results.assign(population=results["population"].map(POPULATION_LABELS))
    show["significant"] = show["significant"].astype(bool)
    st.dataframe(
        show[["population", "median_responders", "median_non_responders",
              "diff_pct_points", "ci95_low", "ci95_high", "p_value", "q_value",
              "mwu_subject_q_value", "rank_biserial", "significant"]],
        hide_index=True, width="stretch",
        column_config={
            "median_responders": st.column_config.NumberColumn("Median % (R)", format="%.2f"),
            "median_non_responders": st.column_config.NumberColumn("Median % (NR)", format="%.2f"),
            "diff_pct_points": st.column_config.NumberColumn("Diff R - NR (pp)", format="%.2f"),
            "ci95_low": st.column_config.NumberColumn("95% CI low", format="%.2f"),
            "ci95_high": st.column_config.NumberColumn("95% CI high", format="%.2f"),
            "p_value": st.column_config.NumberColumn("GEE p", format="%.4f"),
            "q_value": st.column_config.NumberColumn("GEE q (BH)", format="%.4f"),
            "mwu_subject_q_value": st.column_config.NumberColumn(
                "Subject-level MWU q", format="%.4f"),
            "rank_biserial": st.column_config.NumberColumn("Rank-biserial r", format="%.3f"),
        },
    )
    with st.expander("How the statistics were done"):
        st.markdown("""
- **Unit of analysis.** Each patient gives three samples, so samples are not
  independent. Tests account for that instead of treating 1,968 samples as 1,968
  patients.
- **Primary test: GEE.** `percentage ~ response + day`, samples clustered by
  patient, exchangeable working correlation, robust standard errors. The
  coefficient is the average difference in percentage points between responders
  and non-responders.
- **Check: Mann-Whitney U on patient means.** One value per patient, no
  distributional assumptions. Rank-biserial r is its effect size
  (0 = no difference, +/-1 = complete separation).
- **Multiple testing.** Benjamini-Hochberg FDR across the five populations;
  significant means q < 0.05.
""")

    st.markdown("**Robustness: sex, age and project**")
    st.caption("A covariate can only bias the responder comparison if it differs "
               "between the groups and also affects cell composition. Below: how "
               "the groups compare on each covariate, and the responder effect "
               "re-estimated with sex, age and project in the GEE model, with a "
               "sex x response interaction, and in women and men separately.")
    balance = read_sql("SELECT * FROM result_covariate_balance")
    st.dataframe(balance, hide_index=True,
                 column_config={
                     "responders": st.column_config.NumberColumn("Responders", format="%.1f"),
                     "non_responders": st.column_config.NumberColumn("Non-responders", format="%.1f"),
                     "p_value": st.column_config.NumberColumn("p", format="%.3f"),
                 })

    check = read_sql("SELECT * FROM result_covariate_adjusted")
    models = [("unadjusted", "Day only", "#191919"),
              ("adjusted", "+ sex, age, project", "#257de0"),
              ("female", "Women only", "#f47230"),
              ("male", "Men only", "#00b894")]
    forest = pd.concat([
        pd.DataFrame({
            "population": check["population"].map(POPULATION_LABELS),
            "model": label,
            "diff": check[f"{key}_diff"],
            "low": check[f"{key}_ci95_low"],
            "high": check[f"{key}_ci95_high"],
        }) for key, label, _ in models
    ])
    forest["err_minus"] = forest["diff"] - forest["low"]
    forest["err_plus"] = forest["high"] - forest["diff"]
    fig = px.scatter(
        forest, x="diff", y="population", color="model",
        error_x="err_plus", error_x_minus="err_minus",
        category_orders={"population": POP_ORDER, "model": [m[1] for m in models]},
        color_discrete_map={label: c for _, label, c in models},
        labels={"diff": "Responder minus non-responder (pp, 95% CI)",
                "population": "", "model": ""},
        hover_data={"low": ":.2f", "high": ":.2f", "diff": ":.2f",
                    "err_minus": False, "err_plus": False},
    )
    fig.update_traces(marker_size=9)
    fig.update_layout(scattermode="group", height=460, legend_title_text="",
                      legend_traceorder="reversed")
    fig.add_vline(x=0, line_dash="dash", line_color="#999999")
    st.plotly_chart(fig, width="stretch")

    show_check = check.assign(population=check["population"].map(POPULATION_LABELS))
    show_check["adjusted_significant"] = show_check["adjusted_significant"].astype(bool)
    pp = lambda title: st.column_config.NumberColumn(title, format="%.2f")  # noqa: E731
    qq = lambda title: st.column_config.NumberColumn(title, format="%.4f")  # noqa: E731
    st.dataframe(
        show_check[["population", "unadjusted_diff", "unadjusted_q", "adjusted_diff",
                    "adjusted_q", "adjusted_significant", "interaction_q",
                    "female_diff", "female_q", "male_diff", "male_q",
                    "male_vs_female_diff", "male_vs_female_q"]],
        hide_index=True, width="stretch",
        column_config={
            "unadjusted_diff": pp("Diff, day only"), "unadjusted_q": qq("q"),
            "adjusted_diff": pp("Diff, + sex/age/project"), "adjusted_q": qq("q (adjusted)"),
            "adjusted_significant": "Significant (adjusted)",
            "interaction_q": qq("Sex x response q"),
            "female_diff": pp("Diff, women"), "female_q": qq("q (women)"),
            "male_diff": pp("Diff, men"), "male_q": qq("q (men)"),
            "male_vs_female_diff": pp("Men minus women (pp)"),
            "male_vs_female_q": qq("q (sex effect)"),
        },
    )

    st.markdown("**When does the difference appear?** Mann-Whitney U per day "
                "(BH across all 15 tests).")
    day_show = by_day.assign(population=by_day["population"].map(POPULATION_LABELS))
    day_show["significant"] = day_show["significant"].astype(bool)
    st.dataframe(day_show, hide_index=True, width="stretch",
                 column_config={
                     "median_responders": st.column_config.NumberColumn(format="%.2f"),
                     "median_non_responders": st.column_config.NumberColumn(format="%.2f"),
                     "rank_biserial": st.column_config.NumberColumn(format="%.3f"),
                     "p_value": st.column_config.NumberColumn(format="%.4f"),
                     "q_value": st.column_config.NumberColumn(format="%.4f"),
                 })

    st.markdown("**Can the five frequencies predict response?** Logistic regression, "
                "5-fold cross-validation repeated 10 times. AUC 0.5 = chance.")
    st.dataframe(auc, hide_index=True,
                 column_config={
                     "cv_auc_mean": st.column_config.NumberColumn("CV AUC", format="%.3f"),
                     "cv_auc_sd": st.column_config.NumberColumn("SD", format="%.3f"),
                 })


# ---------------------------------------------------------------- Part 4
with tab4:
    st.subheader("Melanoma PBMC samples at baseline (day 0), miraclib-treated")

    with connect() as conn:
        baseline = subsets.baseline_samples(conn)
        by_project = subsets.samples_per_project(conn)
        by_response = subsets.subjects_by_response(conn)
        by_sex = subsets.subjects_by_sex(conn)

    st.write(f"{len(baseline)} samples from {baseline['subject'].nunique()} subjects.")

    a, b, c = st.columns(3)
    with a:
        st.markdown("**Samples per project**")
        st.dataframe(by_project, hide_index=True, width="stretch")
        st.plotly_chart(px.bar(by_project, x="project", y="n_samples", text="n_samples")
                        .update_traces(marker_color="#257de0")
                        .update_layout(height=280, margin=dict(t=10)),
                        width="stretch")
    with b:
        st.markdown("**Subjects by response**")
        st.dataframe(by_response, hide_index=True, width="stretch")
        st.plotly_chart(px.bar(by_response, x="response", y="n_subjects", text="n_subjects")
                        .update_traces(marker_color="#257de0")
                        .update_layout(height=280, margin=dict(t=10)),
                        width="stretch")
    with c:
        st.markdown("**Subjects by sex**")
        st.dataframe(by_sex, hide_index=True, width="stretch")
        st.plotly_chart(px.bar(by_sex, x="sex", y="n_subjects", text="n_subjects")
                        .update_traces(marker_color="#257de0")
                        .update_layout(height=280, margin=dict(t=10)),
                        width="stretch")

    with st.expander("Show the baseline samples"):
        st.dataframe(baseline, hide_index=True, width="stretch")
