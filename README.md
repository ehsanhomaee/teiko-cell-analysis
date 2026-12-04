# Immune cell population analysis: miraclib trial

Analysis of `cell-count.csv` for Loblaw Bio: a SQLite database of the trial
samples, the relative frequency of five immune cell populations in every sample,
a responder vs non-responder comparison for melanoma patients on miraclib, and
a baseline cohort summary. Results are shown in an interactive Streamlit
dashboard.

**Dashboard:** <https://teiko-cell-analysis-ehsanhomaee.streamlit.app/> (hosted on
Streamlit Community Cloud; the first load after a period of inactivity can take
a minute while the app wakes up and builds its database).

**Running it yourself:** `make dashboard` starts the same app on port 8501.
The address `localhost:8501` only works on the machine or Codespace where that
command is running, so it is not a link you can click from GitHub. In GitHub
Codespaces the port is forwarded automatically and opens in a new browser tab
(or open it from the **Ports** panel); on your own computer, open
`http://localhost:8501` in a browser.

## Running it

In GitHub Codespaces (or any machine with Python 3.10+):

```bash
make setup       # install dependencies from requirements.txt
make pipeline    # build cell_counts.db and run Parts 2-4 (about 10 s)
make dashboard   # start the dashboard on port 8501
```

`make pipeline` needs no input. It rebuilds the database from scratch each
time, prints every result to the terminal, and writes tables and figures to
`outputs/`. `make test` runs a few sanity checks (every CSV row is loaded,
counts round-trip, percentages sum to 100, Part 4 counts add up).

The repository includes a `.devcontainer` that installs the dependencies when
the Codespace is created, so `make setup` is fast there.

## Repository layout

```
load_data.py            Part 1: creates cell_counts.db from schema.sql and loads the CSV
schema.sql              table definitions, indexes and the frequency views
run_pipeline.py         runs Part 1 to Part 4 in order (called by `make pipeline`)
analysis/
  db.py                 database connection and shared helpers
  frequencies.py        Part 2: per-sample relative frequencies and bar charts
  response_stats.py     Part 3: statistics and boxplots
  subsets.py            Part 4: baseline cohort queries
dashboard/app.py        Streamlit dashboard (reads from cell_counts.db)
tests/                  sanity checks
cell-count.csv          input data
outputs/                generated tables and figures
```

## Part 1: Database schema

The CSV has one wide row per sample, but most of its columns describe the
patient, not the sample: each subject has three samples (days 0, 7 and 14) and
their age, sex, indication, treatment and response are the same on all three.
The schema separates the data by what each field describes:

| Table | Grain | Columns |
|---|---|---|
| `projects` | one per project | `project_id` |
| `subjects` | one per patient | `subject_id`, `project_id`, `condition`, `age`, `sex`, `treatment`, `response` |
| `samples` | one per biological sample | `sample_id`, `subject_id`, `sample_type`, `time_from_treatment_start` |
| `populations` | one per cell population | `population` |
| `cell_counts` | one per sample and population | `sample_id`, `population`, `count` |

Notes on the design:

- **Normalised, so nothing is stored twice.** Patient metadata lives once in
  `subjects`. `load_data.py` checks that it really is constant within each
  subject before splitting it out, and stops if it is not.
- **Cell counts in long format.** Adding a new population (say Tregs, or a
  different panel in a future project) means inserting rows, not altering the
  table. Every query in the analysis works unchanged.
- **Integrity in the database itself.** Primary keys, foreign keys and
  `CHECK` constraints (non-negative counts, `sex` in M/F, `response` in
  yes/no or NULL) catch bad input at load time.
- **Indexes match the questions asked.** Most analyses filter on indication,
  treatment, sample type and timepoint, so those columns are indexed.
- **Derived values are views, not stored columns.** `sample_frequencies`
  computes total counts and percentages with window functions, so they can
  never go out of sync with the raw counts. `sample_frequencies_annotated`
  joins in all metadata for analysis.

**How this scales.** With hundreds of projects and thousands of samples, the
same structure holds: a new project is new rows, and the long `cell_counts`
table grows linearly. Natural next steps would be a `treatments` table (dose,
schedule, multiple drugs per subject), a `timepoints` or `visits` table, and a
table of assay runs if samples are measured more than once. At that size I
would move from SQLite to PostgreSQL, keep the same schema, and materialise the
frequency view (or partition `cell_counts` by project) if queries got slow.
Analysis results are written back to the database (`result_*` tables), which
is what the dashboard reads, so heavy computations run once in the pipeline
rather than on every page load.

## Part 2: Relative frequencies

For every sample, `total_count` is the sum of the five population counts and
`percentage = 100 * count / total_count`. The table has one row per sample and
population (10,500 samples x 5 = 52,500 rows) with the columns `sample`,
`total_count`, `population`, `count`, `percentage`.

It is saved to `outputs/cell_frequencies.csv` and can be filtered and
downloaded in the dashboard.

**Figures.** A bar per sample for all 10,500 samples would be unreadable, so
the report shows the per-sample bars for a small example (the 30 samples of the
first 10 subjects), and summarises all samples separately. In the dashboard
the same per-sample bars can be drawn for any filtered set of samples.

The top panel shows the total cell count of each sample (bar height), split by
population; the bottom panel shows the same samples as relative frequencies
(each bar sums to 100%).

![Per-sample cell counts and relative frequencies](outputs/cell_counts_per_sample.png)

Across all samples, totals are tightly distributed around 100k cells (range
84k to 123k), and the average composition is almost identical in every
indication and treatment group (about 10% B cells, 25% CD8 T, 30% CD4 T,
15% NK, 20% monocytes). Any responder effect is therefore a small shift on a
stable background, which is what Part 3 finds.

![Total cell counts and mean composition by cohort](outputs/cell_frequencies_overview.png)

## Part 3: Responders vs non-responders

**Cohort.** Melanoma patients treated with miraclib, PBMC samples only:
1,968 samples from 656 patients (331 responders, 325 non-responders), each
with samples at days 0, 7 and 14.

**Why not a simple t-test or Mann-Whitney on all samples?** The three samples
from one patient are repeated measures of the same person, not independent
observations. Pooling them as if they were 1,968 patients overstates the
sample size and gives p-values that are too small. The analysis respects the
patient as the unit:

1. **Primary test: GEE.** For each population, a generalized estimating
   equation model `percentage ~ response + day` with samples clustered by
   patient (exchangeable working correlation, robust sandwich standard errors).
   The response coefficient is the average difference in percentage points
   between responders and non-responders, adjusted for timepoint, with a 95%
   confidence interval. I also tried a linear mixed model with a random
   intercept per patient; the between-patient variance came out at
   essentially zero, so the mixed model sits on the boundary of its parameter
   space and does not converge cleanly. GEE gives the same point estimates
   with valid standard errors and no such problem.
2. **Robustness check: Mann-Whitney U on patient means.** One value per
   patient (mean of the three samples), so observations are independent and no
   normality is assumed. The rank-biserial correlation is reported as an
   effect size.
3. **Per-timepoint Mann-Whitney U** to see when any difference appears. Day 0
   is the timepoint that matters for predicting response before treatment.
4. **Predictive check.** A logistic regression on the five frequencies with
   repeated 5-fold cross-validation, scored by ROC AUC, separately for each
   day. A difference in group means does not automatically mean a useful
   predictor, and this checks that directly.
5. **Covariate check.** The GEE refitted with sex, age and project as
   covariates, with a sex x response interaction, and separately in women and
   men (see "Robustness" below).

**Multiple testing.** Five populations are tested, so p-values are adjusted
with the Benjamini-Hochberg false discovery rate procedure (15 tests for the
per-timepoint analysis). Significant means BH q < 0.05.

**Results** (`outputs/responder_comparison.csv`):

| Population | Median % responders | Median % non-responders | Difference (pp, GEE) | 95% CI | p | q (BH) |
|---|---|---|---|---|---|---|
| B cells | 9.43 | 9.79 | -0.20 | -0.48 to 0.08 | 0.162 | 0.272 |
| CD8 T cells | 24.73 | 24.60 | -0.06 | -0.47 to 0.35 | 0.766 | 0.766 |
| **CD4 T cells** | **30.22** | **29.66** | **+0.64** | **0.20 to 1.07** | **0.004** | **0.022** |
| NK cells | 14.51 | 14.80 | -0.23 | -0.56 to 0.09 | 0.163 | 0.272 |
| Monocytes | 19.61 | 19.94 | -0.14 | -0.51 to 0.23 | 0.451 | 0.564 |

Each panel's bracket shows the result of the primary test: stars for
significance (*** q < 0.001, ** q < 0.01, * q < 0.05, ns = not significant)
with the BH-adjusted q-value.

![Responder vs non-responder boxplots](outputs/responder_boxplots.png)

**Interpretation for Barry.**

- **CD4 T cells are the only population that differs significantly**:
  responders have on average 0.64 percentage points more CD4 T cells
  (95% CI 0.20 to 1.07; GEE q = 0.022). No other population is close after
  correction.
- **The effect is small.** On a base of about 30%, 0.6 points is a ~2%
  relative difference, and the rank-biserial correlation is about 0.1, so the
  two distributions overlap heavily (see the boxplots). The patient-level
  Mann-Whitney test agrees on direction (raw p = 0.012) but is borderline
  after correction (q = 0.062), which is expected from a less powerful test
  on a small effect.
- **It appears after treatment starts, not at baseline.** At day 0 none of
  the populations differ (all q > 0.5; CD4 p = 0.80). The CD4 gap opens at
  days 7 and 14 (raw p = 0.03 and 0.08). No single day is significant on its
  own after correcting for the 15 per-day tests, which is why the day-by-day
  plot shows "ns" everywhere: one timepoint alone has too little power for an
  effect this small, and pooling the days in the GEE model gives the power. The
  pattern looks more like an on-treatment response marker than a
  pre-treatment predictor.

  ![Responders vs non-responders by day](outputs/responder_boxplots_by_day.png)
- **These frequencies do not predict response on their own.**
  Cross-validated AUC is 0.48 at baseline (chance level), 0.53 at day 7 and
  0.54 at day 14.

**Robustness: sex, age and project** (`outputs/covariate_balance.csv`,
`outputs/covariate_adjusted_comparison.csv`). A covariate can only bias the
responder comparison if it is related both to response and to cell
composition, so both were checked:

- *Balance.* Responders and non-responders are similar on all three:
  55.6% vs 49.2% male (chi-square p = 0.12), median age 65 vs 63
  (Mann-Whitney p = 0.41), and the same split between prj1 and prj3 (p = 0.91).
- *Adjusted model.* Adding sex, age and project to the GEE leaves the result
  unchanged: CD4 T cells +0.65 pp (95% CI 0.22 to 1.09, q = 0.016), and no
  other population becomes significant.
- *Does the effect differ by sex?* No. The sex x response interaction is far
  from significant for every population (q = 0.94), and the CD4 effect is
  the same size in women (+0.64 pp) and men (+0.67 pp). Neither sex alone
  reaches significance (q = 0.27 and 0.12) because each has about half the
  patients.
- *Sex on its own* is not associated with any population after correction
  (largest: B cells +0.32 pp in men, q = 0.13).

![Responder effect with and without covariates, and by sex](outputs/covariate_adjusted_effects.png)

Bottom line: there is statistically supported evidence that miraclib
responders have a slightly higher CD4 T cell fraction during treatment, but
baseline frequencies of these five populations give no basis for picking
responders before treatment. Finer phenotyping (e.g. CD4 subsets) or the
change from baseline would be the next things to look at.

Caveat: relative frequencies are compositional (they sum to 100%), so a rise in
one population forces the others down a little. The small negative differences
in the other four populations are consistent with that.

## Part 4: Baseline subset

Melanoma PBMC samples at baseline (`time_from_treatment_start = 0`) from
patients treated with miraclib. All filtering is done with SQL queries on the
database (`analysis/subsets.py`).

- **656 samples** from 656 subjects (one baseline sample each)
- **Samples per project:** prj1 = 384, prj3 = 272 (prj2 has only whole-blood
  samples, so it has none here)
- **Subjects by response:** 331 responders, 325 non-responders
- **Subjects by sex:** 344 male, 312 female

Saved to `outputs/baseline_subset_summary.txt`; the full sample list is in
`outputs/baseline_melanoma_miraclib_pbmc_samples.csv`.

## Dashboard

`make dashboard` starts a Streamlit app on port 8501 with one tab per part:

- **Cell frequencies:** the Part 2 table with filters (project, indication,
  treatment, sample type, sample id), CSV download, per-sample stacked bars
  (total cell count or relative frequency) and population distributions.
- **Responders vs non-responders:** interactive boxplots (all days or one
  day) with significance stars and q-values on each panel, the statistics
  table, the sex / age / project robustness check, per-day tests and the
  predictive check.
- **Baseline subset:** the Part 4 counts as tables and bar charts, and the
  sample list.

The dashboard only reads from `cell_counts.db`. If the database does not exist
yet (for example on a fresh hosted deployment), it runs the pipeline once
first; a file lock makes sure simultaneous sessions do not build it twice.

## Data notes

- Column names in the CSV differ slightly from the brief: sample id is
  `sample`, indication is `condition`, and gender is `sex`.
- `response` is empty only for healthy, untreated subjects; it is stored as
  NULL.
- prj1 and prj3 are PBMC samples, prj2 is whole blood (WB).
