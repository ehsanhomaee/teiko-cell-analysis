"""Part 2: relative frequency of each cell population in each sample.

The calculation itself lives in the `sample_frequencies` view (schema.sql):
total_count is the sum of the five populations in a sample and percentage is
100 * count / total_count. This module just pulls the table and saves it.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .db import POPULATION_COLORS, POPULATIONS, output_path, query

COLUMNS = ["sample", "total_count", "population", "count", "percentage"]


def frequency_table(conn=None):
    sql = """
        SELECT sample, total_count, population, count, percentage
        FROM sample_frequencies
        ORDER BY sample, population
    """
    return query(sql, conn)[COLUMNS]


POPULATION_LABELS = {
    "b_cell": "B cells",
    "cd8_t_cell": "CD8 T cells",
    "cd4_t_cell": "CD4 T cells",
    "nk_cell": "NK cells",
    "monocyte": "Monocytes",
}

# 10,500 bars would be unreadable, so the per-sample figure shows the three
# samples (days 0, 7, 14) of the first N subjects. The dashboard lets the user
# pick any filtered set of samples.
N_EXAMPLE_SUBJECTS = 10


def _clean_axes(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
    ax.set_axisbelow(True)


def _stacked_bars(ax, wide, x, width=0.8):
    bottom = np.zeros(len(wide))
    for pop in POPULATIONS:
        ax.bar(x, wide[pop].values, width, bottom=bottom, color=POPULATION_COLORS[pop],
               edgecolor="white", linewidth=0.6, label=POPULATION_LABELS[pop])
        bottom += wide[pop].values


def plot_example_samples(conn, path):
    """Per-sample totals (absolute stacked bars) and relative frequencies (100% bars)."""
    df = query(f"""
        SELECT f.sample, f.population, f.count, f.percentage, f.total_count,
               s.subject_id AS subject, s.time_from_treatment_start AS day
        FROM sample_frequencies AS f
        JOIN samples AS s ON s.sample_id = f.sample
        WHERE s.subject_id IN (
            SELECT subject_id FROM subjects ORDER BY subject_id LIMIT {N_EXAMPLE_SUBJECTS})
    """, conn)
    order = (df[["sample", "subject", "day"]].drop_duplicates()
             .sort_values(["subject", "day"]))
    counts = df.pivot(index="sample", columns="population", values="count").loc[order["sample"]]
    pct = df.pivot(index="sample", columns="population", values="percentage").loc[order["sample"]]
    labels = [f"{s} d{d}" for s, d in zip(order["subject"], order["day"])]
    x = np.arange(len(order))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 8.5), sharex=True)
    _stacked_bars(ax1, counts / 1000, x)
    ax1.set_ylabel("Cell count (thousands)")
    ax1.set_title("Total cell count per sample, split by population", loc="left", fontsize=11)
    _clean_axes(ax1)

    _stacked_bars(ax2, pct, x)
    ax2.set_ylabel("Relative frequency (%)")
    ax2.set_ylim(0, 100)
    ax2.set_title("Relative frequency of each population per sample", loc="left", fontsize=11)
    _clean_axes(ax2)
    ax2.set_xticks(x, labels, rotation=90, fontsize=8)

    handles, names = ax1.get_legend_handles_labels()
    fig.legend(handles, names, loc="upper center", ncol=5, frameon=False,
               bbox_to_anchor=(0.5, 1.0))
    fig.suptitle(f"Example: the {len(order)} samples of the first {N_EXAMPLE_SUBJECTS} "
                 "subjects (d = days since treatment start)", y=0.955, fontsize=10,
                 color="#666666")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_overview(conn, path):
    """All samples: distribution of totals, and mean composition per cohort."""
    totals = query("SELECT DISTINCT sample, total_count FROM sample_frequencies", conn)
    cohort = query("""
        SELECT condition || char(10) || treatment AS cohort, population,
               AVG(percentage) AS mean_pct, COUNT(DISTINCT sample) AS n_samples
        FROM sample_frequencies_annotated
        GROUP BY condition, treatment, population
    """, conn)
    wide = cohort.pivot(index="cohort", columns="population", values="mean_pct")
    n = cohort.groupby("cohort")["n_samples"].first().loc[wide.index]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={"width_ratios": [1, 1.2]})
    ax1.hist(totals["total_count"] / 1000, bins=50, color="#257de0", edgecolor="white",
             linewidth=0.5)
    median = totals["total_count"].median() / 1000
    ax1.axvline(median, color="#191919", linewidth=1, linestyle="--")
    ax1.text(median, ax1.get_ylim()[1] * 0.97, f"  median {median:.1f}k", va="top", fontsize=9)
    ax1.set_xlabel("Total cells per sample (thousands)")
    ax1.set_ylabel("Number of samples")
    ax1.set_title(f"Total cell count, all {len(totals):,} samples", loc="left", fontsize=11)
    _clean_axes(ax1)

    x = np.arange(len(wide))
    _stacked_bars(ax2, wide, x, width=0.65)
    # Label each segment with its mean percentage.
    bottom = np.zeros(len(wide))
    for pop in POPULATIONS:
        for i, v in enumerate(wide[pop].values):
            ax2.text(i, bottom[i] + v / 2, f"{v:.1f}", ha="center", va="center",
                     fontsize=8, color="#191919")
        bottom += wide[pop].values
    ax2.set_xticks(x, [f"{c}\n(n={k:,})" for c, k in zip(wide.index, n)], fontsize=9)
    ax2.set_ylim(0, 100)
    ax2.set_ylabel("Mean relative frequency (%)")
    ax2.set_title("Mean composition by indication and treatment", loc="left", fontsize=11)
    _clean_axes(ax2)
    ax2.legend(loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, reverse=True)

    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run(conn=None):
    freq = frequency_table(conn)

    # Sanity check: the percentages of a sample must add up to 100.
    sums = freq.groupby("sample")["percentage"].sum()
    assert ((sums - 100).abs() < 1e-6).all(), "percentages do not sum to 100"

    path = output_path("cell_frequencies.csv")
    freq.to_csv(path, index=False, float_format="%.4f")

    print(f"Part 2: frequency table with {len(freq):,} rows "
          f"({freq['sample'].nunique():,} samples x {freq['population'].nunique()} populations)")
    print(freq.head(10).to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    print(f"  saved to {path.relative_to(path.parent.parent)}")

    plot_example_samples(conn, output_path("cell_counts_per_sample.png"))
    plot_overview(conn, output_path("cell_frequencies_overview.png"))
    print("  figures: outputs/cell_counts_per_sample.png, outputs/cell_frequencies_overview.png")
    return freq
