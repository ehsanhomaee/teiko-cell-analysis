"""Part 1: create the SQLite database and load cell-count.csv into it.

Usage:
    python load_data.py

Creates cell_counts.db in the repository root. Any existing database is
replaced, so the script can be re-run safely.
"""

import sqlite3
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"
SCHEMA_PATH = ROOT / "schema.sql"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
SUBJECT_COLUMNS = ["project", "condition", "age", "sex", "treatment", "response"]


def read_csv(path):
    df = pd.read_csv(path)

    expected = ["project", "subject", "sample", "sample_type",
                "time_from_treatment_start"] + SUBJECT_COLUMNS[1:] + POPULATIONS
    missing = set(expected) - set(df.columns)
    if missing:
        raise ValueError(f"cell-count.csv is missing columns: {sorted(missing)}")

    if df["sample"].duplicated().any():
        raise ValueError("sample ids are not unique")
    if (df[POPULATIONS] < 0).any().any():
        raise ValueError("found negative cell counts")

    # Subject-level fields have to be the same on every sample of a subject,
    # otherwise putting them in a separate table would lose information.
    per_subject = df.groupby("subject")[SUBJECT_COLUMNS].nunique(dropna=False)
    inconsistent = per_subject[(per_subject > 1).any(axis=1)]
    if not inconsistent.empty:
        raise ValueError(f"subject metadata differs between samples for: "
                         f"{list(inconsistent.index[:10])}")
    return df


def build_tables(df):
    projects = pd.DataFrame({"project_id": sorted(df["project"].unique())})

    subjects = (
        df[["subject"] + SUBJECT_COLUMNS]
        .drop_duplicates("subject")
        .rename(columns={"subject": "subject_id", "project": "project_id"})
    )

    samples = df[["sample", "subject", "sample_type", "time_from_treatment_start"]].rename(
        columns={"sample": "sample_id", "subject": "subject_id"}
    )

    populations = pd.DataFrame({"population": POPULATIONS})

    cell_counts = df.melt(
        id_vars="sample", value_vars=POPULATIONS,
        var_name="population", value_name="count",
    ).rename(columns={"sample": "sample_id"})

    return {
        "projects": projects,
        "subjects": subjects,
        "samples": samples,
        "populations": populations,
        "cell_counts": cell_counts,
    }


def main():
    df = read_csv(CSV_PATH)
    tables = build_tables(df)

    if DB_PATH.exists():
        DB_PATH.unlink()

    conn = sqlite3.connect(DB_PATH)
    try:
        conn.executescript(SCHEMA_PATH.read_text())
        # Insert parents before children so the foreign keys are satisfied.
        for name in ["projects", "subjects", "samples", "populations", "cell_counts"]:
            tables[name].to_sql(name, conn, if_exists="append", index=False)
        conn.commit()

        print(f"Created {DB_PATH.name}")
        for name in tables:
            n = conn.execute(f"SELECT COUNT(*) FROM {name}").fetchone()[0]
            print(f"  {name:<12} {n:>6} rows")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
