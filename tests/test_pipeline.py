"""Sanity checks on the loaded database and the analysis outputs.

Run with `make test` after `make pipeline`.
"""

import sqlite3

import pandas as pd
import pytest

import load_data
from analysis import frequencies, response_stats, subsets


@pytest.fixture(scope="module")
def conn():
    load_data.main()
    c = sqlite3.connect(load_data.DB_PATH)
    yield c
    c.close()


def test_every_csv_row_is_loaded(conn):
    csv = pd.read_csv(load_data.CSV_PATH)
    n_samples = conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0]
    n_counts = conn.execute("SELECT COUNT(*) FROM cell_counts").fetchone()[0]
    assert n_samples == len(csv)
    assert n_counts == len(csv) * len(load_data.POPULATIONS)


def test_counts_round_trip(conn):
    """Pivoting the database back to wide format reproduces the CSV counts."""
    csv = pd.read_csv(load_data.CSV_PATH).set_index("sample")[load_data.POPULATIONS]
    db = pd.read_sql_query("SELECT sample_id, population, count FROM cell_counts", conn)
    wide = db.pivot(index="sample_id", columns="population", values="count")
    wide = wide.loc[csv.index, load_data.POPULATIONS]
    assert (wide.values == csv.values).all()


def test_no_foreign_key_violations(conn):
    assert conn.execute("PRAGMA foreign_key_check").fetchall() == []


def test_frequency_table(conn):
    freq = frequencies.frequency_table(conn)
    assert list(freq.columns) == ["sample", "total_count", "population", "count", "percentage"]
    sums = freq.groupby("sample")["percentage"].sum()
    assert ((sums - 100).abs() < 1e-9).all()
    totals = freq.groupby("sample")["count"].sum()
    assert (freq.groupby("sample")["total_count"].first() == totals).all()


def test_part3_cohort_filters(conn):
    cohort = response_stats.load_cohort(conn)
    meta = pd.read_sql_query(
        "SELECT sample_id AS sample, sample_type FROM samples", conn
    )
    cohort = cohort.merge(meta, on="sample")
    assert set(cohort["sample_type"]) == {"PBMC"}
    assert set(cohort["response"]) == {"yes", "no"}


def test_part4_counts_add_up(conn):
    samples = subsets.baseline_samples(conn)
    assert (samples["time_from_treatment_start"] == 0).all()
    assert subsets.samples_per_project(conn)["n_samples"].sum() == len(samples)
    assert subsets.subjects_by_response(conn)["n_subjects"].sum() == samples["subject"].nunique()
    assert subsets.subjects_by_sex(conn)["n_subjects"].sum() == samples["subject"].nunique()
