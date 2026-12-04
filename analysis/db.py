"""Small helpers shared by the analysis modules."""

import sqlite3
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DB_PATH = ROOT / "cell_counts.db"
OUTPUT_DIR = ROOT / "outputs"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]


def connect(db_path=DB_PATH):
    if not Path(db_path).exists():
        raise FileNotFoundError(
            f"{db_path} not found. Run `python load_data.py` (or `make pipeline`) first."
        )
    conn = sqlite3.connect(db_path)
    conn.execute("PRAGMA foreign_keys = ON")
    return conn


def query(sql, conn=None, params=()):
    """Run a query and return a DataFrame. Opens a connection if none is given."""
    if conn is not None:
        return pd.read_sql_query(sql, conn, params=params)
    with connect() as c:
        return pd.read_sql_query(sql, c, params=params)


def output_path(name):
    OUTPUT_DIR.mkdir(exist_ok=True)
    return OUTPUT_DIR / name

# Fixed colour per population, used by every figure and the dashboard.
POPULATION_COLORS = {
    "b_cell": "#257de0",
    "cd8_t_cell": "#f47230",
    "cd4_t_cell": "#00b894",
    "nk_cell": "#f2a600",
    "monocyte": "#ee7fac",
}
