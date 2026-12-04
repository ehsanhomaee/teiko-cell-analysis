"""Run the full analysis end to end: load data, then Parts 2, 3 and 4.

Usage:
    python run_pipeline.py
"""

from contextlib import contextmanager

import load_data
from analysis import frequencies, response_stats, subsets
from analysis.db import connect

LOCK_PATH = load_data.DB_PATH.with_suffix(".lock")


@contextmanager
def pipeline_lock():
    """Allow only one pipeline run at a time.

    load_data.py deletes and recreates the database, so two overlapping runs
    (e.g. two dashboard sessions starting at once on a fresh deployment)
    would pull the file out from under each other.
    """
    try:
        import fcntl
    except ImportError:  # Windows: no flock, run without a lock
        yield
        return
    with open(LOCK_PATH, "w") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def run_all():
    print("=== Part 1: load data ===")
    load_data.main()

    with connect() as conn:
        print("\n=== Part 2: cell population frequencies ===")
        frequencies.run(conn)

        print("\n=== Part 3: responders vs non-responders ===")
        response_stats.run(conn)

        print("\n=== Part 4: baseline subset ===")
        subsets.run(conn)


def build_if_missing(is_ready):
    """Run the pipeline unless `is_ready()` says the results already exist.

    The check happens inside the lock, so if several callers arrive at once
    the first one builds and the others just wait and then reuse it.
    """
    with pipeline_lock():
        if not is_ready():
            run_all()


def main():
    with pipeline_lock():
        run_all()
    print("\nDone. Outputs are in outputs/; start the dashboard with `make dashboard`.")


if __name__ == "__main__":
    main()
