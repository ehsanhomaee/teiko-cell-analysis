"""Part 4: melanoma PBMC baseline samples from miraclib-treated patients.

All filtering is done in SQL against the database so the same queries can be
reused by the dashboard.
"""

from .db import output_path, query

BASELINE_SAMPLES_SQL = """
    SELECT
        s.sample_id                 AS sample,
        s.subject_id                AS subject,
        sub.project_id              AS project,
        sub.condition,
        sub.treatment,
        sub.response,
        sub.sex,
        sub.age,
        s.sample_type,
        s.time_from_treatment_start
    FROM samples  AS s
    JOIN subjects AS sub ON sub.subject_id = s.subject_id
    WHERE sub.condition = 'melanoma'
      AND sub.treatment = 'miraclib'
      AND s.sample_type = 'PBMC'
      AND s.time_from_treatment_start = 0
"""

# The three summaries all start from the baseline sample set above.
SAMPLES_PER_PROJECT_SQL = f"""
    WITH baseline AS ({BASELINE_SAMPLES_SQL})
    SELECT project, COUNT(*) AS n_samples
    FROM baseline
    GROUP BY project
    ORDER BY project
"""

# Responders and sex are subject attributes, so count distinct subjects
# rather than samples (here they happen to be equal: one baseline sample each).
SUBJECTS_BY_RESPONSE_SQL = f"""
    WITH baseline AS ({BASELINE_SAMPLES_SQL})
    SELECT response, COUNT(DISTINCT subject) AS n_subjects
    FROM baseline
    GROUP BY response
    ORDER BY response
"""

SUBJECTS_BY_SEX_SQL = f"""
    WITH baseline AS ({BASELINE_SAMPLES_SQL})
    SELECT sex, COUNT(DISTINCT subject) AS n_subjects
    FROM baseline
    GROUP BY sex
    ORDER BY sex
"""


def baseline_samples(conn=None):
    return query(BASELINE_SAMPLES_SQL + " ORDER BY s.sample_id", conn)


def samples_per_project(conn=None):
    return query(SAMPLES_PER_PROJECT_SQL, conn)


def subjects_by_response(conn=None):
    df = query(SUBJECTS_BY_RESPONSE_SQL, conn)
    df["response"] = df["response"].map({"yes": "responder", "no": "non-responder"})
    return df


def subjects_by_sex(conn=None):
    df = query(SUBJECTS_BY_SEX_SQL, conn)
    df["sex"] = df["sex"].map({"M": "male", "F": "female"})
    return df


def run(conn=None):
    samples = baseline_samples(conn)
    by_project = samples_per_project(conn)
    by_response = subjects_by_response(conn)
    by_sex = subjects_by_sex(conn)

    samples.to_csv(output_path("baseline_melanoma_miraclib_pbmc_samples.csv"), index=False)
    with open(output_path("baseline_subset_summary.txt"), "w") as fh:
        fh.write(f"Melanoma, miraclib, PBMC, day 0: {len(samples)} samples "
                 f"from {samples['subject'].nunique()} subjects\n\n")
        for title, table in [("Samples per project", by_project),
                             ("Subjects by response", by_response),
                             ("Subjects by sex", by_sex)]:
            fh.write(f"{title}\n{table.to_string(index=False)}\n\n")

    print(f"\nPart 4: {len(samples)} baseline melanoma PBMC samples from "
          f"{samples['subject'].nunique()} miraclib-treated subjects")
    print(by_project.to_string(index=False))
    print(by_response.to_string(index=False))
    print(by_sex.to_string(index=False))
    return {"samples": samples, "by_project": by_project,
            "by_response": by_response, "by_sex": by_sex}
