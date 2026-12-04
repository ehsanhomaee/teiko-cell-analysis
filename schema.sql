-- Schema for the Loblaw Bio cell-count data.
--
-- The CSV is one wide row per sample, but most of the columns describe the
-- subject (patient), not the sample. Each subject has 3 samples, so storing
-- age/sex/condition/treatment/response on every sample row would repeat them.
-- The tables below split the data by what each column actually describes:
--
--   projects     one row per project
--   subjects     one row per patient (subject-level metadata)
--   samples      one row per biological sample (sample-level metadata)
--   populations  the list of immune cell populations that were counted
--   cell_counts  one row per (sample, population) with the raw count
--
-- Keeping cell counts in long format means a new population (e.g. "treg")
-- is just new rows, not a schema change.

PRAGMA foreign_keys = ON;

CREATE TABLE projects (
    project_id  TEXT PRIMARY KEY
);

CREATE TABLE subjects (
    subject_id  TEXT PRIMARY KEY,
    project_id  TEXT NOT NULL REFERENCES projects (project_id),
    condition   TEXT NOT NULL,                       -- indication, e.g. melanoma
    age         INTEGER,
    sex         TEXT CHECK (sex IN ('M', 'F')),
    treatment   TEXT NOT NULL,                       -- 'none' for untreated subjects
    response    TEXT CHECK (response IN ('yes', 'no'))  -- NULL when not applicable
);

CREATE TABLE samples (
    sample_id                  TEXT PRIMARY KEY,
    subject_id                 TEXT NOT NULL REFERENCES subjects (subject_id),
    sample_type                TEXT NOT NULL,        -- PBMC or WB
    time_from_treatment_start  INTEGER NOT NULL      -- days
);

CREATE TABLE populations (
    population  TEXT PRIMARY KEY
);

CREATE TABLE cell_counts (
    sample_id   TEXT NOT NULL REFERENCES samples (sample_id),
    population  TEXT NOT NULL REFERENCES populations (population),
    count       INTEGER NOT NULL CHECK (count >= 0),
    PRIMARY KEY (sample_id, population)
);

-- Indexes for the filters used in the analysis (indication / treatment,
-- sample type, timepoint) and for joining samples back to subjects.
CREATE INDEX idx_subjects_condition_treatment ON subjects (condition, treatment);
CREATE INDEX idx_samples_subject ON samples (subject_id);
CREATE INDEX idx_samples_type_time ON samples (sample_type, time_from_treatment_start);

-- Part 2: relative frequency of each population within each sample.
CREATE VIEW sample_frequencies AS
SELECT
    cc.sample_id                                       AS sample,
    SUM(cc.count) OVER (PARTITION BY cc.sample_id)     AS total_count,
    cc.population                                      AS population,
    cc.count                                           AS count,
    100.0 * cc.count / SUM(cc.count) OVER (PARTITION BY cc.sample_id) AS percentage
FROM cell_counts AS cc;

-- Convenience view: the frequency table joined to all sample/subject metadata.
CREATE VIEW sample_frequencies_annotated AS
SELECT
    f.sample, f.total_count, f.population, f.count, f.percentage,
    s.subject_id AS subject, s.sample_type, s.time_from_treatment_start,
    sub.project_id AS project, sub.condition, sub.age, sub.sex,
    sub.treatment, sub.response
FROM sample_frequencies AS f
JOIN samples  AS s   ON s.sample_id = f.sample
JOIN subjects AS sub ON sub.subject_id = s.subject_id;
