-- Unified protein half-life database: schema v0.2
-- One row per (protein, sample) measurement. Studies are NEVER averaged together:
-- every value stays tied to its study, sample (cell line/tissue) and method.

PRAGMA foreign_keys = ON;

-- One row per publication / dataset ------------------------------------------
CREATE TABLE study (
    study_id            TEXT PRIMARY KEY,   -- short stable key, e.g. 'li2021_molcell'
    first_author        TEXT NOT NULL,
    year                INTEGER NOT NULL,
    journal             TEXT,
    title               TEXT,
    doi                 TEXT,
    pride_accession     TEXT,               -- ProteomeXchange/PRIDE ID of raw data
    method_class        TEXT NOT NULL,      -- 'cycloheximide_chase', 'pSILAC', '15N', '2H2O', ...
    quantification      TEXT,               -- e.g. 'TMTpro 16-plex, SPS-MS3'
    perturbation        TEXT,               -- e.g. '50 ug/ml cycloheximide'
    timepoints_hours    TEXT,               -- e.g. '0,1,2,4,6,8'
    half_life_meaning   TEXT NOT NULL,      -- what a "half-life" means in THIS study
    half_life_fit       TEXT,               -- how it was calculated
    data_source         TEXT,               -- which supplementary tables were used
    uniprot_release_note TEXT,              -- protein DB used by the authors
    notes               TEXT
);

-- One row per cell line / tissue / condition within a study ------------------
CREATE TABLE sample (
    sample_id       TEXT PRIMARY KEY,       -- '<study_id>:<cell_line>'
    study_id        TEXT NOT NULL REFERENCES study(study_id),
    organism        TEXT NOT NULL,          -- 'Homo sapiens'
    taxid           INTEGER NOT NULL,       -- 9606
    cell_line       TEXT,                   -- NULL for tissue samples
    tissue_origin   TEXT,                   -- tissue/organ the cells derive from
    atcc_id         TEXT,
    sex             TEXT,
    cancer_derived  INTEGER,                -- 1/0/NULL
    proliferating   INTEGER,                -- 1 dividing, 0 non-dividing
    condition       TEXT                    -- free text, e.g. 'untreated start, CHX chase'
);

-- One row per protein (canonical UniProt accession, isoform suffix removed) --
CREATE TABLE protein (
    protein_id      INTEGER PRIMARY KEY,
    uniprot_base    TEXT NOT NULL UNIQUE,
    gene_symbol     TEXT
);

-- One row per protein per sample ----------------------------------------------
-- half_life_status:
--   'half_life_reported'      value present in the study's half-life table
--   'quantified_no_half_life' protein was quantified, but the study reports no half-life
--                              for it (for Li 2021: <15% loss at 8 h, R2 < 0.8, or ECM-excluded).
--                              This is NOT missing data and NOT proof of a long half-life.
--   'half_life_infinite'      the study fitted a rate but published the half-life as infinite
--                              (Zecha 2018: label turned over no faster than the cells divided, so
--                              nothing is left to attribute to degradation). half_life_hours is NULL.
CREATE TABLE measurement (
    measurement_id      INTEGER PRIMARY KEY,
    sample_id           TEXT NOT NULL REFERENCES sample(sample_id),
    protein_id          INTEGER NOT NULL REFERENCES protein(protein_id),
    uniprot_reported    TEXT NOT NULL,      -- one accession as in the paper (may be an isoform)
    accession_group     TEXT,               -- the full ';'-separated protein group as published, for
                                            -- studies that report groups; NULL if single accessions
    isoform             INTEGER,            -- isoform number if reported accession had a suffix
    gene_symbol_reported TEXT,
    n_peptides          INTEGER,
    half_life_status    TEXT NOT NULL CHECK (half_life_status IN
                          ('half_life_reported','quantified_no_half_life','half_life_infinite')),
    half_life_hours     REAL,               -- always converted to hours
    half_life_original  TEXT,               -- value+unit exactly as published
    label_half_time_hours REAL,             -- pulsed SILAC only: time to replace half the label, NOT
                                            -- corrected for cell division (Zecha 2018 'T50%')
    n_curves            INTEGER,            -- fitted curves behind the value, where the study says
    n_replicates        INTEGER,            -- cell culture replicates behind the value
    fit_model           TEXT,               -- 'linear model', 'non-linear model', 'manual inspection'
    r_squared           REAL,
    is_short_lived      INTEGER,            -- the STUDY's own short-lived call; NULL if it makes none
    flags               TEXT,               -- ';'-separated QC flags
    UNIQUE (sample_id, uniprot_reported)
);
CREATE INDEX idx_meas_protein ON measurement(protein_id);
CREATE INDEX idx_meas_sample  ON measurement(sample_id);
CREATE INDEX idx_meas_hl      ON measurement(half_life_hours);

-- Underlying time-course values (long format), for plotting decay curves -------
-- value_type 'sn_sum100'          = Li S1: TMT S/N scaled to sum to 100 across channels
-- value_type 'norm_rel_abundance' = Li S2: scaled to 0 h = 1, long-lived-protein normalised
-- value_type 'label_loss' / 'label_gain' = Zecha S1: old label remaining / new label incorporated, as a
--   fraction of the fully labelled channel. DERIVED: median over a protein's peptide evidence, one
--   value per culture replicate (replicate_index 1..4 = R1..R4)
CREATE TABLE timecourse (
    measurement_id  INTEGER NOT NULL REFERENCES measurement(measurement_id),
    value_type      TEXT NOT NULL,
    timepoint_hours REAL NOT NULL,
    replicate_index INTEGER NOT NULL,       -- 1..n within a timepoint, in column order
    value           REAL,
    PRIMARY KEY (measurement_id, value_type, timepoint_hours, replicate_index)
) WITHOUT ROWID;

-- Per-replicate curve fits as published, for studies that report them ---------------
CREATE TABLE curve_fit (
    measurement_id  INTEGER NOT NULL REFERENCES measurement(measurement_id),
    replicate       TEXT NOT NULL,          -- 'R1'..'R4'
    curve           TEXT NOT NULL,          -- 'synthesis' or 'degradation'
    a               REAL,                   -- curve maximum
    b               REAL,                   -- curve offset
    k_per_hour      REAL,                   -- labelling rate, NOT corrected for cell division
    r_squared       REAL,
    n_evidence      INTEGER,                -- peptide evidence rows behind the curve
    PRIMARY KEY (measurement_id, replicate, curve)
) WITHOUT ROWID;

-- Anything odd found while loading: nothing is silently fixed --------------------
CREATE TABLE load_issue (
    issue_id        INTEGER PRIMARY KEY,
    study_id        TEXT NOT NULL,
    sample_id       TEXT,
    uniprot_reported TEXT,
    issue_type      TEXT NOT NULL,
    detail          TEXT
);

-- Flat, user-facing view: this is what Datasette / the web table should show ----
CREATE VIEW v_halflife AS
SELECT  m.measurement_id,
        p.gene_symbol,
        p.uniprot_base          AS uniprot,
        m.uniprot_reported,
        sa.organism,
        sa.cell_line,
        sa.tissue_origin,
        sa.cancer_derived,
        st.method_class         AS method,
        m.half_life_hours,
        m.half_life_status,
        m.is_short_lived,
        m.r_squared,
        m.fit_model,
        m.n_peptides,
        st.first_author || ' ' || st.year AS study,
        st.pride_accession,
        m.flags
FROM measurement m
JOIN protein p  ON p.protein_id = m.protein_id
JOIN sample sa  ON sa.sample_id = m.sample_id
JOIN study st   ON st.study_id  = sa.study_id;
