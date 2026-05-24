-- 📌 Project Title: Real-World Survival and Safety Outcomes in Advanced NSCLC Treated with Immune Checkpoint Inhibitors
/* sections:
Study Design
Cohort Definition
Biomarker Stratification
Survival Analysis
Safety Analysis
Bias & Limitations
Sensitivity Analyses
Key Findings */

/*
Phase I — Descriptive RWE Study
Cohort construction
PD-L1 stratification
KM survival
Cox regression
AE incidence
Bias discussion

Phase II — Causal Inference Extension
Add chemotherapy comparator
Propensity score modeling
IPTW
Doubly robust estimation (TSMLE)
Treatment × PD-L1 interaction
Sensitivity analysis for missing biomarker data */


-- ======================================================================
-- RWE PROJECT 1: FEASIBILITY ANALYSIS & COHORT DEFINITION
-- Advanced NSCLC - Real-World Evidence Study
-- ======================================================================
-- Purpose: Define high-quality advanced NSCLC cohort for survival analysis
-- Deliverables: first_line_io_cohort, project2_analytic_cohort
-- Next: Project 2 (Survival Analysis), Project 3 (Causal Inference)
-- ======================================================================

-- STEP-1: Schema & Search Path
-- Schema already created manually in pgAdmin; just set the search path here.
CREATE SCHEMA IF NOT EXISTS rwe_io_chemo_project;
SET search_path TO rwe_io_chemo_project;
SELECT current_schema();  -- should return: rwe_io_chemo_project

-- STEP-2: Table Design & Enable Relationships
-- NOTE: Tables already exist with imported data — IF NOT EXISTS prevents errors.
-- PATIENTS (Core Dimension)
CREATE TABLE IF NOT EXISTS patients 
(
    patient_id        VARCHAR PRIMARY KEY NOT NULL,
    sex               VARCHAR(10),
    birth_year        INT,
    enrollment_start  DATE,
    enrollment_end    DATE
);

-- DIAGNOSIS (EMR + Claims Hybrid)
CREATE TABLE IF NOT EXISTS diagnoses 
(
    diagnosis_id   SERIAL PRIMARY KEY,
    patient_id     VARCHAR NOT NULL,
    diagnosis_date DATE NOT NULL,
    icd_code       VARCHAR(10),
    cancer_type    VARCHAR(50),
    stage          VARCHAR(10),
    metastatic     BOOLEAN,
    source         VARCHAR(20),  -- EMR / CLAIMS
    FOREIGN KEY (patient_id) REFERENCES patients(patient_id)
);

-- BIOMARKERS (Sparse by Design)
CREATE TABLE IF NOT EXISTS biomarkers 
(
    biomarker_id  SERIAL PRIMARY KEY,
    patient_id    VARCHAR NOT NULL,
    biomarker     VARCHAR(50),   -- PD-L1, EGFR, ALK
    value_numeric NUMERIC,
    value_text    VARCHAR(50),
    test_method   VARCHAR(50),   -- IHC, NGS, PCR
    test_date     DATE,
    FOREIGN KEY (patient_id) REFERENCES patients(patient_id)
);

-- TREATMENTS (Most Important Table)
CREATE TABLE IF NOT EXISTS treatments 
(
    treatment_id  SERIAL PRIMARY KEY,
    patient_id    VARCHAR NOT NULL,
    drug_name     VARCHAR(100),
    regimen       VARCHAR(100),
    start_date    DATE NOT NULL,
    end_date      DATE,
    route         VARCHAR(20),
    intent        VARCHAR(20),  -- systemic, adjuvant
    FOREIGN KEY (patient_id) REFERENCES patients(patient_id)
);

-- VISITS (AGO Check Dependency)
CREATE TABLE IF NOT EXISTS visits 
(
    visit_id    SERIAL PRIMARY KEY,
    patient_id  VARCHAR NOT NULL,
    visit_date  DATE,
    visit_type  VARCHAR(50),
    FOREIGN KEY (patient_id) REFERENCES patients(patient_id)
);

-- DEATH (Censoring Safety)
CREATE TABLE IF NOT EXISTS death 
(
    patient_id  VARCHAR PRIMARY KEY NOT NULL,
    death_date  DATE,
    FOREIGN KEY (patient_id) REFERENCES patients(patient_id)
);

-- ADVERSE EVENTS
CREATE TABLE IF NOT EXISTS adverse_events 
(
    ae_id       SERIAL PRIMARY KEY,
    patient_id  VARCHAR NOT NULL,
    ae_date     DATE,
    ae_term     VARCHAR(100),
    severity    VARCHAR(20),
    FOREIGN KEY (patient_id) REFERENCES patients(patient_id)
);

-- Data validation queries
SELECT COUNT(*) FROM patients;  
-- 500 patients in the dataset

SELECT COUNT(*) FROM treatments;  
-- 650 treatment records (500 unique patients, some with multiple drugs)

-- ======================================================================
-- STEP-3: FEASIBILITY ANALYSIS
-- Business Question: "How many Stage III-IV NSCLC patients are eligible 
-- for IO-based real-world analysis with sufficient follow-up?"
-- ======================================================================

-- STEP-3A: Base Cohort — NSCLC Patients
CREATE TEMP TABLE base_nsclc AS
SELECT DISTINCT
    d.patient_id,
    d.diagnosis_date,
    d.cancer_type,
    d.stage,
    d.metastatic
FROM diagnoses d
WHERE UPPER(TRIM(d.cancer_type)) = 'NSCLC';

SELECT COUNT(DISTINCT patient_id) FROM base_nsclc;
-- Result: 500 patients diagnosed with NSCLC

-- STEP-3B: Advanced / Metastatic Disease (Stage IV OR Metastatic)
CREATE TEMP TABLE stage4_met AS
SELECT *
FROM base_nsclc
WHERE stage = 'IV' OR metastatic = TRUE;

SELECT COUNT(DISTINCT patient_id) FROM stage4_met;
-- Result: 309 patients with advanced NSCLC (85.2%)

-- STEP-3C: Continuous Enrollment ≥ 6 Months
-- NOTE: enrollment_end = NULL means coverage is still active
-- Actively enrolled patients (enrollment_end IS NULL) are INCLUDED
CREATE TEMP TABLE advanced_enrolled AS
SELECT
    s.patient_id,
    p.enrollment_start,
    p.enrollment_end
FROM stage4_met s
INNER JOIN patients p ON s.patient_id = p.patient_id
WHERE COALESCE(p.enrollment_end, CURRENT_DATE) >= p.enrollment_start + INTERVAL '180 days';

SELECT COUNT(DISTINCT patient_id) FROM advanced_enrolled;
-- Result: 309 patients with ≥6 months enrollment

-- STEP-3D: Oncology Visit Density (≥2 Visits)
CREATE TEMP TABLE enrolled_visits AS
SELECT
    ae.patient_id,
    COUNT(*) AS visit_count
FROM advanced_enrolled ae
INNER JOIN visits v ON ae.patient_id = v.patient_id
GROUP BY ae.patient_id
HAVING COUNT(*) >= 2;

SELECT COUNT(DISTINCT patient_id) FROM enrolled_visits;
-- Result: 309 patients with ≥2 visits

-- STEP-3E: IO Treatment Exposure (Pembrolizumab)
CREATE TEMP TABLE io_treated AS
SELECT DISTINCT
    ev.patient_id,
    t.drug_name,
    t.start_date AS index_date
FROM enrolled_visits ev
INNER JOIN treatments t ON ev.patient_id = t.patient_id
WHERE LOWER(TRIM(t.drug_name)) LIKE '%pembrolizumab%';

SELECT COUNT(DISTINCT patient_id) FROM io_treated;
-- Result: 211 IO-treated patients

-- Chemo Treatment Exposure (Docetaxel)
CREATE TEMP TABLE chemo_treated AS
SELECT DISTINCT
    ev.patient_id,
    t.drug_name,
    t.start_date AS index_date
FROM enrolled_visits ev
INNER JOIN treatments t ON ev.patient_id = t.patient_id
WHERE LOWER(TRIM(t.drug_name)) LIKE '%docetaxel%';
  
SELECT COUNT(DISTINCT patient_id) FROM chemo_treated;
-- Result: 193 chemo-treated patients

-- Dual-Exposed Patients (Chemo + IO)
-- NOTE: Treatment exposure ≠ line of therapy
-- This identifies patients who received BOTH drugs at any point
CREATE TEMP TABLE comb_treated AS
SELECT ev.patient_id
FROM enrolled_visits ev
INNER JOIN treatments t ON ev.patient_id = t.patient_id
WHERE LOWER(TRIM(t.drug_name)) LIKE '%docetaxel%'
   OR LOWER(TRIM(t.drug_name)) LIKE '%pembrolizumab%'
GROUP BY ev.patient_id
HAVING COUNT(DISTINCT
       CASE 
         WHEN LOWER(TRIM(t.drug_name)) LIKE '%docetaxel%' THEN 'DTX'
         WHEN LOWER(TRIM(t.drug_name)) LIKE '%pembrolizumab%' THEN 'IO'
       END) = 2;

SELECT COUNT(DISTINCT patient_id) FROM comb_treated;
-- Result: 95 dual-exposed patients

-- Final Dual-Exposed List with Treatment Dates
CREATE TEMP TABLE final_dual_list AS
SELECT
    ct.patient_id,
    t.drug_name,
    t.start_date AS index_date
FROM comb_treated ct
JOIN treatments t ON ct.patient_id = t.patient_id
WHERE LOWER(TRIM(t.drug_name)) LIKE '%docetaxel%'
   OR LOWER(TRIM(t.drug_name)) LIKE '%pembrolizumab%'
ORDER BY ct.patient_id, t.start_date;

SELECT COUNT(DISTINCT patient_id) FROM final_dual_list;
-- Result: 95 dual-exposed patients

-- STEP-3F: AGO-CHECK (Active Follow-Up)
-- AGO = Active Follow-up / At-risk Oncology population
-- Excludes early deaths to prevent immortal-time bias
CREATE TEMP TABLE ago_check_active AS
SELECT DISTINCT
    i.patient_id,
    v.visit_date,
    i.index_date,
    d.death_date
FROM io_treated i
INNER JOIN visits v 
    ON i.patient_id = v.patient_id
   AND v.visit_date > i.index_date
LEFT JOIN death d ON i.patient_id = d.patient_id
WHERE d.death_date IS NULL 
   OR d.death_date > i.index_date + INTERVAL '30 days';
-- Result: 1035 entries

SELECT COUNT(DISTINCT patient_id) FROM ago_check_active;
-- Result: 199 IO-treated patients with active follow-up

-- STEP-3G: Feasibility Funnel Summary
SELECT 'Base NSCLC' AS step, COUNT(DISTINCT patient_id) AS patients FROM base_nsclc
UNION ALL
SELECT 'Stage IV / Metastatic', COUNT(DISTINCT patient_id) FROM stage4_met
UNION ALL
SELECT '≥6m Enrollment', COUNT(DISTINCT patient_id) FROM advanced_enrolled
UNION ALL
SELECT '≥2 Visits', COUNT(DISTINCT patient_id) FROM enrolled_visits
UNION ALL
SELECT 'IO Treated', COUNT(DISTINCT patient_id) FROM io_treated
UNION ALL
SELECT 'Chemo Treated', COUNT(DISTINCT patient_id) FROM chemo_treated
UNION ALL
SELECT 'Dual-Exposed (Chemo & IO)', COUNT(DISTINCT patient_id) FROM final_dual_list
UNION ALL
SELECT 'AGO Eligible (IO-focused)', COUNT(DISTINCT patient_id) FROM ago_check_active;

/* ============================================================
   FEASIBILITY FUNNEL RESULTS
   ============================================================
   Base NSCLC:                      500 patients
   Stage IV / Metastatic:           309 patients (61.8%)
   ≥6m Enrollment:                  309 patients
   ≥2 Visits:                       309 patients
   IO Treated (any line):           211 patients
   Chemo Treated:                   193 patients
   Dual-Exposed (Chemo & IO):       95 patients
   AGO Eligible (IO-focused):       199 patients
   ============================================================ */

-- ======================================================================
-- STEP-4: DEMOGRAPHICS & BASELINE CHARACTERISTICS
-- ======================================================================

-- STEP-4.1: Define Index Date (First Treatment Start)
CREATE TEMP TABLE index_dates AS
SELECT
    patient_id,
    MIN(start_date) AS index_date
FROM treatments
GROUP BY patient_id;
-- Result: 500 patient records

-- STEP-4.2: Baseline Demographics (at Index)
CREATE TEMP TABLE age_index AS
SELECT
    p.sex,
    EXTRACT(YEAR FROM i.index_date) - p.birth_year AS age_at_index,
    COUNT(*) AS patients
FROM patients p
INNER JOIN index_dates i USING (patient_id)
GROUP BY 1, 2
ORDER BY age_at_index;
-- Result: 47 entries

SELECT sex, COUNT(patients) 
FROM age_index
GROUP BY 1;
-- Result: "Female"-23 and "Male"-24

-- STEP-4.3: Baseline Clinical Profile (Pre-Index)
SELECT
    d.stage,
    d.metastatic,
    COUNT(DISTINCT d.patient_id) AS patients
FROM diagnoses d
INNER JOIN index_dates i
  ON d.patient_id = i.patient_id
 AND d.diagnosis_date <= i.index_date
GROUP BY 1, 2;
-- result:
-- "IIIA"	false	61
-- "IIIB"	false	130
-- "IVA"	true	180
-- "IVB"	true	129

-- ======================================================================
-- STEP-5: ELIGIBLE NSCLC PATIENTS (Age ≥18, Stage III-IV)
-- ======================================================================

-- Create table of eligible adult patients with advanced NSCLC
DROP TABLE IF EXISTS eligible_nsclc_patients;
CREATE TABLE eligible_nsclc_patients AS
SELECT DISTINCT 
    p.patient_id, 
    EXTRACT(YEAR FROM i.index_date) - p.birth_year AS age_at_index, 
    p.sex
FROM patients p
INNER JOIN diagnoses d USING (patient_id)
INNER JOIN index_dates i USING (patient_id)
WHERE d.cancer_type = 'NSCLC'
  AND d.stage IN ('IIIA','IIIB', 'IVA', 'IVB')
  AND (EXTRACT(YEAR FROM i.index_date) - p.birth_year) >= 18
ORDER BY age_at_index;
-- Result: 500 eligible patients

-- ======================================================================
-- STEP-6: LINE OF THERAPY (LOT) DEMONSTRATION
-- ======================================================================

-- NOTE: This demonstrates line-of-therapy logic using DENSE_RANK
-- In this synthetic dataset, each patient has only 1-2 drug records
WITH LOT AS 
(
    SELECT
        patient_id,
        drug_name,
        start_date,
        DENSE_RANK() OVER (
            PARTITION BY patient_id
            ORDER BY start_date
        ) AS line_of_therapy
    FROM treatments
)
SELECT DISTINCT patient_id, line_of_therapy, COUNT(*) AS patients
FROM LOT
GROUP BY patient_id, line_of_therapy
ORDER BY patient_id, line_of_therapy;
-- Result: 650 entries (Mostly LOT = 1(Mono/Single exposure); Some cases LOT = 2 (Dual/Comb therapy)

-- ======================================================================
-- STEP-7: BASELINE BIOMARKER STRATIFICATION
-- ======================================================================

/* 
   Purpose:
   - Capture latest PRE-index biomarker status per patient
   - Enable reuse in downstream subgroup & outcome analyses
   
   Logic:
   - One patient can have multiple biomarkers (EGFR, ALK, PD-L1, etc.)
   - For each biomarker, retain most recent test BEFORE index date
   - DISTINCT ON ensures single baseline value per patient-biomarker pair
*/

-- STEP-7.1: Baseline Biomarkers
DROP TABLE IF EXISTS baseline_biomarkers;
CREATE TABLE baseline_biomarkers AS
SELECT DISTINCT ON (b.patient_id, b.biomarker)
    b.patient_id,
    b.biomarker,
    b.value_text,
    b.value_numeric,
    b.test_date
FROM biomarkers b
INNER JOIN index_dates i USING (patient_id)
WHERE b.test_date <= i.index_date
ORDER BY b.patient_id, b.biomarker, b.test_date DESC;
-- Result: ~1500 records (patients may appear multiple times, 3 biomarkers/patient = EGFR, ALK, PD-L1)

/* Example:
Patient-1: "ALK" | "Neg" ;  "EGFR" | "WT" ;  "PD-L1" | "1-49%"
Patient-2: "ALK" | "Neg" ; "EGFR" | "Mut" ; "PD-L1" | "unknown"
*/

-- STEP-7.2: Biomarker Distribution
SELECT
    biomarker,
    value_text,
    COUNT(DISTINCT patient_id) AS patients,
    value_numeric
FROM baseline_biomarkers
GROUP BY 1, 2, 4
ORDER BY biomarker, patients DESC;

-- Result:
/* 
"ALK"	"Neg"	482	
"ALK"	"Pos"	18	
"EGFR"	"WT"	428	
"EGFR"	"Mut"	72	
"PD-L1"	"1-49%"	168	
"PD-L1"	">=50%"	153	
"PD-L1"	"unknown"	99	
"PD-L1"	"<1%"	80	
*/

/* 
   Clinical Context:
   - PD-1: receptor on activated T cells
   - PD-L1 / PD-L2: ligands on tumor & immune cells
   - Pembrolizumab blocks PD-1, preventing ligand binding

   Clinical Relevance:
   - PD-L1 ≥50% → strongest single-agent IO benefit
   - PD-L1 1–49% → conditional IO benefit
   - PD-L1 <1% → IO often combined with chemotherapy
*/

-- STEP-7.3: PD-L1 Stratification (Clinically Meaningful Bins)
DROP TABLE IF EXISTS pdl1_status;
CREATE TEMP TABLE pdl1_status AS
SELECT
    patient_id,
    biomarker,
    value_text,
    CASE
        WHEN value_text = '>=50%' THEN 'PDL1_High'
        WHEN value_text = '1-49%' THEN 'PDL1_Low'
        WHEN value_text = '<1%' THEN 'PDL1_Null'
        WHEN value_text = 'unknown' THEN 'PDL1_Unknown'
        ELSE 'PDL1_INVALID'
    END AS pdl1_group
FROM baseline_biomarkers
WHERE biomarker = 'PD-L1';
-- NOTE: Explicitly classified PD-L1 NULLs as 'UNKNOWN' rather than dropping them, because NULL biomarker data is informative in RWE

SELECT pdl1_group, COUNT(patient_id) AS total_count
FROM pdl1_status
GROUP BY pdl1_group;
-- Result: PD-L1 'Unknown' records = 99

-- ======================================================================
-- STEP-8: FIRST-LINE ANALYTIC COHORT
-- Purpose: Build the primary analysis table that defines each patient's
--          treatment arm, PD-L1 group, and real-world OS endpoint.
--          This table is the anchor for ALL downstream Phase 2 / Phase 3 work.
-- ======================================================================

-- WHY a separate STEP-8?
--   Steps 3-7 answered "who is in scope?" (feasibility).
--   Step 8 answers "what happened to them?" (outcomes).
--   Keeping these separate mirrors the SAP structure in regulatory submissions.

-- ── 8.1: Line-of-Therapy Ranking ────────────────────────
-- ── 8.1: Line-of-Therapy Ranking ─────────────────────────────────────────
-- Logic: rank each drug by start_date per patient → first drug = LOT 1
-- In real data this handles multi-drug regimens; synthetic data has 1-2 drugs
DROP TABLE IF EXISTS lot_ranked;
CREATE TEMP TABLE lot_ranked AS
SELECT
    patient_id,
    drug_name,
    start_date,
    end_date,
    DENSE_RANK() OVER (
        PARTITION BY patient_id
        ORDER BY start_date
    ) AS line_of_therapy
FROM treatments;
-- Result: 650 entries (Majorily IO, followed by chemo and some Dual-IO + Chemo)

-- ── 8.2: First-Line Treatment per Patient ────────────────────────────────
-- Keep only LOT = 1 (index treatment defining the treatment arm)
DROP TABLE IF EXISTS first_line_tx;
CREATE TEMP TABLE first_line_tx AS
SELECT DISTINCT ON (patient_id)
    patient_id,
    drug_name,
    start_date  AS index_date,
    end_date    AS tx_end_date,
    CASE
        WHEN LOWER(TRIM(drug_name)) LIKE '%pembrolizumab%' THEN 'IO'
        WHEN LOWER(TRIM(drug_name)) LIKE '%docetaxel%'     THEN 'Chemo'
        ELSE 'Other'
    END AS treatment_arm
FROM lot_ranked
WHERE line_of_therapy = 1
ORDER BY patient_id, start_date;
-- Result: 500 records

-- Confirm arm counts
SELECT treatment_arm, COUNT(*) AS n FROM first_line_tx GROUP BY treatment_arm;
-- Result: ~295 IO, ~205 Chemo

-- ── 8.3: PD-L1 Join ──────────────────────────────────────────────────────
-- One PD-L1 value per patient from baseline_biomarkers (built in Step 7)
DROP TABLE IF EXISTS pdl1_per_patient;
CREATE TEMP TABLE pdl1_per_patient AS
SELECT DISTINCT ON (patient_id)
    patient_id,
    CASE
        WHEN value_text = '>=50%'   THEN 'PDL1_HIGH'
        WHEN value_text = '1-49%'   THEN 'PDL1_LOW'
        WHEN value_text = '<1%'     THEN 'PDL1_NEG'
        WHEN value_text = 'unknown' THEN 'PDL1_UNKNOWN'
        ELSE                             'PDL1_UNKNOWN'
    END AS pdl1_group,
    value_numeric AS pdl1_tps
FROM baseline_biomarkers
WHERE biomarker = 'PD-L1'
ORDER BY patient_id, test_date DESC;

-- Confirm distribution
SELECT pdl1_group, COUNT(*) AS n FROM pdl1_per_patient GROUP BY pdl1_group ORDER BY n DESC;
-- Result: All patients shows PDL1_Unknown, 500 records

-- ── 8.4: rwOS Endpoint Construction ──────────────────────────────────────
-- rwOS = days from index_date to death_date (event=1) or last known date (event=0)
-- Censoring rule: if no death record → censored at enrollment_end or CURRENT_DATE
DROP TABLE IF EXISTS rw_os_endpoints;
CREATE TEMP TABLE rw_os_endpoints AS
SELECT
    ft.patient_id,
    ft.index_date,
    d.death_date,
    CASE WHEN d.death_date IS NOT NULL THEN 1 ELSE 0 END AS os_event,
    COALESCE(d.death_date, p.enrollment_end, CURRENT_DATE) AS os_end_date,
    COALESCE(d.death_date, p.enrollment_end, CURRENT_DATE) - ft.index_date AS os_days
FROM first_line_tx ft
LEFT JOIN death    d ON ft.patient_id = d.patient_id
LEFT JOIN patients p ON ft.patient_id = p.patient_id
WHERE COALESCE(d.death_date, p.enrollment_end, CURRENT_DATE) >= ft.index_date;

-- ── 8.5: rwPFS Endpoint Construction ─────────────────────────────────────
-- rwPFS = days from index_date to treatment discontinuation OR death (whichever first)
-- Treatment discontinuation proxy = tx_end_date from first-line record
DROP TABLE IF EXISTS rw_pfs_endpoints;
CREATE TEMP TABLE rw_pfs_endpoints AS
SELECT
    ft.patient_id,
    ft.index_date,
    ft.tx_end_date,
    d.death_date,
    -- PFS event = treatment stopped OR death occurred
    CASE
        WHEN ft.tx_end_date IS NOT NULL OR d.death_date IS NOT NULL THEN 1
        ELSE 0
    END AS pfs_event,
    -- PFS time = earliest of: tx_end, death, censoring
    LEAST(
        COALESCE(ft.tx_end_date,  CURRENT_DATE),
        COALESCE(d.death_date,    CURRENT_DATE),
        COALESCE(p.enrollment_end, CURRENT_DATE)
    ) - ft.index_date AS pfs_days
FROM first_line_tx ft
LEFT JOIN death    d ON ft.patient_id = d.patient_id
LEFT JOIN patients p ON ft.patient_id = p.patient_id;

-- ── 8.6: Build Final Analytic Cohort Table ────────────────────────────────
-- This is the ANCHOR TABLE for all Phase 2 and Phase 3 analyses.
-- One row per patient, fully characterised at index date.
DROP TABLE IF EXISTS first_line_analytic_cohort;
CREATE TABLE first_line_analytic_cohort AS
SELECT
    ft.patient_id, ft.drug_name, ft.treatment_arm, ft.index_date, ft.tx_end_date,
    p.sex,
    EXTRACT(YEAR FROM ft.index_date)::INT - p.birth_year AS age_at_index,
    p.enrollment_start, p.enrollment_end,
    d.stage, d.metastatic,
    COALESCE(pdl.pdl1_group, 'PDL1_UNKNOWN') AS pdl1_group,
    pdl.pdl1_tps,
    os.death_date, os.os_event, os.os_end_date, os.os_days,
    pfs.pfs_event, pfs.pfs_days
FROM first_line_tx       ft
JOIN patients            p   ON ft.patient_id = p.patient_id
LEFT JOIN diagnoses      d   ON ft.patient_id = d.patient_id
LEFT JOIN pdl1_per_patient pdl ON ft.patient_id = pdl.patient_id
LEFT JOIN rw_os_endpoints  os  ON ft.patient_id = os.patient_id
LEFT JOIN rw_pfs_endpoints pfs ON ft.patient_id = pfs.patient_id
WHERE ft.treatment_arm IN ('IO', 'Chemo')
ORDER BY ft.patient_id;
-- Note: pdl1-tps - is null column [can be dropped if not useful], remaining columns are useful + appropriate

-- Quick check
SELECT treatment_arm, COUNT(*) AS n, 
       ROUND(AVG(os_days)) AS avg_os_days,
       SUM(os_event) AS deaths
FROM first_line_analytic_cohort
GROUP BY treatment_arm;
-- Outcomes: Avg_OS = 337 for chemo and 499 for IO

-- ======================================================================
-- STEP-9: VALIDATION & 10-POINT QUALITY CHECKLIST
-- ======================================================================

-- 9.1: Total cohort size
SELECT COUNT(*) AS total_patients FROM first_line_analytic_cohort;

-- 9.2: No duplicate patient IDs
SELECT patient_id, COUNT(*) AS n
FROM first_line_analytic_cohort
GROUP BY patient_id
HAVING COUNT(*) > 1;
-- Result: 0 rows (each patient appears exactly once) [Duplicate check]

-- 9.3: Negative time check (index_date after death/end) — should be 0
SELECT COUNT(*) AS negative_os_days
FROM first_line_analytic_cohort
WHERE os_days < 0;
-- Result: 0 rows as expected

-- 9.4: PD-L1 coverage
SELECT pdl1_group, COUNT(*) AS n,
       ROUND(COUNT(*) * 100.0 / SUM(COUNT(*)) OVER (), 1) AS pct
FROM first_line_analytic_cohort
GROUP BY pdl1_group ORDER BY n DESC;
-- Result: PDL1-group stratification (same as step-7 and step-8.3)

-- 9.5: Event rate by arm
SELECT treatment_arm,
       COUNT(*) AS n,
       SUM(os_event) AS events,
       ROUND(SUM(os_event) * 100.0 / COUNT(*), 1) AS event_rate_pct,
       ROUND(AVG(os_days)) AS median_followup_approx
FROM first_line_analytic_cohort
GROUP BY treatment_arm;
-- Results: Median follow-up = 337 for chemo and 499 for IO

-- 9.6: Age distribution sanity check
SELECT treatment_arm,
       ROUND(AVG(age_at_index), 1) AS mean_age,
       MIN(age_at_index) AS min_age,
       MAX(age_at_index) AS max_age
FROM first_line_analytic_cohort
GROUP BY treatment_arm;
/*
Age-distribution check:
Treatment     Avg   Min Max
"Chemo"	      69.7	57	80
"IO"	      68.1	58	80
*/

-- 9.7: Sex distribution
SELECT treatment_arm, sex, COUNT(*) AS n
FROM first_line_analytic_cohort
GROUP BY treatment_arm, sex ORDER BY treatment_arm, sex;
/*
Treatment  sex      n(count)
"Chemo"	 "Female"	86
"Chemo"  "Male"	    119
"IO"	 "Female"	131
"IO"	 "Male"	    164
*/

-- 9.8: Stage distribution
SELECT treatment_arm, stage, COUNT(*) AS n
FROM first_line_analytic_cohort
GROUP BY treatment_arm, stage ORDER BY treatment_arm, stage;
/*
"Chemo"	"IIIA"	20
"Chemo"	"IIIB"	57
"Chemo"	"IVA"	72
"Chemo"	"IVB"	56
"IO"	"IIIA"	41
"IO"	"IIIB"	73
"IO"	"IVA"	108
"IO"	"IVB"	73
*/

-- 9.9: Confirm baseline_biomarkers table was created
SELECT COUNT(*) FROM baseline_biomarkers;
-- Result: 1500 as previously filtered

-- 9.10: Confirm eligible_nsclc_patients was created
SELECT COUNT(*) FROM eligible_nsclc_patients;
-- Result: 500 eligible patients

-- ======================================================================
-- STEP-10: SURVIVAL-READY EXPORT VIEW (for Phase 2 R)
-- ======================================================================
-- Creates a clean view that the Phase 2 R script reads directly.
-- R loads this as the input dataframe — no further transformation needed.

DROP VIEW IF EXISTS v_survival_export;
CREATE VIEW v_survival_export AS
SELECT
    patient_id,
    treatment_arm,                              -- grouping variable for KM / Cox
    pdl1_group,                                 -- subgroup variable
    sex,
    age_at_index,
    stage,
    metastatic::INT          AS metastatic_flag,
    os_days,
    os_event,
    pfs_days,
    pfs_event,
    EXTRACT (YEAR FROM index_date)::INT AS index_year
FROM first_line_analytic_cohort
WHERE os_days >= 0                              -- exclude any negative-time records
  AND treatment_arm IN ('IO', 'Chemo');

-- Final confirmation
SELECT treatment_arm, COUNT(*) AS n, SUM(os_event) AS deaths
FROM v_survival_export
GROUP BY treatment_arm;
/*
Arm     total(n) death(n)
"Chemo"  205	  182
"IO"	 295	  187
*/

-- ======================================================================
-- PHASE 1 COMPLETE
-- Deliverables:
--   TABLE  rwe_io_chemo_project.first_line_analytic_cohort  (primary)
--   TABLE  rwe_io_chemo_project.baseline_biomarkers
--   TABLE  rwe_io_chemo_project.eligible_nsclc_patients
--   VIEW   rwe_io_chemo_project.v_survival_export           (Phase 2 input)
-- Next:
--   Run 02_survival_prep.sql  → AE views + survival table
--   Run 02_survival_analysis.R in RStudio
-- ======================================================================
