-- ======================================================================
-- Phase 2 SQL Prep — Safety Views & Cohort Validation
-- Study  : Real-World Effectiveness of Pembrolizumab vs Docetaxel
--          in Advanced NSCLC — A Target Trial Emulation
-- Purpose: Create AE safety views + validate Phase 1 outputs before
--          running 02_survival_analysis.R in RStudio
-- Prerequisite: 01_cohort_construction.sql must have run successfully
--              (first_line_analytic_cohort and v_survival_export must exist)
-- ======================================================================

-- STEP-1: Schema & Validation Gate
-- ======================================================================
SET search_path TO rwe_io_chemo_project;
SELECT current_schema();  -- should return: rwe_io_chemo_project

-- Confirm Phase 1 deliverables exist before proceeding
SELECT 'first_line_analytic_cohort' AS object, COUNT(*) AS rows FROM first_line_analytic_cohort
UNION ALL
SELECT 'v_survival_export (view)',            COUNT(*) FROM v_survival_export
UNION ALL
SELECT 'baseline_biomarkers',                 COUNT(*) FROM baseline_biomarkers
UNION ALL
SELECT 'eligible_nsclc_patients',             COUNT(*) FROM eligible_nsclc_patients;

/* Results:
   first_line_analytic_cohort  = 500
   v_survival_export (view)    = 500
   baseline_biomarkers         = 1500
   eligible_nsclc_patients     = 500
*/

-- ======================================================================
-- STEP-2: AE Safety Population
-- Purpose: Define the at-risk window for each patient's AE capture.
--          Only AEs occurring ON or AFTER index_date are treatment-emergent.
--          Pre-index AEs reflect disease burden, not treatment toxicity.
-- ======================================================================
DROP VIEW IF EXISTS v_ae_safety_population;
CREATE VIEW v_ae_safety_population AS
SELECT
    c.patient_id,
    c.treatment_arm,
    c.pdl1_group,
    c.index_date,
    c.tx_end_date,
    c.os_end_date,
    -- Count treatment-emergent AEs (on or after index date)
    COUNT(ae.ae_term) AS total_treatment_emergent_aes,
    -- Unique AE terms
    COUNT(DISTINCT ae.ae_term) AS distinct_ae_terms,
    -- Most recent AE date
    MAX(ae.ae_date) AS last_ae_date,
    -- Any AE flag ; did patient have ANY treatment-emergent AE ?
    CASE
        WHEN COUNT(ae.ae_term) > 0 THEN 1
        ELSE 0
    END AS any_ae_flag
FROM first_line_analytic_cohort c
LEFT JOIN adverse_events ae
    ON c.patient_id = ae.patient_id
   AND ae.ae_date >= c.index_date
GROUP BY
    c.patient_id,
    c.treatment_arm,
    c.pdl1_group,
    c.index_date,
    c.tx_end_date,
    c.os_end_date;

-- Quick check: what % of patients had at least one treatment-emergent AE?
SELECT
    treatment_arm,
    COUNT(*) AS total_pts,
    SUM(any_ae_flag) AS pts_with_any_ae,
    ROUND(SUM(any_ae_flag) * 100.0 / COUNT(*), 1) AS ae_incidence_pct
FROM v_ae_safety_population
GROUP BY treatment_arm;

/*
Arm      total_pts     pts_ae     ae_incidence
"Chemo"	 205	        133	        64.9
"IO"	 295	        171	        58.0
*/

-- ======================================================================
-- STEP-3: AE Incidence by Arm and Severity
-- Purpose: Grade-by-arm table — mirrors Table 2 in oncology RWE papers.
--          Severity grades: Mild / Moderate / Severe / Life-threatening
-- ======================================================================
DROP VIEW IF EXISTS v_ae_by_arm_severity;
CREATE VIEW v_ae_by_arm_severity AS
WITH arm_totals AS (
    SELECT treatment_arm, COUNT(*) AS arm_total
    FROM first_line_analytic_cohort
    GROUP BY treatment_arm
)
SELECT
    c.treatment_arm,
    ae.severity,
    COUNT(*)                     AS ae_count,
    COUNT(DISTINCT c.patient_id) AS patients_with_ae,
    at.arm_total,
    ROUND(COUNT(DISTINCT c.patient_id) * 100.0 / at.arm_total, 1) AS incidence_pct
FROM first_line_analytic_cohort c
JOIN adverse_events ae
    ON  c.patient_id = ae.patient_id
    AND ae.ae_date  >= c.index_date
JOIN arm_totals at ON c.treatment_arm = at.treatment_arm
GROUP BY c.treatment_arm, ae.severity, at.arm_total
ORDER BY c.treatment_arm, incidence_pct DESC;

SELECT * FROM v_ae_by_arm_severity;
/*
"Chemo"	"Mild"	108	84	205	41.0
"Chemo"	"Moderate"	102	73	205	35.6
"Chemo"	"Severe"	54	49	205	23.9
"IO"	"Mild"	146	110	295	37.3
"IO"	"Moderate"	130	100	295	33.9
"IO"	"Severe"	70	58	295	19.7
*/

-- ======================================================================
-- STEP-4: Top AE Terms by Arm
-- Purpose: Identify the most frequent adverse event types per treatment arm.
--          Used for safety narrative in regulatory submissions and publications.
-- ======================================================================
DROP VIEW IF EXISTS v_top_ae_terms;
CREATE VIEW v_top_ae_terms AS
SELECT
    c.treatment_arm,
    ae.ae_term,
    ae.severity,
    COUNT(*)                     AS ae_count,
    COUNT(DISTINCT c.patient_id) AS pts_affected,
    ROUND(
        COUNT(DISTINCT c.patient_id) * 100.0
        / (SELECT COUNT(*) FROM first_line_analytic_cohort c2
           WHERE c2.treatment_arm = c.treatment_arm),
        1
    ) AS pt_incidence_pct
FROM first_line_analytic_cohort c
JOIN adverse_events ae
    ON  c.patient_id = ae.patient_id
    AND ae.ae_date  >= c.index_date
GROUP BY c.treatment_arm, ae.ae_term, ae.severity
ORDER BY c.treatment_arm, pts_affected DESC;

-- Top AE terms per arm
SELECT * FROM v_top_ae_terms LIMIT 10;
/*
"Chemo"	"Peripheral Neuropathy"	"Mild"	28	28	13.7
"Chemo"	"Fatigue"	"Moderate"	28	28	13.7
"Chemo"	"Neutropenia"	"Mild"	22	22	10.7
"Chemo"	"Neutropenia"	"Moderate"	22	22	10.7
"Chemo"	"Alopecia"	"Moderate"	21	21	10.2
"Chemo"	"Alopecia"	"Mild"	21	21	10.2
"Chemo"	"Nausea"	"Mild"	20	20	9.8
"Chemo"	"Fatigue"	"Mild"	17	17	8.3
"Chemo"	"Nausea"	"Moderate"	16	16	7.8
"Chemo"	"Neutropenia"	"Severe"	15	15	7.3
*/
-- ======================================================================
-- STEP-5: AE Time-to-First-Event
-- Purpose: Calculate days from index_date to FIRST treatment-emergent AE.
--          Used in R for time-to-AE analysis alongside survival curves.
-- ======================================================================
DROP VIEW IF EXISTS v_time_to_first_ae;
CREATE VIEW v_time_to_first_ae AS
WITH first_ae_date AS (
    SELECT
        c.patient_id,
        c.treatment_arm,
        c.index_date,
        MIN(ae.ae_date) AS first_ae_date
    FROM first_line_analytic_cohort c
    LEFT JOIN adverse_events ae
        ON  c.patient_id = ae.patient_id
        AND ae.ae_date  >= c.index_date
    GROUP BY c.patient_id, c.treatment_arm, c.index_date
),
first_ae_severity AS (
    SELECT DISTINCT ON (f.patient_id)
        f.patient_id,
        ae.severity AS first_ae_severity
    FROM first_ae_date f
    JOIN adverse_events ae
        ON  ae.patient_id = f.patient_id
        AND ae.ae_date    = f.first_ae_date
    ORDER BY f.patient_id, ae.severity
)
SELECT
    f.patient_id,
    f.treatment_arm,
    f.index_date,
    f.first_ae_date,
    f.first_ae_date - f.index_date                     AS days_to_first_ae,
    CASE WHEN f.first_ae_date IS NOT NULL THEN 1 ELSE 0 END AS ae_event,
    s.first_ae_severity
FROM first_ae_date f
LEFT JOIN first_ae_severity s ON f.patient_id = s.patient_id;

-- Distribution of days to first AE by arm
SELECT treatment_arm,
       COUNT(*) AS n,
       SUM(ae_event) AS pts_with_ae,
       ROUND(AVG(days_to_first_ae)) AS avg_days_to_first_ae,
       MIN(days_to_first_ae) AS min_days,
       MAX(days_to_first_ae) AS max_days
FROM v_time_to_first_ae
GROUP BY treatment_arm;
/*
"Chemo"	205	133	69	7	247
"IO"	295	171	69	7	229
*/

-- ======================================================================
-- STEP-6: Severe AE (Grade 3+) Flag
-- Purpose: Regulatory submissions require Grade 3/4 AE analysis separately.
--          Maps severity text to a binary severe flag used in R safety model.
-- ======================================================================
DROP VIEW IF EXISTS v_severe_ae_flag;
CREATE VIEW v_severe_ae_flag AS
SELECT
    c.patient_id,
    c.treatment_arm,
    MAX(CASE WHEN ae.severity IN ('Severe', 'Life-threatening') THEN 1 ELSE 0 END) AS severe_ae_flag,
    COUNT(CASE WHEN ae.severity IN ('Severe', 'Life-threatening') THEN 1 END)      AS severe_ae_count
FROM first_line_analytic_cohort c
LEFT JOIN adverse_events ae
    ON  c.patient_id = ae.patient_id
    AND ae.ae_date  >= c.index_date
GROUP BY c.patient_id, c.treatment_arm;


SELECT treatment_arm,
       COUNT(*) AS total_pts,
       SUM(severe_ae_flag) AS pts_with_severe_ae,
       ROUND(SUM(severe_ae_flag) * 100.0 / COUNT(*), 1) AS severe_ae_rate_pct
FROM v_severe_ae_flag
GROUP BY treatment_arm;
/*
"Chemo"	205	49	23.9
"IO"	295	58	19.7
*/

/*
Docetaxel has a broader toxicity footprint. 65% of chemo patients experienced at least one treatment-emergent AE vs 58% for IO — 
and that gap persists at every severity level. The top chemo AEs (peripheral neuropathy, fatigue, neutropenia, alopecia, nausea) are exactly 
the classic docetaxel toxicity profile from the product label, which validates your dataset clinically.
The severe AE rate is 23.9% for chemo vs 19.7% for IO — a 4-percentage-point difference. In a regulatory benefit-risk assessment, 
this adds to the IO case alongside the survival benefit (avg OS 499 vs 337 days).
One notable finding: time to first AE is identical in both arms (avg 69 days, min 7). 
That tells us the AE timing is driven by disease course, not by drug class.
*/

-- ======================================================================
-- STEP-7: Cohort Export for R
-- Purpose: Export v_survival_export to CSV so R reads the SQL-built cohort
--          directly (instead of rebuilding from raw CSVs).
--          Run in psql terminal or pgAdmin Query Tool with superuser access.
-- ======================================================================

-- Preview what R will receive (first 3 rows)
SELECT * FROM v_survival_export LIMIT 3;
/*
"P0001"	"Chemo"	"PDL1_LOW"	"Male"	72	"IIIA"	0	236	1	224	1	2018
"P0002"	"IO"	"PDL1_UNKNOWN"	"Female"	59	"IVB"	1	30	1	30	1	2018
"P0003"	"IO"	"PDL1_LOW"	"Female"	63	"IIIB"	0	578	0	158	1	2017
*/

-- Column inventory for R script documentation
SELECT column_name, data_type
FROM information_schema.columns
WHERE table_name = 'first_line_analytic_cohort'
  AND table_schema = 'rwe_io_chemo_project'
ORDER BY ordinal_position;

-- ======================================================================
-- PHASE 2 SQL PREP COMPLETE
-- ======================================================================
-- Deliverables created:
--   VIEW  v_ae_safety_population   — treatment-emergent AE per patient
--   VIEW  v_ae_by_arm_severity     — AE incidence by arm + severity grade
--   VIEW  v_top_ae_terms           — most frequent AE terms per arm
--   VIEW  v_time_to_first_ae       — days to first AE per patient
--   VIEW  v_severe_ae_flag         — Grade 3+ AE binary flag per patient

-- Next step:
--   Open 02_survival_analysis.R in RStudio and run end-to-end.
--   Output: Table 1, KM curves, Cox PH model, AE incidence plots
-- ======================================================================
