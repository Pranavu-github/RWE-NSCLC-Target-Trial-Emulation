# Phase 1 — Cohort Construction
### `01_cohort_construction.sql` | PostgreSQL

![Phase](https://img.shields.io/badge/Phase-1%20of%203-blue)
![Tool](https://img.shields.io/badge/Tool-PostgreSQL-336791)
![Output](https://img.shields.io/badge/Output-N%3D500%20patients-brightgreen)

---

## 🎯 What Does This Phase Do?

Before you can analyse *outcomes*, you first need to define *who is being studied*. Phase 1 answers:

> *"Which patients qualify for this study, what treatment did they start on, what was their PD-L1 status, and how long did they survive?"*

This is called **cohort construction** — building the patient population from scratch using raw data tables, applying clinical inclusion/exclusion rules, and constructing survival endpoints. In a real pharmaceutical study, this step is governed by a pre-approved **Study Protocol** and is reviewed by regulators.

**Think of it like this:** You have a hospital database with 500 lung cancer patients. Not all of them are comparable. Some have early-stage disease. Some were enrolled for only a few weeks. Some got multiple lines of therapy before the drugs you're studying. Phase 1 filters and structures this data so every patient in the final cohort is a fair, apples-to-apples comparison.

---

## 📋 Step-by-Step Walkthrough

### STEP 1–2: Schema + Table Setup
**What it does:** Creates the PostgreSQL schema `rwe_io_chemo_project` and defines 7 tables with proper data types and foreign key relationships.

**Why it matters:** In real RWE studies, data arrives from multiple sources (insurance claims, EMR, pharmacy dispensing). Defining a schema with explicit relationships prevents data join errors downstream. Foreign keys ensure no treatment record exists without a matching patient — a basic data quality gate.

```
Tables created:
patients        → demographics (age, sex, enrollment dates)
diagnoses       → ICD codes, cancer type, stage
treatments      → drug name, start/end dates, route, intent
biomarkers      → PD-L1, EGFR, ALK test results
visits          → clinical encounter dates
death           → death date (outcome)
adverse_events  → AE term, severity, date
```

---

### STEP 3: Feasibility Funnel
**What it does:** Progressively filters the full database through a series of eligibility criteria, counting how many patients remain at each step.

**Why it matters:** In industry, before any study is approved, a **feasibility analysis** is run to check if enough patients exist in the data to power the study. You need to show regulators and internal teams that the database is "fit for purpose." This funnel is that evidence.

> **Jargon explained — "Immortal Time Bias":**
> Some early feasibility steps check for ≥30 days of follow-up after index date. This prevents including patients who died on day 1 of treatment — a patient who lived 0 days after treatment was never *at risk* of being observed as a survivor. Including them would bias the survival estimate downward artificially.

#### Feasibility Funnel Results

```
Step                              Patients    Note
─────────────────────────────────────────────────────────────────────
Base NSCLC (all patients)          500        Full database
Stage IV / Metastatic              309        61.8% had advanced disease
≥6 months enrollment               309        All retained (good coverage)
≥2 clinical visits                 309        All retained (data density OK)
IO treated (any line)              211        Pembrolizumab exposed
Chemo treated (any line)           193        Docetaxel exposed
Dual-exposed (both drugs)           95        Sequential therapy patients
AGO eligible (IO, active f/u)      199        Active follow-up confirmed
─────────────────────────────────────────────────────────────────────
```

> **Clinical read:** 309/500 (61.8%) had advanced-stage NSCLC — consistent with real-world NSCLC registries where ~60–65% of newly diagnosed patients present with Stage III–IV disease. The high retention through enrollment and visit checks reflects the clean synthetic data structure.

---

### STEP 4: Demographics at Index Date

**What it does:** Calculates age at treatment start and summarises baseline clinical characteristics (stage, metastatic status) using diagnoses recorded *before* the index date.

**Why "at index date" matters:** A patient's age on the day they started treatment — not at diagnosis — is what determines their baseline profile for this study. In real-world data, months or years may pass between diagnosis and first-line treatment. Using the wrong anchor date introduces systematic error.

#### Baseline Demographics

| Characteristic | IO (Pembrolizumab) | Chemo (Docetaxel) |
|---|---|---|
| Mean age | 68.1 years | 69.7 years |
| Age range | 58 – 80 | 57 – 80 |
| Female | 131 (44.4%) | 86 (41.9%) |
| Male | 164 (55.6%) | 119 (58.1%) |

> **Why are the groups similar?** The synthetic data was generated with mild confounding — a realistic simulation of real-world treatment selection where IO tends to go to slightly younger, better-PS patients. The similarity here is intentional to reflect a relatively balanced real-world cohort.

---

### STEP 5: Eligibility Filter (Age ≥18, Stage IIIA–IVB)

**What it does:** Creates the formal eligible patient pool — adults with confirmed advanced NSCLC (Stage IIIA, IIIB, IVA, or IVB).

**Why these specific stages?**
- **Stage IIIA/IIIB** (locally advanced, unresectable) — patients who are not surgical candidates and receive systemic therapy
- **Stage IVA/IVB** (metastatic) — cancer has spread to other organs; systemic therapy is the primary treatment
- Early stage (I/II) patients typically receive surgery or radiation, not the drugs being compared here

**Stage distribution in this cohort:**

| Stage | IO | Chemo | Clinical Meaning |
|---|---|---|---|
| IIIA | 41 | 20 | Locally advanced, borderline resectable |
| IIIB | 73 | 57 | Locally advanced, unresectable |
| IVA | 108 | 72 | Single distant metastasis |
| IVB | 73 | 56 | Multiple distant metastases |

---

### STEP 6: Line-of-Therapy (LOT) Algorithm

**What it does:** Uses `DENSE_RANK()` window function to rank each patient's treatments by start date. LOT=1 = first drug given, LOT=2 = second drug, and so on.

**Why this is critical in oncology RWE:**
Comparing a patient who received Pembrolizumab as their *first-ever* treatment vs one who had it as their *third* (after two failed chemotherapy lines) would be deeply unfair — the latter patient's disease is inherently harder to treat. Restricting to **LOT=1 only** ensures both groups had the studied drug as their first systemic treatment, making the comparison valid.

```sql
-- The DENSE_RANK window function — the workhorse of LOT algorithms
DENSE_RANK() OVER (
    PARTITION BY patient_id    -- rank separately for each patient
    ORDER BY start_date        -- rank by treatment start date
) AS line_of_therapy
```

> **Industry note:** Real-world LOT algorithms are far more complex — they handle concomitant drugs, regimen restarts, maintenance therapy, and washout periods. This implementation demonstrates the core logic used in published RWE studies.

---

### STEP 7: Biomarker Stratification

**What it does:** Captures the most recent pre-index biomarker test for each patient, then classifies PD-L1 into clinically meaningful categories.

#### Why Pre-Index Only?
A biomarker test taken *after* treatment started is influenced by the treatment itself (tumour responds, PD-L1 expression changes). For baseline stratification, only tests taken **before or on** the index date are used. This is a common error in naive analyses that this step explicitly prevents.

#### Biomarker Distribution

| Biomarker | Result | Count | Clinical Relevance |
|---|---|---|---|
| PD-L1 | ≥50% (HIGH) | 153 | Strongest IO indication |
| PD-L1 | 1–49% (LOW) | 168 | Moderate IO indication |
| PD-L1 | <1% (NEG) | 80 | Weak IO indication |
| PD-L1 | Unknown | 99 | Common real-world gap |
| EGFR | Wild-type | 428 | No targeted therapy indicated |
| EGFR | Mutated | 72 | EGFR TKI may be preferred |
| ALK | Negative | 482 | No targeted therapy indicated |
| ALK | Positive | 18 | ALK inhibitor (e.g. crizotinib) preferred |

> **Why keep PDL1_UNKNOWN?** In real-world claims data, 20–30% of patients have no PD-L1 test result on record. Dropping them would introduce selection bias (tested patients differ from untested ones). Keeping UNKNOWN as a separate category preserves the full cohort and allows sensitivity analysis by biomarker availability.

#### PD-L1 Category Mapping

```
Raw value_text   →   Category        →   Clinical Implication
─────────────────────────────────────────────────────────────
'>=50%'          →   PDL1_HIGH       →   Pembrolizumab monotherapy approved (FDA)
'1-49%'          →   PDL1_LOW        →   IO+chemo combination preferred
'<1%'            →   PDL1_NEG        →   Chemotherapy often primary choice
'unknown'        →   PDL1_UNKNOWN    →   Biomarker gap — retained, not dropped
```

---

### STEP 8: First-Line Analytic Cohort (Anchor Table)

**This is the most important step.** Everything in Phase 2 and Phase 3 is built on this table.

**What it builds — one row per patient containing:**

| Column | What It Is | Why It's Needed |
|---|---|---|
| `patient_id` | Unique patient identifier | Join key |
| `treatment_arm` | IO or Chemo | Grouping variable for all analyses |
| `index_date` | First treatment start date | Time-zero for survival |
| `tx_end_date` | Treatment stop date | Used for PFS and per-protocol analysis |
| `age_at_index` | Age when treatment started | Confounder |
| `sex` | Patient sex | Confounder |
| `stage` | IIIA/IIIB/IVA/IVB | Confounder + subgroup |
| `pdl1_group` | PD-L1 category | Key biomarker + confounder |
| `os_days` | Days from index to death/censoring | **Primary survival endpoint** |
| `os_event` | 1=died, 0=censored | **Event indicator** |
| `pfs_days` | Days to discontinuation or death | Secondary endpoint |
| `pfs_event` | 1=event, 0=censored | PFS event indicator |

#### Survival Endpoint Logic Explained

```
os_days  =  death_date − index_date          (if patient died)
          OR  enrollment_end − index_date     (if lost to follow-up)
          OR  CURRENT_DATE − index_date       (if still enrolled)

os_event =  1  (patient has a death record)
            0  (no death record = censored)
```

> **What is censoring?** In survival analysis, some patients don't die during the study — they're still alive at the last data cut, or we lose track of them. These patients are **censored** — we know they survived *at least* until their last contact date, but we don't know what happened after. Kaplan-Meier handles censored patients correctly by removing them from the risk set at their last known date.

#### Final Cohort Counts

```
Treatment Arm    N      Deaths    Death Rate    Avg OS (days)
─────────────────────────────────────────────────────────────
IO (Pembrolizumab)   295     187       63.4%         499
Chemo (Docetaxel)    205     182       88.8%         337
─────────────────────────────────────────────────────────────
Total                500     369       73.8%
```

> **Clinical interpretation:** Even in this raw, unadjusted count, IO patients had substantially lower death rate (63.4% vs 88.8%) and longer average follow-up (499 vs 337 days). This unadjusted signal is consistent with the Phase 2 and Phase 3 HR of ~0.47–0.51 seen across all analyses.

---

### STEP 9: 10-Point Validation Checklist

**What it does:** Runs 10 quality checks to verify the cohort table is correct before handing it to Phase 2.

| Check | Query | Expected Result | Actual |
|---|---|---|---|
| 9.1 Total patients | `COUNT(*)` | ~500 | 500 ✅ |
| 9.2 No duplicate IDs | `HAVING COUNT(*) > 1` | 0 rows | 0 ✅ |
| 9.3 No negative os_days | `WHERE os_days < 0` | 0 rows | 0 ✅ |
| 9.4 PD-L1 coverage | Distribution by group | All groups present | ✅ |
| 9.5 Event rate by arm | Deaths / N per arm | Clinically plausible | ✅ |
| 9.6 Age distribution | Mean, min, max by arm | 57–80 years | ✅ |
| 9.7 Sex distribution | Count by arm × sex | Balanced | ✅ |
| 9.8 Stage distribution | Count by arm × stage | IIIA–IVB present | ✅ |
| 9.9 Baseline biomarkers table | `COUNT(*)` | ~1500 records | ✅ |
| 9.10 Eligible patients table | `COUNT(*)` | 500 | ✅ |

> **Industry note:** In a real regulatory submission (e.g., FDA Real-World Data study), this validation block is equivalent to a **Data Quality Report (DQR)** — a mandatory document that proves the analytic dataset meets pre-specified quality standards before outcomes are unblinded.

---

### STEP 10: Export View for Phase 2

**What it does:** Creates `v_survival_export` — a clean, ready-to-use view that Phase 2 R reads directly.

**Why a VIEW instead of a TABLE?** A view is a saved query — it always reflects the current state of the underlying tables. If a data correction is made to `first_line_analytic_cohort`, the view automatically reflects it. Tables would need to be manually regenerated.

```sql
-- Final export view — this is what Phase 2 R reads
SELECT patient_id, treatment_arm, pdl1_group, sex,
       age_at_index, stage, os_days, os_event, pfs_days, pfs_event
FROM first_line_analytic_cohort
WHERE os_days >= 0
  AND treatment_arm IN ('IO', 'Chemo');
```

---

## 📦 Deliverables from Phase 1

| Object | Type | Purpose |
|---|---|---|
| `first_line_analytic_cohort` | Table | Primary cohort — anchor for all analysis |
| `baseline_biomarkers` | Table | Pre-index biomarker values (PD-L1, EGFR, ALK) |
| `eligible_nsclc_patients` | Table | Eligibility-confirmed patient list (N=500) |
| `v_survival_export` | View | Clean handoff to Phase 2 R script |

---

## 🧠 Key SQL Concepts Demonstrated

| Concept | Where Used | Why Important |
|---|---|---|
| `DENSE_RANK()` window function | STEP 6, 8.1 | Line-of-therapy algorithm |
| `DISTINCT ON (patient_id)` | STEP 8.2, 8.3 | One row per patient deduplication |
| `COALESCE()` for censoring | STEP 8.4 | Handles missing death dates gracefully |
| `LEAST()` for PFS | STEP 8.5 | Takes minimum of multiple possible end dates |
| CTEs (`WITH` clause) | STEP 6 | Clean, readable multi-step logic |
| `LEFT JOIN` | STEP 8.6 | Retains patients even without death/PD-L1 records |
| `UNION ALL` | STEP 3G | Stacking funnel counts into one query |
| Foreign keys | STEP 2 | Referential integrity across 7 tables |

---

## ➡️ Next Step

**Phase 2** takes the `first_line_analytic_cohort` and runs:
- Table 1 (baseline characteristics)
- Kaplan-Meier survival curves
- Log-rank test
- Unadjusted and adjusted Cox PH models
- Adverse event analysis

📂 [Go to Phase 2 →](../phase2_survival/README.md)

---

*Synthetic data. All results are for portfolio/educational purposes only.*
