# 🧬 Real-World Effectiveness of Pembrolizumab vs Docetaxel in Advanced NSCLC
### A Target Trial Emulation | End-to-End RWE Portfolio Project

![Language](https://img.shields.io/badge/Languages-SQL%20%7C%20Python%20%7C%20R-blue)
![Domain](https://img.shields.io/badge/Domain-Oncology%20RWE-darkgreen)
![Method](https://img.shields.io/badge/Method-Target%20Trial%20Emulation-purple)
![Status](https://img.shields.io/badge/Status-Complete-brightgreen)

---

## 🎯 What Is This Project About?

**The clinical question:**
> *Does first-line Pembrolizumab (an immunotherapy drug) improve survival compared to Docetaxel (chemotherapy) in patients with advanced lung cancer — and does it work better in patients with higher PD-L1 biomarker expression?*

**Why does this matter?**
Pembrolizumab (brand name Keytruda) is one of the most important cancer drugs developed in the last decade. It works by "releasing the brakes" on the immune system so it can attack cancer cells. But clinical trials enroll highly selected patients. This project asks: **does it work as well in the real world — in actual patients with real complexity?**

This is the core purpose of **Real-World Evidence (RWE)**: using data from hospitals, insurance claims, and electronic records to study how drugs perform *outside* of controlled trials.

---

## 🗂️ Project at a Glance

| Item | Detail |
|---|---|
| **Study type** | Retrospective cohort — Target Trial Emulation (TTE) |
| **Disease** | Advanced NSCLC (Non-Small Cell Lung Cancer, Stage IIIA–IVB) |
| **Treatment compared** | Pembrolizumab (IO/Immunotherapy) vs Docetaxel (Chemotherapy) |
| **Primary outcome** | Real-world Overall Survival (rwOS) — time from treatment start to death |
| **Patients** | N = 498 (IO = 295 · Chemo = 203) |
| **Study period** | 2017 – 2024 |
| **Tools used** | PostgreSQL · Python (scikit-learn, XGBoost) · R (survival, survey, tmle) |
| **Regulatory alignment** | FDA RWE Framework · EMA RWE Guidance · ICH E9(R1) Estimands |

---

## 🔬 What Is a Target Trial Emulation?

> **Simple explanation:** A randomised controlled trial (RCT) is the gold standard — patients are randomly assigned to drug A or drug B. But in real life, doctors choose treatments based on patient characteristics. Sicker patients might get one drug, healthier patients another. This makes comparison unfair.
>
> **Target Trial Emulation (TTE)** solves this by explicitly defining all the rules of a *hypothetical* RCT — eligibility criteria, treatment start date, outcome definition — and then applying those rules to real-world data. It was developed by Harvard epidemiologist Miguel Hernán and is now endorsed by the FDA.

In this project, the "target trial" is:
- **Eligible patients:** Adults with advanced NSCLC who started first-line treatment
- **Randomisation emulated by:** Propensity Score (IPTW) — statistically balancing the groups
- **Primary outcome:** Death from any cause (overall survival)
- **Intention-to-treat:** Patients analysed in the arm they started, regardless of switches

---

## 🗺️ Project Workflow

```
┌─────────────────────────────────────────────────────────────────────┐
│                        DATA SOURCES (7 CSVs)                        │
│  patients · diagnoses · treatments · biomarkers · visits · death    │
│  adverse_events                                                      │
└────────────────────────────┬────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────┐
│  PHASE 1 — Cohort Construction (SQL)                                │
│  01_cohort_construction.sql                                         │
│  • Eligibility filter (NSCLC Stage IIIA–IVB)                       │
│  • Line-of-therapy algorithm (LOT=1 only)                           │
│  • PD-L1 classification (HIGH / LOW / NEG / UNKNOWN)               │
│  • Survival endpoint construction (os_days, os_event)              │
│  → Output: N = 500 patients (IO=295 · Chemo=205)                   │
└────────────────────────────┬────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────┐
│  PHASE 2 — Descriptive & Prognostic Analysis (R)                   │
│  02_survival_prep.sql  +  02_survival_analysis.R                   │
│  • Table 1 (baseline characteristics)                               │
│  • Kaplan-Meier survival curves                                     │
│  • Unadjusted + Adjusted Cox Proportional Hazards models           │
│  • Adverse event analysis                                           │
│  → Output: HR = 0.476 (unadj) · HR = 0.479 (adj)                  │
└────────────────────────────┬────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────┐
│  PHASE 3a — Propensity Score Modeling (Python)                     │
│  Phase_3a_Propensity_Modeling.ipynb                                 │
│  • Logistic Regression PS (AUC = 0.771)                            │
│  • XGBoost PS (AUC = 0.880)                                        │
│  • Stabilized IPTW weights (mean=0.97, max=2.75 — stable)         │
│  • Covariate balance: Love Plot + SMD table                        │
│  → Output: Phase_3b_weighted_survival_dataset.csv                  │
└────────────────────────────┬────────────────────────────────────────┘
                             │
                             ▼
┌─────────────────────────────────────────────────────────────────────┐
│  PHASE 3b — Causal Inference + Sensitivity Analyses (R)            │
│  03b_weighted_survival_tmle.R                                       │
│  • IPTW-weighted Cox model (primary causal estimate)               │
│  • TMLE — doubly robust causal estimator                           │
│  • 3 sensitivity analyses (E-value · Per-Protocol · XGBoost IPTW) │
│  → Output: HR = 0.506 · TMLE RD = +25.2%                          │
└─────────────────────────────────────────────────────────────────────┘
```

---

## 📊 Key Results

### Primary Finding
> **Pembrolizumab was associated with approximately 49% lower hazard of death compared to Docetaxel, after rigorous causal adjustment for measured confounders.**

| Analysis | Method | Estimate | Value | What It Means |
|---|---|---|---|---|
| Phase 2: Unadjusted | Cox PH | HR | **0.476** | 52% lower hazard, IO better — raw comparison |
| Phase 2: Adjusted (age+sex+PD-L1) | Cox PH | HR | **0.479** | Adjustment barely changed it → confounders are mild |
| Phase 3: IPTW Cox *(primary causal)* | Weighted Cox | HR | **0.506** | 49% lower hazard — causal estimate after balancing |
| Phase 3: TMLE | Doubly robust | RD | **+0.252** | IO improved 12-month survival by **+25.2 percentage points** |
| SA2: Per-Protocol (≥90 days on tx) | Weighted Cox | HR | **0.506** | Same as primary — result unchanged |
| SA3: XGBoost IPTW | Weighted Cox | HR | **0.495** | Near-identical — PS model choice doesn't change conclusion |

> **HR = Hazard Ratio.** Think of it as "rate of dying" ratio. HR = 0.5 means the IO group is dying at half the rate of the Chemo group at any given moment.
>
> **RD = Risk Difference.** TMLE says: if we gave IO to everyone, 12-month survival would be 25.2 percentage points higher than if we gave Chemo to everyone.

---

### 🔵 Why Are All 6 Estimates So Consistent?

This is the most important result of the project. The fact that:
- Unadjusted (0.476) ≈ Adjusted (0.479) ≈ IPTW (0.506) ≈ XGBoost IPTW (0.495)

...tells us that the **confounding in this dataset is mild** — the groups were not dramatically different at baseline to begin with. This actually increases confidence in the result: the IO benefit is not an artifact of patient selection.

---

### 🧫 Adverse Events (Safety Signal)

| Event Type | Docetaxel (Chemo) | Pembrolizumab (IO) | Difference |
|---|---|---|---|
| Any AE | 64.9% | 58.0% | Chemo has more |
| Severe AE (Grade 3+) | 23.9% | 19.7% | Chemo has more severe events |

> **Clinical read:** Chemotherapy caused more adverse events overall, which is consistent with real-world clinical experience. Pembrolizumab has a different toxicity profile (immune-related AEs) but lower overall burden in this cohort.

---

## 🧩 Key Methods Explained Simply

### 🔹 Why Propensity Score (IPTW)?
In a clinical trial, you flip a coin to decide who gets which drug — so both groups start balanced. In real life, doctors *choose* who gets what. Sicker patients, or those with high PD-L1, are more likely to get Pembrolizumab. This makes the IO group look artificially better.

**IPTW (Inverse Probability of Treatment Weighting)** fixes this by calculating: *"How likely was this patient to get their actual treatment, given their profile?"* Then it up-weights patients who were unlikely to get what they got (to represent underrepresented groups) — creating a **pseudo-population** where both groups look similar. Like rebalancing a biased scale.

### 🔹 Why TMLE?
IPTW depends on the propensity model being correct. Outcome regression (regular Cox) depends on the survival model being correct. **TMLE combines both** — it only fails if *both* models are wrong simultaneously. This "two chances to be right" property is called **doubly robust** and is what makes TMLE the gold standard for causal inference in regulatory submissions.

### 🔹 Why Sensitivity Analyses?
Every study has assumptions. Sensitivity analyses test whether the conclusion holds when you relax or stress-test those assumptions:
- **E-value:** How strong would a hidden, unmeasured variable need to be to explain away the entire result? (If the E-value is high, the result is robust.)
- **Per-protocol:** Does the result hold if we only look at patients who stayed on treatment long enough?
- **Alternate PS model:** Does the result change if we use XGBoost instead of logistic regression to compute the propensity score?
All 3 sensitivity analyses pointed to the same conclusion. That is strong evidence.

### 🔹 What Is PD-L1?
PD-L1 is a protein on cancer cells that acts like a "don't eat me" signal to immune cells. Pembrolizumab blocks this signal (it's an anti-PD-1/PD-L1 drug). Logically, patients with more PD-L1 expression (*PDL1_HIGH*) should benefit more from Pembrolizumab. This project tested that using an **interaction analysis** — though in this cohort, the interaction was not statistically significant, suggesting the survival benefit was broadly consistent across PD-L1 groups (or the cohort was too small to detect subgroup differences).

---

## 📁 Repository Structure

```
GITHUB_REFINED_CLAUDE/
│
├── SUMMARY.md                              ← You are here (project overview)
├── README.md                               ← Original project README
├── table1_baseline.csv                     ← Auto-generated Table 1 output
│
├── Datasets/                               ← Synthetic patient-level data (N=500)
│   ├── patients.csv                        │  Fields: patient_id, sex, birth_year
│   ├── diagnoses.csv                       │  Fields: icd_code, stage, cancer_type
│   ├── treatments.csv                      │  Fields: drug_name, start_date, end_date
│   ├── biomarkers.csv                      │  Fields: biomarker, value_text (PD-L1)
│   ├── visits.csv                          │  Fields: visit_date, visit_type
│   ├── death.csv                           │  Fields: death_date
│   └── adverse_events.csv                  │  Fields: ae_term, severity, ae_date
│
├── phase1_cohort/
│   ├── README.md                           ← Phase 1 documentation
│   └── 01_cohort_construction.sql          ← SQL: eligibility, LOT, endpoints
│
├── phase2_survival/
│   ├── README.md                           ← Phase 2 documentation
│   ├── 02_survival_prep.sql                ← SQL: AE views, arm summaries
│   └── 02_survival_analysis.R             ← R: Table1, KM, Cox, AE analysis
│
└── phase3_causal/
    ├── README.md                           ← Phase 3 documentation
    ├── Phase_3a_Propensity_Modeling.ipynb  ← Python: PS modeling, IPTW, Love Plot
    ├── Phase_3b_weighted_survival_dataset.csv  ← Handoff file: Python → R
    ├── 03b_weighted_survival_tmle.R        ← R: Weighted Cox, TMLE, sensitivity
    └── love_plot_smd.png                   ← Covariate balance visual
```

---

## 🏥 Clinical Context — Why This Study Design?

### The Problem with Simple Comparisons
If you naively compare Pembrolizumab and Docetaxel patients in real-world data, Pembrolizumab will look better — not because it IS better, but because **doctors gave it to patients who were healthier, had better biomarker profiles, and were more likely to survive anyway.** This is called **confounding by indication** — the indication (who gets which drug) confounds the outcome.

### The Immortal Time Problem (avoided here)
Some studies accidentally count time *before* treatment starts as "treatment time" — this inflates the survival of the treated group artificially. This is called **immortal time bias**. This project avoids it by setting the **index date = first treatment start date** for every patient. Time starts counting only when the drug is first given.

### Why Stage IIIA–IVB?
Pembrolizumab is primarily indicated for advanced (late-stage) NSCLC. Earlier stage patients often have surgery as primary treatment and would not be comparable. Restricting to Stage IIIA–IVB ensures a clinically homogeneous population where the treatment comparison is valid.

---

## 🔬 Biomarker Spotlight: PD-L1

```
PD-L1 Expression     Category         Pembrolizumab relevance
─────────────────────────────────────────────────────────────
≥ 50% expression  →  PDL1_HIGH    →   Strongest indication (monotherapy approved)
1–49% expression  →  PDL1_LOW     →   Moderate indication (combination preferred)
< 1% expression   →  PDL1_NEG     →   Weak indication (chemo often preferred)
Untested/unknown  →  PDL1_UNKNOWN →   Real-world gap (common in claims data)
```

> In this cohort, no statistically significant interaction between treatment and PD-L1 group was detected. This is consistent with real-world literature showing that PD-L1 is *prognostic* (predicts outcomes generally) but may not be perfectly *predictive* (specifically predicts IO response) in unselected real-world populations.

---

## ⚙️ How to Reproduce

### Requirements

```bash
# Python
pip install pandas numpy scikit-learn xgboost matplotlib

# R
install.packages(c("survival", "survminer", "survey",
                   "tableone", "dplyr", "tidyr", "tmle"))
```

### Execution Order

```
Step 1 → phase1_cohort/01_cohort_construction.sql     (PostgreSQL)
Step 2 → phase2_survival/02_survival_prep.sql          (PostgreSQL)
Step 3 → phase2_survival/02_survival_analysis.R        (R)
Step 4 → phase3_causal/Phase_3a_Propensity_Modeling.ipynb  (Jupyter)
Step 5 → phase3_causal/03b_weighted_survival_tmle.R    (R)
```

> **Note:** Steps 1–2 use PostgreSQL. If running without a database, Phase 2 R and Phase 3 Python both rebuild the cohort directly from `Datasets/` CSVs — so Steps 1–2 can be skipped for analytical reproduction.

---

## 📐 Regulatory Alignment

| Standard | What It Requires | How This Project Addresses It |
|---|---|---|
| **FDA RWE Framework (2018)** | Pre-specified study design, fit-for-purpose data | Protocol defined before analysis; synthetic data mirrors claims structure |
| **EMA RWE Guidance** | Bias assessment, sensitivity analyses | 3 sensitivity analyses; immortal time and selection bias explicitly addressed |
| **ICH E9(R1) Estimands** | Define *what* is being estimated | ATE (Average Treatment Effect) with ITT and per-protocol estimands |
| **STROBE Checklist** | Cohort study reporting standard | Cohort flow, eligibility, follow-up documented in SQL and R |

---

## 👤 Author

**Pranav G** — RWE / Precision Medicine Data Scientist

Skills demonstrated: PostgreSQL · Python · R · Causal Inference · Oncology RWE · Biostatistics

📂 Phase READMEs: [Phase 1](phase1_cohort/README.md) · [Phase 2](phase2_survival/README.md) · [Phase 3](phase3_causal/README.md)

---

*Synthetic data. Results are for portfolio demonstration only and do not represent real patient outcomes.*
