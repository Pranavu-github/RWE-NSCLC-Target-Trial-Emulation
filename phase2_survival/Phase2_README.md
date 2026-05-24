# Phase 2 — Descriptive & Prognostic Survival Analysis
### `02_survival_prep.sql` + `02_survival_analysis.R` | PostgreSQL + R

![Phase](https://img.shields.io/badge/Phase-2%20of%203-blue)
![Tools](https://img.shields.io/badge/Tools-PostgreSQL%20%7C%20R-informational)
![Patients](https://img.shields.io/badge/Cohort-N%3D498-brightgreen)
![Outcome](https://img.shields.io/badge/Primary%20Outcome-Overall%20Survival-orange)

---

## 🎯 What Does This Phase Do?

Phase 1 built the cohort. Phase 2 answers the first clinical question:

> *"Is there a survival difference between Pembrolizumab and Docetaxel — and how large is it before any causal adjustment?"*

This is the **descriptive and prognostic** phase. It characterises the cohort, estimates survival, and tests statistical significance — but does **not** make causal claims. The unadjusted results here set the baseline that Phase 3 then adjusts for confounding.

**Two files work together:**
- `02_survival_prep.sql` — builds 5 safety (AE) views in PostgreSQL, validates Phase 1 outputs
- `02_survival_analysis.R` — performs the full statistical analysis in R

---

## 📄 File 1: `02_survival_prep.sql`

### What it does
Validates that Phase 1 tables exist and are correct, then creates 5 analytical views for the adverse event (AE / safety) analysis.

### Validation Gate (Step 1)
Before doing any work, the script confirms all 4 Phase 1 deliverables are present and populated:

```
Object                       Rows
─────────────────────────────────────
first_line_analytic_cohort   500  ✅
v_survival_export (view)     500  ✅
baseline_biomarkers         1500  ✅
eligible_nsclc_patients      500  ✅
```

> **Why a validation gate?** In regulated pharma environments, analysis cannot begin until the input dataset is locked and verified. This step mimics that checkpoint — it would fail loudly if Phase 1 hadn't run correctly.

---

### The 5 AE Views

#### Why treatment-emergent AEs only?
A patient with lung cancer may have fatigue *before* starting treatment — that is not caused by the drug. Only adverse events that occur **on or after the index date** (first treatment start) are treatment-emergent. All 5 views enforce this filter: `ae.ae_date >= c.index_date`.

---

**View 1: `v_ae_safety_population`**
One row per patient. Counts all treatment-emergent AEs, flags whether any occurred.

| Result | IO | Chemo |
|---|---|---|
| Any AE incidence | **58.0%** | **64.9%** |

> Chemo patients had a 6.9 percentage point higher rate of any treatment-emergent adverse event.

---

**View 2: `v_ae_by_arm_severity`**
AE incidence broken down by severity grade — the regulatory standard for safety reporting.

| Arm | Mild | Moderate | Severe (Grade 3+) |
|---|---|---|---|
| IO (Pembrolizumab) | 37.3% | 33.9% | **19.7%** |
| Chemo (Docetaxel) | 41.0% | 35.6% | **23.9%** |

> **Clinical read:** Chemo had a higher burden at every severity level. The 4.2 percentage point gap in severe AEs (Grade 3+) is clinically meaningful — severe AEs drive hospitalisation, treatment discontinuation, and reduced quality of life.

---

**View 3: `v_top_ae_terms`**
Ranks the most frequently reported AE terms per arm.

| Rank | Chemo — Top AE Terms | Clinical Note |
|---|---|---|
| 1 | Peripheral Neuropathy | Classic docetaxel toxicity (nerve damage) |
| 2 | Fatigue | Common to both arms |
| 3 | Neutropenia | Bone marrow suppression from cytotoxic chemo |
| 4 | Alopecia | Hair loss — chemo hallmark |
| 5 | Nausea | GI toxicity of taxane chemotherapy |

> **Why this matters:** The top chemo AEs map exactly to the **docetaxel prescribing label toxicity profile** — peripheral neuropathy, neutropenia, alopecia, nausea. This validates the synthetic dataset as clinically realistic. A recruiter reviewing this would recognise these as authentic drug-class-specific signals.

---

**View 4: `v_time_to_first_ae`**
Calculates days from index date to the **first** treatment-emergent AE per patient. Used in R for the time-to-AE Kaplan-Meier curve.

| Arm | Patients with AE | Avg Days to First AE | Range |
|---|---|---|---|
| IO | 171 | 69 days | 7 – 229 |
| Chemo | 133 | 69 days | 7 – 247 |

> **Interesting finding:** Average time to first AE is identical across arms (69 days). This suggests AE timing is driven by the **disease course** (when symptoms appear), not by the drug class. The difference is in *how many* patients get AEs and *how severe* they are — not *when* they first appear.

---

**View 5: `v_severe_ae_flag`**
Binary flag per patient: did they experience any Grade 3+ (Severe or Life-threatening) AE? Used as a safety endpoint in regression models.

```
Arm      Total    Grade 3+ AE    Rate
────────────────────────────────────────
IO         295         58        19.7%
Chemo      205         49        23.9%
```

---

## 📊 File 2: `02_survival_analysis.R`

### STEP 2.1 — Load Data
Reads all 7 raw CSVs directly from `Datasets/`. Date columns are converted upfront using `mutate(across(..., as.Date))` — a clean pattern that avoids repeated `as.Date()` calls throughout the script.

> **Why rebuild the cohort in R when SQL already did it?**
> The R script rebuilds the analytic cohort independently from raw CSVs — this is a **cross-validation check**. If R produces the same N=498 as SQL, it confirms both pipelines are logically consistent. If they differ, there's a bug somewhere. In real pharma work, this is called **dual programming** — a regulatory requirement for pivotal analyses.

---

### STEP 2.2 — Build Analytic Cohort (R-side)

The R cohort construction mirrors Phase 1 SQL exactly:
- LOT=1 via `arrange(start_date) %>% slice(1)`
- Stage filter: `IIIA, IIIB, IVA, IVB`
- PD-L1: most recent pre-index test → `PDL1_HIGH/LOW/NEG/UNKNOWN`
- OS endpoint: death date or censoring at enrollment end / study end (2023-12-31)
- Filter: `os_days > 0`

**Output:** N = 498 patients | IO = 295 | Chemo = 203 | Events = 367 (73.7%)

> Two Chemo patients from the SQL cohort (N=500) were removed here because their os_days = 0 (index date = same day as censoring) — a legitimate data quality filter.

---

### STEP 2.3 — Table 1: Baseline Characteristics

**What is Table 1?**
Every clinical paper and regulatory submission begins with a table comparing the two treatment arms at baseline. It answers: *"Were these groups comparable before treatment started?"* If they're very different, those differences are confounders that must be addressed.

#### Key Findings from Table 1

```
Variable              Chemo (N=203)    IO (N=295)     Imbalance?
─────────────────────────────────────────────────────────────────────
Mean age              69.7 years       68.1 years     Mild (p=0.012)
Sex (Male)            58.6%            55.6%          None
PDL1_HIGH             16%              69%            MAJOR ⚠️
PDL1_NEG              29%               7%            MAJOR ⚠️
PDL1_UNKNOWN          30%              13%            Moderate
Death rate            88.7%            63.4%          Expected
─────────────────────────────────────────────────────────────────────
```

#### 🔴 The Most Important Finding: PD-L1 Channeling Bias

The PD-L1 distribution shows a dramatic imbalance (p < 0.001):
- **69%** of IO patients had PDL1_HIGH vs only **16%** in the Chemo arm
- **29%** of Chemo patients had PDL1_NEG vs only **7%** in the IO arm

> **What is channeling bias?**
> Doctors "channel" treatments toward patients most likely to benefit from them. Pembrolizumab was approved by the FDA specifically for patients with PD-L1 ≥50% (KEYNOTE-024 trial), so clinicians naturally prescribed it more often to high PD-L1 patients. This means the IO group starts with a biological advantage — they had the biomarker that predicts IO response.
>
> If we naively compare survival between IO and Chemo arms, part of the IO benefit is due to this biomarker selection, not the drug itself. **This is exactly why Phase 3 (IPTW/TMLE) is needed** — to strip out this selection bias and isolate the true drug effect.

---

### STEP 2.4 — Kaplan-Meier Survival Curves

**What is a Kaplan-Meier curve?**
A KM curve shows the **probability of surviving past each time point**. It makes no assumptions about the shape of survival — it is purely data-driven, calculated directly from observed events.

- Each **step downward** = a death event occurred
- **Tick marks** on the line = censored patients (alive at last contact, removed from risk set)
- **Median OS** = the time point where the curve crosses 50% survival probability

#### Overall KM Results

```
Arm                  Median OS        Months
─────────────────────────────────────────────
IO (Pembrolizumab)   529 days    →   17.4 months
Chemo (Docetaxel)    257 days    →    8.5 months
─────────────────────────────────────────────
Difference           272 days    →    ~9 months
```

> **Clinical interpretation:** Pembrolizumab patients survived a median of ~9 months longer than Docetaxel patients in this unadjusted analysis. This is a clinically large difference — in oncology, a 3–4 month OS benefit is typically considered clinically meaningful. A 9-month difference is substantial.
>
> **Important caveat:** This is unadjusted. The PD-L1 channeling bias documented in Table 1 means some of this 9-month difference reflects patient selection, not purely the drug effect. Phase 3 IPTW corrects for this — and the HR remains at 0.506 even after adjustment, confirming most of the benefit is real.

#### PD-L1 Subgroup KM
A second KM plot facets by PD-L1 category, showing survival curves for IO vs Chemo within each PD-L1 group. Expected pattern: IO advantage should be most pronounced in the PDL1_HIGH panel.

---

### STEP 2.5 — Log-Rank Test

**What it tests:** Are the two survival curves statistically significantly different?
- H₀ (null hypothesis): No difference in survival between IO and Chemo at any time point
- H₁ (alternative): At least one time point where survival differs

```
Result
─────────────────────────────────────────────────
Observed deaths — Chemo   : 180  (expected: 119)
Observed deaths — IO      : 187  (expected: 248)
Chi-squared               : 47.1
p-value                   : 7 × 10⁻¹²
─────────────────────────────────────────────────
```

> **Interpretation:** The Chemo arm had 180 deaths where only 119 were expected under equal survival. The IO arm had 187 deaths where 248 were expected — meaning IO patients died *far fewer times* than chance would predict if the drugs were equal. p = 7 × 10⁻¹² is extremely significant (essentially zero).
>
> **Limitation of log-rank:** It assumes the hazard ratio is constant over time. If IO shows a "delayed tail effect" (curves separate late), the log-rank test underestimates the true benefit. This is a known characteristic of immunotherapy — the Restricted Mean Survival Time (RMST) is often preferred in IO trials. The log-rank result here is used as an initial confirmatory test only.

---

### STEP 2.6 — Cox Proportional Hazards Model

**What is a Cox PH model?**
While the log-rank test answers *"are the curves different?"*, the Cox model answers *"by how much?"* — expressed as a **Hazard Ratio (HR)**.

> **HR in plain English:** If HR = 0.5, the IO group is dying at 50% the rate of the Chemo group at any given moment in time. An HR of 1.0 means no difference. HR < 1 favours IO.

Two models were fitted:

#### Model A: Unadjusted Cox (treatment arm only)

```
HR (IO vs Chemo): 0.476  [95% CI: 0.399 – 0.604]   p = 1.74×10⁻¹¹
C-index: 0.582
```

#### Model B: Adjusted Cox (+ age, sex, PD-L1)

```
Variable                  HR       95% CI              p-value
──────────────────────────────────────────────────────────────
IO vs Chemo (primary)    0.501   (0.398 – 0.631)      <0.001  ✅
Age at index             0.988   (0.972 – 1.003)       0.125
Sex (Male)               1.072   (0.871 – 1.319)       0.513
PDL1_LOW                 1.078   (0.789 – 1.473)       0.636
PDL1_HIGH                0.943   (0.670 – 1.327)       0.737
PDL1_UNKNOWN             1.148   (0.826 – 1.597)       0.411
──────────────────────────────────────────────────────────────
C-index: 0.599
```

#### Key Insight: Minimal Attenuation After Adjustment

The unadjusted HR (0.476) barely changed after adding age, sex, and PD-L1 to the model (adjusted HR = 0.501). This tells us:

1. Age, sex, and PD-L1 are **not strong independent confounders** in this dataset
2. The IO survival benefit is largely not explained by baseline differences
3. PD-L1 itself is not a statistically significant covariate in the Cox model — despite being highly imbalanced at baseline

> This is clinically interesting: PD-L1 is imbalanced between arms (Table 1) but not independently prognostic in the Cox model. This could reflect that in real-world populations, PD-L1's prognostic role is complex and context-dependent. **This is why the full causal treatment in Phase 3 (IPTW treating all confounders simultaneously) is important** — regression adjustment one variable at a time may miss interaction effects.

---

### STEP 2.7 — Proportional Hazards Assumption Check

**Why does this matter?**
The Cox model assumes the HR is **constant over time** — the IO group always dies at X% of the Chemo rate, not changing as time passes. If this is violated, the single HR number is a misleading average.

**How it's tested:** Schoenfeld residuals — the residuals from the Cox model plotted against time. If the PH assumption holds, residuals should be randomly scattered around zero with no trend.

```r
ph_test <- cox.zph(cox_adj)
p_ph    <- ggcoxzph(ph_test)  # visual Schoenfeld plot
```

> **What to do if violated:** Fit a time-varying coefficient model, use Restricted Mean Survival Time (RMST), or stratify the Cox model by the violating variable. This is documented for transparency — a key requirement in regulatory submissions.

---

### STEP 2.8 — Adverse Event Analysis

Four sub-analyses:

#### (a) Overall AE Incidence

| Arm | N | AE Rate | Severe AE Rate |
|---|---|---|---|
| IO (Pembrolizumab) | 295 | **58.0%** | **19.7%** |
| Chemo (Docetaxel) | 203 | **64.9%** | **23.9%** |

#### (b) AE Severity Distribution
Both arms show similar proportions of Mild/Moderate/Severe within their AE populations — the difference is in the **overall rate**, not the severity profile.

#### (c) Top 5 AE Terms (Chemo arm)

| AE Term | Rate | Drug-Class Signal? |
|---|---|---|
| Peripheral Neuropathy | 13.7% | ✅ Classic docetaxel toxicity |
| Fatigue | 13.7% | Common both arms |
| Neutropenia | 10.7% | ✅ Bone marrow suppression |
| Alopecia | 10.2% | ✅ Taxane hallmark |
| Nausea | 9.8% | ✅ GI toxicity |

#### (d) Time-to-First-AE KM Curve
Treats first AE occurrence as a time-to-event outcome (patients without AEs are censored at OS time).

```
Both arms: first AEs appeared within 7–30 days
Both arms: majority of AEs accumulated in first 100 days
Chemo plateau: ~67% cumulative AE incidence
IO plateau   : ~60% cumulative AE incidence
```

> **Interpretation:** The Chemo arm reached a higher cumulative AE burden and plateaued there. The gap opened early (~30–50 days) and persisted throughout follow-up — confirming that Chemo has a consistently higher overall toxicity load, not just earlier-onset AEs.

---

## 📋 Phase 2 Results Summary

```
OVERALL SURVIVAL
─────────────────────────────────────────────────
Median OS — IO    : 529 days  (17.4 months)
Median OS — Chemo : 257 days   (8.5 months)
Difference        : ~272 days  (~9 months)

Unadjusted HR (IO vs Chemo): 0.476  [95% CI: 0.399 – 0.604]
Adjusted HR   (IO vs Chemo): 0.501  [95% CI: 0.398 – 0.631]
Log-rank p-value           : < 0.0001

SAFETY
─────────────────────────────────────────────────
Any AE rate     — IO    : 58.0%
Any AE rate     — Chemo : 64.9%
Severe AE rate  — IO    : 19.7%
Severe AE rate  — Chemo : 23.9%

BENEFIT-RISK STATEMENT:
IO was associated with ~50% lower hazard of death AND
lower AE burden — a favourable benefit-risk profile.
```

---

## 🔗 Bridge to Phase 3

Phase 2 produced **two important signals** that motivate Phase 3:

**1. PD-L1 channeling bias is real.**
Table 1 showed a large PD-L1 imbalance (69% HIGH in IO vs 16% in Chemo). Even though regression adjustment barely changed the HR (0.476 → 0.501), a proper causal analysis using **IPTW creates a pseudo-population** where this imbalance is fully resolved — not just controlled for regression.

**2. Regression adjustment is not sufficient for causal claims.**
Adjusted Cox tells us "IO is better *after controlling for* age, sex, PD-L1." But it does not tell us "IO *caused* better survival." For causal language (required in regulatory submissions and HEOR), you need propensity score-based methods (Phase 3a) and doubly robust estimation (Phase 3b TMLE).

---

## 🧠 Key R Concepts Demonstrated

| Concept | Function | Purpose |
|---|---|---|
| Survival object | `Surv(time, event)` | Packages time + event for all survival functions |
| Kaplan-Meier | `survfit()` + `ggsurvplot()` | Non-parametric survival curve |
| Log-rank test | `survdiff()` | Test curve equality |
| Cox PH model | `coxph()` | Estimate hazard ratio |
| PH assumption | `cox.zph()` + `ggcoxzph()` | Validate Cox model assumption |
| Table 1 | `CreateTableOne()` | Standardised baseline table |
| Data wrangling | `dplyr` pipe chain | LOT=1, PD-L1, cohort assembly |
| AE time-to-event | `survfit(Surv(ae_time, ae_event))` | KM for safety endpoint |

---

## 📦 Deliverables from Phase 2

| Output | Format | Content |
|---|---|---|
| `table1_baseline.csv` | CSV | Baseline characteristics by arm |
| KM overall survival plot | ggplot2 | IO vs Chemo OS curves with risk table |
| KM by PD-L1 | ggplot2 | Faceted survival by biomarker subgroup |
| KM time-to-first-AE | ggplot2 | Cumulative AE incidence curves |
| Cox HR table | Console / data.frame | HR, CI, p-value for all covariates |
| Schoenfeld residual plot | ggplot2 | PH assumption visual check |

---

📂 [← Phase 1](../phase1_cohort/README.md) | [Phase 3 →](../phase3_causal/README.md)

---

*Synthetic data. All results are for portfolio/educational purposes only.*
