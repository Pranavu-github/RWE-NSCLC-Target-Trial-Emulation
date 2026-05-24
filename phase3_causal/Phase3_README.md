# Phase 3 — Causal Inference: Propensity Scoring, IPTW & TMLE
### `Phase_3a_Propensity_Modeling.ipynb` + `03b_weighted_survival_tmle.R` | Python + R

![Phase](https://img.shields.io/badge/Phase-3%20of%203-blue)
![Tools](https://img.shields.io/badge/Tools-Python%20%7C%20R-informational)
![Method](https://img.shields.io/badge/Method-IPTW%20%7C%20TMLE-purple)
![Primary HR](https://img.shields.io/badge/Primary%20HR-0.506-brightgreen)
![TMLE RD](https://img.shields.io/badge/TMLE%2012m%20RD-%2B25.2%25-brightgreen)

---

## 🎯 What Does This Phase Do?

Phase 2 showed a large survival difference between IO and Chemo (HR ≈ 0.48) and documented a major confounding problem: PD-L1 channeling bias. Doctors preferentially prescribed Pembrolizumab to patients with high PD-L1 — a group already biologically predisposed to better outcomes.

Phase 3 answers:

> *"After rigorously removing the effect of treatment selection bias, what is the true causal effect of Pembrolizumab on survival?"*

This requires two steps:
- **Phase 3a (Python):** Estimate *how likely* each patient was to receive their actual treatment, and use that probability to re-balance the two groups
- **Phase 3b (R):** Run survival models on the re-balanced groups, then validate with a doubly robust estimator and three sensitivity analyses

**Two files:**

| File | Tool | What it does |
|---|---|---|
| `Phase_3a_Propensity_Modeling.ipynb` | Python (Jupyter) | PS modeling, IPTW construction, covariate balance |
| `03b_weighted_survival_tmle.R` | R | Weighted Cox, TMLE, interaction, sensitivity analyses |

---

## 🧩 The Core Problem: Why Can't We Just Compare the Groups?

Imagine two groups of patients: Group A received Pembrolizumab, Group B received Docetaxel. Group A happened to have 69% PDL1_HIGH patients; Group B only 16%. Group A was also slightly younger.

If Group A survives longer, is it because:
- **Pembrolizumab works better?** (what we want to know)
- **High-PD-L1 patients have better prognosis regardless of drug?** (confounding)
- **Younger patients survive longer?** (confounding)

The answer is: **all three at once.** The naive HR in Phase 2 (0.476) mixes all of these signals together. IPTW attempts to separate the drug effect from the selection effects.

---

## 📓 Phase 3a — Propensity Score Modeling (Python Notebook)

### What is a Propensity Score?

> **Simple explanation:** The propensity score is the probability that a patient received their actual treatment, given their measured characteristics.
>
> *P(Treatment = IO | age, sex, stage, PD-L1, year)*
>
> A patient who is 65, male, Stage IVA, PDL1_HIGH, treated in 2020 has a **high propensity** for IO — because all their characteristics point toward IO being the likely prescription. A patient who is 72, female, Stage IIIB, PDL1_NEG has a **low propensity** for IO — doctors would typically choose chemo.

The propensity score summarises all confounders into a single number between 0 and 1. Once you have it, you can use it to re-balance the groups.

---

### Cohort Construction (Cell 5)

The notebook builds the N=498 analytic cohort directly from raw CSVs — independently of Phase 1 SQL — as a cross-validation check. Logic is identical: LOT=1, Stage IIIA–IVB, PD-L1 from value_text, os_days > 0.

```
Output: N = 498  |  IO = 295  |  Chemo = 203
```

Key columns added here (required by Phase 3b):
- `os_days`, `os_event` — survival endpoint
- `tx_duration_days` — treatment duration (for per-protocol sensitivity analysis)
- `treatment_binary` — 1 = IO, 0 = Chemo

---

### Confounders Selected (Cell 7)

```python
confounders = ["age", "sex", "stage", "pdl1_category", "index_year"]
```

**Why these five?**

| Confounder | Affects Treatment? | Affects Outcome? | Confounding Role |
|---|---|---|---|
| `age` | Yes — older patients may get chemo | Yes — age prognostic for NSCLC | ✅ Confounder |
| `sex` | Mild — female slightly more IO | Yes — females better prognosis | ✅ Confounder |
| `stage` | Yes — advanced stage may get chemo combo | Yes — strong prognostic factor | ✅ Confounder |
| `pdl1_category` | **Strong** — PDL1_HIGH → IO (channeling) | Yes — PD-L1 prognostic | ✅ **Primary confounder** |
| `index_year` | Yes — IO adoption grew over 2017–2024 | Yes — care quality improved over time | ✅ Confounder |

> **Why not include more variables?** Including variables that affect treatment but NOT outcome (instruments) or that affect outcome but not treatment (pure prognostic factors) can destabilise the propensity model. The 5 chosen variables are all genuine confounders — they influence both treatment choice and outcome.

---

### Preprocessing Pipeline (Cell 10)

```python
categorical_cols = ["sex", "stage", "pdl1_category"]   # one-hot encoded
numeric_cols     = ["age", "index_year"]                # passed through unchanged
```

**OneHotEncoder(drop="first"):** For each categorical variable, creates binary 0/1 columns for each category, dropping one to avoid perfect multicollinearity. For example, `pdl1_category` becomes: `pdl1_LOW`, `pdl1_HIGH`, `pdl1_UNKNOWN` (PDL1_NEG is the reference, dropped).

---

### Model A: Logistic Regression PS (Primary)

```python
logistic_pipeline = Pipeline([
    ("preprocess", preprocessor),
    ("model", LogisticRegression(max_iter=1000))
])
```

**AUC = 0.771**

> **What does AUC mean here?**
> AUC (Area Under the ROC Curve) measures how well the model predicts which treatment a patient received based on their confounders.
>
> - AUC = 0.5 → model can't predict treatment at all (pure chance) → no confounding
> - AUC = 0.771 → moderate predictability → **moderate confounding** exists (as expected in this dataset)
> - AUC > 0.9 → very strong selection bias — the model can almost perfectly predict who got IO vs Chemo based on characteristics alone
>
> 0.771 is the "Goldilocks zone" for an RWE propensity model — enough confounding to justify causal methods, but not so extreme that overlap collapses.

**Why logistic regression as the primary PS model?**
The FDA RWE Framework and EMA Guidance both recommend logistic regression as the reference PS method for regulatory submissions — it is transparent, interpretable, and well-understood. Machine learning PS (XGBoost) is used as a **sensitivity analysis only** (Phase 3b SA3).

---

### Model B: XGBoost PS (Sensitivity)

```python
XGBClassifier(n_estimators=300, max_depth=3, learning_rate=0.05,
              subsample=0.8, colsample_bytree=0.8, eval_metric="logloss")
```

**AUC = 0.880**

XGBoost captured more non-linear patterns in the data (AUC 0.771 → 0.880). It is stored as `ps_xgb` and used only in SA3 of Phase 3b. The higher AUC confirms that XGBoost is a more flexible model, but **flexibility ≠ better for causal inference** — a highly flexible PS model can overfit and produce unstable weights.

---

### Stabilized IPTW Construction (Cell 17)

**What is IPTW?**

> Each patient gets a weight that is the inverse of their probability of receiving their actual treatment. Patients who were "unlikely" to receive the treatment they got get upweighted — because they represent patients who are underrepresented in that arm.
>
> **Simple analogy:** Imagine a survey where rich people (10% of population) are 50% of respondents. To get unbiased population estimates, you downweight them. IPTW does the same for patients: it corrects for over/under-representation of different patient types in each arm.

**Stabilized IPTW formula:**

```
For IO patients (treatment = 1):
    iptw = P(T=1) / P(T=1 | confounders)  =  marginal probability / propensity score

For Chemo patients (treatment = 0):
    iptw = P(T=0) / P(T=0 | confounders)  =  (1 - marginal) / (1 - propensity score)
```

The numerator `P(T=1) = 0.592` (treatment prevalence) **stabilizes** the weight — it prevents extreme values and ensures the weighted pseudo-population has the same total size as the original. Unstabilized weights (`1 / PS`) can produce extreme outlier weights that destabilise models.

```python
p_treat = y.mean()   # 0.592 — marginal probability of IO

df["iptw"] = np.where(
    df["treatment_binary"] == 1,
    p_treat / df["ps_logistic"],           # IO patients
    (1 - p_treat) / (1 - df["ps_logistic"]) # Chemo patients
)
```

An epsilon clip (`ps = ps.clip(0.01, 0.99)`) is applied before division to prevent extreme weights from patients with near-zero propensity scores.

---

### Weight Trimming (Cell 18)

```python
lower = df["iptw"].quantile(0.01)  # 1st percentile
upper = df["iptw"].quantile(0.99)  # 99th percentile
df["iptw_trimmed"] = df["iptw"].clip(lower, upper)
```

**Why trim?** A patient with propensity score = 0.02 who received IO would get weight = 0.592 / 0.02 = **29.6** — they'd count as 30 people in the pseudo-population. One unusual patient with an extreme weight can dominate the entire analysis.

#### Weight Diagnostics — Results

```
Statistic        Raw IPTW    Trimmed IPTW
────────────────────────────────────────
Mean               0.970        0.967
Max                3.328        2.750
Min                0.506        0.514
Std Dev            0.461        0.447
────────────────────────────────────────
```

> **Interpretation:** Maximum weight of 2.75 means the most extreme patient counts as 2.75 people in the pseudo-population — very stable. No weights > 10 (a common instability threshold). Raw and trimmed IPTW are nearly identical, confirming the propensity model has **good overlap** — both treatment arms contain comparable patients.

---

### Propensity Score Overlap (Cell 20)

The overlap histogram plots PS distributions for IO and Chemo patients on the same chart.

```
Pembrolizumab patients: PS mostly 0.5 – 0.8
Docetaxel patients    : PS mostly 0.1 – 0.6
Clear overlap region  : ~0.5 – 0.7
```

> **Why overlap matters:** IPTW only works if there are patients in **both** treatment arms across the full PS range. If all high-PS patients received IO and zero received Chemo, there is no information to compare them. The overlap region is where the comparison is valid — outside it, we're extrapolating.

---

### Covariate Balance: SMD Table + Love Plot (Cell 23)

**This is the key diagnostic that proves IPTW worked.**

**What is SMD (Standardized Mean Difference)?**
SMD measures how different the two arms are on each confounder, expressed in units of standard deviations:

```
SMD = |mean_IO − mean_Chemo| / pooled standard deviation
```

- **|SMD| < 0.10** = balanced (FDA/EMA threshold) ✅
- **|SMD| ≥ 0.10** = imbalance remains — PS model needs review

**Before vs After IPTW:**

| Confounder | SMD Before IPTW | SMD After IPTW | Balanced? |
|---|---|---|---|
| age | Moderate | < 0.10 | ✅ |
| sex | Small | < 0.10 | ✅ |
| stage (IIIB) | Moderate | < 0.10 | ✅ |
| stage (IVA) | Moderate | < 0.10 | ✅ |
| stage (IVB) | Small | < 0.10 | ✅ |
| pdl1_HIGH | **Large** | < 0.10 | ✅ |
| pdl1_LOW | Moderate | < 0.10 | ✅ |
| pdl1_NEG | Moderate | < 0.10 | ✅ |
| index_year | Small | < 0.10 | ✅ |

**The Love Plot** (`love_plot_smd.png`) visualises this — each row is a confounder, red circles = before IPTW, blue diamonds = after IPTW. All blue diamonds should fall left of the 0.10 dashed line.

> **Why does this matter to a recruiter?** The Love Plot is the standard figure in every published propensity score paper. Knowing how to produce and interpret it demonstrates practical RWE methodology knowledge — not just textbook awareness.

---

### Export (Cell 29)

```python
df.to_csv("Phase_3b_weighted_survival_dataset.csv", index=False)
```

This CSV is the handoff file from Python → R. Key columns it contains:

```
patient_id, treatment_binary, os_days, os_event, age, sex, stage,
pdl1_category, index_year, ps_logistic, ps_xgb,
iptw, iptw_trimmed, tx_duration_days
```

---

## 📊 Phase 3b — Weighted Survival Analysis + TMLE (R Script)

### STEP 5.1–5.2: Load Data + Survey Design

```r
df$weight <- df$iptw_trimmed
design <- svydesign(ids = ~1, weights = ~weight, data = df)
```

**Why `svydesign()`?**
Standard R functions (`coxph`, `lm`) assume all observations are equally weighted. The `survey` package's `svydesign()` object tells R that each patient has a different contribution defined by their IPTW weight. This correctly propagates weight uncertainty into standard errors and confidence intervals.

> **Analogy:** `svydesign()` is like telling R "this is a weighted ballot box — Patient A's vote counts 1.8 times, Patient B's counts 0.6 times." Every subsequent `svycoxph()` call respects that weighting.

---

### STEP 5.3: IPTW-Weighted Cox Model (Primary Causal Estimate)

```r
cox_model <- svycoxph(Surv(os_days, os_event) ~ treatment_binary, design = design)
```

```
Primary Result:
─────────────────────────────────────────────────────────────
Weighted HR (IO vs Chemo): 0.506  [95% CI: 0.40 – 0.64]
p-value                 : < 0.001
─────────────────────────────────────────────────────────────
```

> **Clinical interpretation:** After rebalancing the two arms using IPTW — so that IO and Chemo patients look similar on age, sex, stage, PD-L1, and calendar year — Pembrolizumab was associated with **49% lower hazard of death** compared to Docetaxel.
>
> **Why HR moved from 0.476 (Phase 2 unadj) to 0.506 (IPTW)?**
> The unadjusted HR was slightly too optimistic for IO because it included the PD-L1 channeling bias (IO patients were pre-selected for better outcomes). IPTW corrects for this — the "true" causal effect is slightly less extreme but still clinically and statistically highly significant.
>
> **ATE vs ATT:** The IPTW Cox HR estimates the **Average Treatment Effect (ATE)** — what would happen if we gave every patient IO vs if we gave every patient Chemo. This is the estimand relevant for population-level treatment decisions and regulatory approval.

---

### STEP 5.4: Treatment × PD-L1 Interaction

```r
cox_interaction <- svycoxph(
  Surv(os_days, os_event) ~ treatment_binary * pdl1_category,
  design = design
)
```

**Why test this interaction?**
Pembrolizumab is approved specifically for PDL1_HIGH patients (KEYNOTE-024 showed strongest benefit at ≥50%). If PD-L1 is a **predictive biomarker**, the survival benefit should be largest in PDL1_HIGH and smallest in PDL1_NEG.

**Result:** No statistically significant interaction detected. All interaction terms had p > 0.05 and confidence intervals crossing 1.0.

> **Interpretation:** In this real-world cohort, the survival benefit of Pembrolizumab was broadly consistent across PD-L1 subgroups — not confined to PDL1_HIGH. Two possible explanations:
> 1. **Power limitation:** Subgroup analyses require much larger N to detect interactions. With 498 patients split across 4 PD-L1 groups × 2 arms, each cell is small.
> 2. **Real-world vs trial:** In clinical practice, Pembrolizumab may be given across a broader PD-L1 range than strict trial criteria, and real-world patients may differ from trial populations.
>
> This is not a failure of the analysis — it is a genuine, reportable real-world finding.

---

### STEP 5.5–5.7: IPTW Kaplan-Meier Curves

Two KM implementations are used:

| Function | Purpose | Statistical role |
|---|---|---|
| `svykm()` | Design-based weighted KM | **Formal inference** — correct CI propagation |
| `survfit(weights=iptw_trimmed)` | Approximate weighted KM | **Visualisation only** — used for ggsurvplot |

> **Why two methods?** `ggsurvplot` cannot accept `svykm` objects directly. So the publication-quality plot uses `survfit` with weights (approximate), while the statistically valid inference comes from `svycoxph`. This is standard practice — clearly documented in the code comments and should be noted in any methods section.

---

### STEP 5.8: TMLE — Targeted Maximum Likelihood Estimation

**This is the methodological centrepiece of Phase 3.**

#### What is TMLE? (Plain English)

> IPTW adjusts for confounding by reweighting patients based on their treatment probability. This works if the **propensity model** is correctly specified.
>
> Outcome regression (like adjusted Cox) adjusts by modelling the survival outcome directly. This works if the **outcome model** is correctly specified.
>
> **TMLE does both simultaneously** and is valid if *either one* of the two models is correct — you get two chances to be right. This property is called **doubly robust** and is required by regulators for causal claims in modern RWE submissions.
>
> Think of it as: IPTW + a targeted correction step that "nudges" the estimate toward the true causal parameter, using information from both the treatment and outcome models.

#### TMLE Estimand: 12-Month Survival

```
Y_1yr = 1  if patient survived ≥365 days
Y_1yr = 0  if patient died within 365 days (os_event=1 AND os_days < 365)
Y_1yr = NA if censored before 365 days (excluded)

ATE = E[Y(IO)] − E[Y(Chemo)]
    = difference in 12-month survival probability
    = causal risk difference
```

#### TMLE Analysis Set

```
Full cohort:         498 patients
Retained for TMLE:   498 patients (100%)
12-month survivors:  260 (52.2%)
12-month deaths:     238 (47.8%)
```

> No patients were excluded for early censoring — all 498 patients had known 12-month status (either confirmed death or confirmed survival to 365 days). This simplifies the TMLE substantially and is a feature of the clean synthetic dataset.

#### TMLE Inputs

```r
Y = Y_1yr          # binary outcome: survived 12 months? (0/1)
A = treatment_binary  # 1 = IO, 0 = Chemo
W = W_matrix       # 8 confounder columns (dummy-coded)

W columns: age, sex_male, pdl1_high, pdl1_low, pdl1_neg,
           stage_iiib, stage_iva, stage_ivb
# PDL1_NEG and IIIA are reference levels (dropped to avoid collinearity)
```

#### TMLE Results

```
─────────────────────────────────────────────────────────────
P(12m survival | IO)    : 62.0%
P(12m survival | Chemo) : 36.7%

ATE (Risk Difference)   : +0.252  [95% CI: 0.148 – 0.356]
p-value                 : < 0.001

Risk Ratio (IO / Chemo) : 1.69
Odds Ratio (IO / Chemo) : 2.80
─────────────────────────────────────────────────────────────
```

> **Clinical interpretation:**
> - **62.0% vs 36.7%:** If we could give every NSCLC patient in this population Pembrolizumab, 62% would survive 12 months. Under Docetaxel, only 36.7% would. That is a 25.2 percentage point improvement.
> - **RR = 1.69:** IO patients were 1.7× more likely to be alive at 12 months than Chemo patients.
> - **OR = 2.80:** The odds of surviving 12 months were 2.8× higher under IO than Chemo.
>
> **Consistency check:** The TMLE result (doubly robust, binary outcome) and the IPTW Cox result (continuous time-to-event) both point in the same direction with similar magnitude. This cross-method consistency is strong evidence of a genuine causal signal.

---

### STEP 5.9: Sensitivity Analyses

**Why do sensitivity analyses?**
Every causal analysis rests on assumptions that cannot be proven — only stress-tested. Sensitivity analyses ask: *"Does our conclusion hold if we relax a key assumption?"* In a regulatory submission, at least 2–3 are required. Three were implemented here.

---

#### SA1: E-Value (Unmeasured Confounding Threshold)

**The question it answers:** *"How strong would an unmeasured confounder have to be to fully explain away the IO survival benefit?"*

> **Simple analogy:** Imagine we found a hidden variable X that we didn't measure — perhaps smoking history. How strongly would X need to be associated with both treatment choice AND survival to make the IO-Chemo difference disappear? The E-value gives a minimum threshold for that association.
>
> A high E-value = the result is robust — you'd need a very strong hidden confounder to explain it away. A low E-value = a small unmeasured confounder could eliminate the finding.

**Formula (VanderWeele & Ding, 2017):**
```
E-value = HR* + √(HR* × (HR* − 1))
where HR* = 1/HR  (flipped because HR < 1)
```

```
Primary HR           : 0.506   (IO vs Chemo)
Flipped HR (1/0.506) : 1.976
E-value (point)      : ~3.7
```

> **Interpretation:** An unmeasured confounder would need to be associated with both treatment assignment AND survival outcome by a factor of at least ~3.7-fold on the risk ratio scale to fully explain away the observed HR of 0.506. This is a high threshold — strong robustness to unmeasured confounding.

---

#### SA2: Per-Protocol Analysis (Treatment Duration ≥90 Days)

**The question it answers:** *"Does the IO benefit hold in patients who actually stayed on treatment long enough to receive it?"*

**Intention-to-treat (ITT, the primary analysis):** Patients are analysed in the arm they started, regardless of what happened next (discontinuation, switching). This is the standard for regulatory analyses.

**Per-protocol:** Restricts to patients who completed a minimum treatment course (≥90 days). Tests whether early discontinuers — who may be sicker or less tolerant — are driving the result.

```
Full cohort      : 498 patients
Per-protocol (≥90d): 498 patients
Removed          : 0

Per-protocol HR  : 0.506
Primary ITT HR   : 0.506
```

> **Result:** Identical — because all patients in the synthetic dataset had treatment duration ≥90 days. In real-world data, 15–20% of patients would discontinue within 90 days (toxicity, early progression), making this a genuinely differentiated sensitivity analysis. This is retained as a **structural placeholder** — the code is correct and ready for real data application.

---

#### SA3: Alternate Propensity Score Model (XGBoost IPTW)

**The question it answers:** *"Does the result change if we use a different, more flexible propensity model?"*

XGBoost PS (`ps_xgb`, AUC=0.880) is used to construct an alternate set of IPTW weights, which are then used in a second weighted Cox model.

```
Primary logistic IPTW HR : 0.506
XGBoost IPTW HR          : 0.495
Difference (log scale)   : < 0.10  ✅ Consistent
```

> **Interpretation:** The result is robust to PS model specification — whether you use interpretable logistic regression or flexible XGBoost, the HR is nearly identical (~0.01 difference). This tells us the propensity score approach is not driving the conclusion — the underlying data signal is real and consistent.

---

## 📋 Full Results Summary

```
# =============================================================
# FULL CAUSAL ANALYSIS — RESULTS SUMMARY
# =============================================================
# Outcome  : Overall Survival | Reference: Docetaxel (Chemo)
# Estimand : Average Treatment Effect (ATE)
# -------------------------------------------------------------
#
#  Analysis                          | Estimate |  Value
#  ----------------------------------|----------|--------
#  Phase 2: Unadjusted Cox           |    HR    |  0.476
#  Phase 2: Adjusted Cox (age+sex+   |    HR    |  0.479
#           PD-L1)                   |          |
#  Phase 3: IPTW Cox (primary)       |    HR    |  0.506
#  Phase 3: TMLE (12-month RD)       |    RD    |  0.252
#  SA2: Per-Protocol (tx >= 90d)     |    HR    |  0.506
#  SA3: XGBoost IPTW                 |    HR    |  0.495
#
# KEY TAKEAWAY:
#   All 6 analyses point in the same direction (HR < 1 / RD > 0).
#   Consistent direction across unadjusted, adjusted, IPTW, and
#   TMLE = robust causal evidence favoring Pembrolizumab.
# =============================================================
```

---

## 🔍 Method Comparison: Why Use All Three?

| Method | Adjusts For | Assumes Correct | Causal Claim? |
|---|---|---|---|
| Adjusted Cox (Phase 2) | Regression covariates | Outcome model | ❌ Associational |
| IPTW Cox (Phase 3, primary) | PS-reweighted pseudo-pop | PS model | ✅ Causal (ATE) |
| TMLE (Phase 3, doubly robust) | Both PS + outcome model | Either one | ✅ Strongest causal |

> **The three-method approach is the industry standard for regulatory-grade RWE.** Using all three and showing consistent results across them is how you build credibility that the finding is not an artifact of model choice.

---

## 🧠 Key Technical Concepts Demonstrated

### Python (Phase 3a)

| Concept | Implementation | Industry relevance |
|---|---|---|
| Propensity score estimation | `LogisticRegression` + `Pipeline` | FDA-preferred primary PS method |
| ML PS model | `XGBClassifier` | Sensitivity analysis / doubly robust |
| Stabilized IPTW | Marginal probability / PS | Prevents extreme weights |
| PS overlap check | Histogram (`matplotlib`) | Positivity assumption check |
| Covariate balance | SMD + weighted means | Love Plot — standard PS diagnostic |
| PS clipping | `epsilon = 0.01` | Prevents division by near-zero |
| Weight trimming | 1st/99th percentile | Stabilizes estimates |

### R (Phase 3b)

| Concept | Function | Why Important |
|---|---|---|
| Survey-weighted Cox | `svycoxph()` | Correct SE propagation with IPTW |
| Survey design object | `svydesign()` | Encapsulates IPTW for all survey functions |
| Design-based KM | `svykm()` | Weighted survival curves with correct CI |
| TMLE | `tmle()` package | Doubly robust, regulatory grade |
| Interaction model | `treatment * pdl1_category` | Biomarker as predictive modifier |
| E-value | VanderWeele formula | Unmeasured confounding robustness |
| Per-protocol filter | `filter(tx_duration_days >= 90)` | Protocol adherence sensitivity |
| XGBoost IPTW | `ifelse(treatment==1, p/ps_xgb, ...)` | PS model robustness |

---

## 📦 Deliverables from Phase 3

| Output | Format | Content |
|---|---|---|
| `Phase_3b_weighted_survival_dataset.csv` | CSV | N=498 with IPTW weights, PS scores, all endpoints |
| `love_plot_smd.png` | PNG | Covariate balance before/after IPTW |
| IPTW Cox HR | Console | Primary causal estimate: HR=0.506 |
| IPTW KM curves | ggsurvplot | Weighted OS curves + risk table |
| PD-L1 subgroup KM | ggsurvplot (faceted) | Interaction visualisation |
| TMLE result | Console | 12m RD=+25.2%, RR=1.69, OR=2.80 |
| Sensitivity summary table | data.frame | 6-row results across all methods |

---

📂 [← Phase 2](../phase2_survival/README.md) | [← Back to Summary](../SUMMARY.md)

---

*Synthetic data. All results are for portfolio/educational purposes only.*
