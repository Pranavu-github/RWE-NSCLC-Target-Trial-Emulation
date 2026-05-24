
# =============================================================================
# Phase II – Descriptive & Prognostic Analysis
# Study   : Real-World Effectiveness of Pembrolizumab vs Docetaxel
#           in Advanced NSCLC — A Target Trial Emulation
# Input   : Raw CSVs
# Output  : Table 1 (baseline characteristics), KM curves, Cox PH model,
#           AE incidence analysis
# =============================================================================
# The IPTW-weighted (causal) analysis lives in Phase_II_Weighted_Survival_Analysis.R
# =============================================================================

# -- LIBRARIES -----------------------------------------------------------------
library(survival)    # Surv(), survfit(), coxph()
library(survminer)   # ggsurvplot(), ggcoxzph()
library(dplyr)       # data wrangling
library(tidyr)       # pivot operations
library(tableone)    # CreateTableOne() for Table 1

# -- CONFIGURATION -------------------------------------------------------------
DATA_DIR  <- "C:/Users/PRANAVU.G/Desktop/PORTFOLIO - 2026/GITHUB_REFINED_CLAUDE/Datasets"
STUDY_END <- as.Date("2023-12-31")

# =============================================================================
# STEP 2.1: LOAD RAW DATA
# =============================================================================
# We read the 7 source tables directly
# In a real pharma workflow these would come from a locked SAS/SDF dataset.
patients       <- read.csv(file.path(DATA_DIR, "patients.csv"),       stringsAsFactors = FALSE)
diagnoses      <- read.csv(file.path(DATA_DIR, "diagnoses.csv"),      stringsAsFactors = FALSE)
treatments     <- read.csv(file.path(DATA_DIR, "treatments.csv"),     stringsAsFactors = FALSE)
biomarkers     <- read.csv(file.path(DATA_DIR, "biomarkers.csv"),     stringsAsFactors = FALSE)
death          <- read.csv(file.path(DATA_DIR, "death.csv"),          stringsAsFactors = FALSE)
adverse_events <- read.csv(file.path(DATA_DIR, "adverse_events.csv"), stringsAsFactors = FALSE)

# Convert all date columns up front (avoids repeated as.Date() calls below)
patients       <- patients       %>% mutate(across(contains("_start") | contains("_end"), as.Date))
diagnoses      <- diagnoses      %>% mutate(diagnosis_date = as.Date(diagnosis_date))
treatments     <- treatments     %>% mutate(across(c(start_date, end_date), as.Date))
biomarkers     <- biomarkers     %>% mutate(test_date  = as.Date(test_date))
death          <- death          %>% mutate(death_date = as.Date(death_date))
adverse_events <- adverse_events %>% mutate(ae_date    = as.Date(ae_date))

cat(sprintf("Loaded: %d patients | %d treatment records | %d death records\n",
            nrow(patients), nrow(treatments), nrow(death)))

# =============================================================================
# STEP 2.2: BUILD ANALYTIC COHORT
# =============================================================================
# -- 2.2a: First-line treatment per patient (earliest start_date) -------------
# DENSE_RANK equivalent in R: arrange + slice(1) gives the first-line record
tx_1l <- treatments %>%
  group_by(patient_id) %>%
  arrange(start_date) %>%
  slice(1) %>%
  ungroup() %>%
  rename(index_date    = start_date,
         tx_end_date   = end_date,
         first_line_drug = drug_name)

View(tx_1l)

# Classify treatment arm
tx_1l <- tx_1l %>%
  mutate(treatment_arm = case_when(
    grepl("pembrolizumab", tolower(first_line_drug)) ~ "IO",
    grepl("docetaxel",     tolower(first_line_drug)) ~ "Chemo",
    TRUE                                             ~ "Other"
  )) %>%
  filter(treatment_arm %in% c("IO", "Chemo"))

View(tx_1l)

# -- 2.2b: PD-L1 status — most recent pre-index test -------------------------
# WHY pre-index only?
#   Post-treatment PD-L1 can be altered by therapy itself.
#   We want the BASELINE bio-marker that informed the treatment decision.
pdl1 <- biomarkers %>%
  filter(biomarker == "PD-L1") %>%
  inner_join(tx_1l %>% select(patient_id, index_date), by = "patient_id") %>%
  filter(test_date <= index_date) %>%
  group_by(patient_id) %>%
  arrange(desc(test_date)) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(pdl1_group = case_when(
    value_text == ">=50%"   ~ "PDL1_HIGH",
    value_text == "1-49%"   ~ "PDL1_LOW",
    value_text == "<1%"     ~ "PDL1_NEG",
    TRUE                    ~ "PDL1_UNKNOWN"
  )) %>%
  select(patient_id, pdl1_group)

View(pdl1)

# -- 2.2c: Primary diagnosis (earliest record) --------------------------------
diag_primary <- diagnoses %>%
  group_by(patient_id) %>%
  arrange(diagnosis_date) %>%
  slice(1) %>%
  ungroup() %>%
  select(patient_id, diagnosis_date, stage, metastatic)

View(diag_primary)

# -- 2.2d: 2L flag (did patient receive a second-line treatment?) -------------
tx_2l_flag <- treatments %>%
  group_by(patient_id) %>%
  arrange(start_date) %>%
  mutate(lot = row_number()) %>%
  filter(lot == 2) %>%
  ungroup() %>%
  select(patient_id) %>%
  mutate(had_second_line = 1L)

View(tx_2l_flag) ## 150 entries second-line [I think 500 patients only IO, 150 patients both IO + Chemo]
## but chemo-alone how many patients..?

# -- 2.2e: Assemble final analytic cohort -------------------------------------
cohort <- tx_1l %>%
  inner_join(patients,     by = "patient_id") %>%
  inner_join(diag_primary, by = "patient_id") %>%
  filter(stage %in% c("IIIA","IIIB","IVA","IVB")) %>%   # all advanced NSCLC (III-IV), matches SQL cohort (n=500)
  left_join(pdl1,        by = "patient_id") %>%
  left_join(death,       by = "patient_id") %>%
  left_join(tx_2l_flag,  by = "patient_id") %>%
  mutate(
    # Derive age at index date
    age_at_index    = as.integer(format(index_date, "%Y")) - birth_year,
    # Coalesce missing PD-L1 to UNKNOWN
    pdl1_group      = coalesce(pdl1_group, "PDL1_UNKNOWN"),
    had_second_line = coalesce(had_second_line, 0L),
    # rw-OS endpoint
    # os_event = 1 if patient died; 0 if censored
    os_event  = as.integer(!is.na(death_date)),
    # os_days = death_date - index  OR  min(enrollment_end, study_end) - index
    os_days   = as.integer(ifelse(
      !is.na(death_date),
      difftime(death_date, index_date, units = "days"),
      difftime(pmin(coalesce(enrollment_end, STUDY_END), STUDY_END),
               index_date, units = "days")
    )),
    # Treatment duration (1L)
    tx1_duration_days = as.integer(difftime(tx_end_date, index_date, units = "days")),
    # Factor levels for modelling
    pdl1_group    = factor(pdl1_group,
                           levels = c("PDL1_NEG","PDL1_LOW","PDL1_HIGH","PDL1_UNKNOWN")),
    # PDL1_LOW = 1-49% TPS (was incorrectly labelled PDL1_MID — renamed for SQL consistency)
    treatment_arm = factor(treatment_arm, levels = c("Chemo", "IO")),  # Chemo = ref
    sex           = factor(sex,           levels = c("Female", "Male"))
  ) %>%
  filter(os_days > 0)   # remove any edge-case 0-day records

View(cohort) ## shows - 498 records [chemo => chemo, IO Mono => IO]

cat(sprintf("Analytic cohort: %d patients | IO=%d | Chemo=%d | Events=%d (%.1f%%)\n",
            nrow(cohort),
            sum(cohort$treatment_arm == "IO"),
            sum(cohort$treatment_arm == "Chemo"),
            sum(cohort$os_event),
            100 * mean(cohort$os_event)))

## Result: Analytic cohort: 498 patients | IO=295 | Chemo=203 | Events=367 (73.7%)

# =============================================================================
# STEP 2.3: TABLE 1 — BASELINE CHARACTERISTICS
# =============================================================================
# Table 1 is the first table in every clinical paper.
# It shows: are the two arms comparable at baseline?
# If not — this is the confounding we need to address in Phase 3 (IPTW/TMLE).
# Variables to include: age, sex, stage, PD-L1 status, 2L rate
# Stratified by: treatment_arm (IO vs Chemo)

table1_vars <- c("age_at_index", "sex", "stage", "pdl1_group",
                 "had_second_line", "os_days", "os_event")

cat_vars     <- c("sex", "stage", "pdl1_group", "had_second_line", "os_event")

t1 <- CreateTableOne(
  vars       = table1_vars,
  strata     = "treatment_arm",
  data       = cohort,
  factorVars = cat_vars,
  addOverall = TRUE
)

cat("\n")
cat("============================================================\n")
cat("TABLE 1 — BASELINE CHARACTERISTICS BY TREATMENT ARM\n")
cat("============================================================\n")
print(t1, showAllLevels = TRUE, formatOptions = list(big.mark = ","))


# =============================================================================
# BASELINE IMBALANCE / CHANNELING BIAS ASSESSMENT
# =============================================================================
#
# Protocol Exclusions
# -------------------
# - Excluded 2 Chemo patients with zero OS follow-up time
#   (index date = censoring date).
#
# Baseline Imbalance Findings
# ---------------------------
# Significant imbalance observed between treatment arms,
# consistent with channeling bias in real-world IO prescribing. [(KEYNOTE-024)]
#
# PD-L1 Distribution (p < 0.001)
# ------------------------------
#                    Chemo        IO
#   PDL1_HIGH         16%         69%
#   PDL1_NEG          29%          7%
#   PDL1_UNKNOWN      30%         13%
#
# Interpretation:
# - IO patients were substantially enriched for high PD-L1 expression.
# - Chemo arm contained more PD-L1 negative and unknown patients.
# - Findings suggest preferential pembrolizumab use in high expressors.
#
# Additional Imbalances
# ---------------------
# - Age: Chemo patients older by ~1.5 years (p = 0.012)
# - OS event rate: Chemo 88.7% vs IO 63.4% (p < 0.001)
#
# Analytical Implication
# ----------------------
# Baseline imbalances support the use of propensity score adjustment
# to reduce confounding in downstream causal survival analyses.
# =============================================================================

# Save as CSV for reporting
table1_df <- as.data.frame(print(t1, showAllLevels = TRUE, printToggle = FALSE))
write.csv(table1_df,
          file.path(DATA_DIR, "..", "..", "GITHUB_REFINED_CLAUDE", "table1_baseline.csv"))
cat("\nTable 1 saved as table1_baseline.csv\n")

# =============================================================================
# STEP 2.4: KAPLAN-MEIER OVERALL SURVIVAL
# =============================================================================
# KM estimator: non-parametric — makes NO assumption about the shape of survival.
# It estimates S(t) = P(surviving past time t) directly from observed events.
#
# Reading a KM curve:
#   Each step down = a death event
#   Flat sections  = no events (patients are still alive / censored)
#   Tick marks     = censored patients (lost to follow-up)
#   Median OS      = time at which the curve crosses 0.5

# -- 2.4a: Overall KM by treatment arm ----------------------------------------
km_overall <- survfit(Surv(os_days, os_event) ~ treatment_arm, data = cohort)

cat("\nMedian OS by arm:\n")
print(km_overall)

p_km_overall <- ggsurvplot(
  fit              = km_overall,
  data             = cohort,
  palette          = c("firebrick", "steelblue"),
  legend.labs      = c("Docetaxel (Chemo)", "Pembrolizumab (IO)"),
  xlab             = "Days from First-Line Treatment Start",
  ylab             = "Overall Survival Probability",
  title            = "Kaplan-Meier: Unadjusted Overall Survival\nAdvanced NSCLC — Pembrolizumab vs Docetaxel",
  risk.table       = TRUE,
  risk.table.y.text = FALSE,
  conf.int         = TRUE,
  pval             = TRUE,          # log-rank p-value
  pval.method      = TRUE,          # show "Log-rank" label
  surv.median.line = "hv",
  ggtheme          = theme_classic(),
  font.main        = c(10, "bold"),
  tables.height    = 0.28,
  break.time.by    = 180            # x-axis ticks every 6 months
)

print(p_km_overall)
summary(km_overall)$table

# -- 2.4b: KM by PD-L1 stratum ------------------------------------------------
# This is the key subgroup plot — shows PD-L1 as a predictive biomarker
# Expected: PDL1_HIGH IO arm should show the best survival (steepest separation)

km_pdl1 <- survfit(Surv(os_days, os_event) ~ treatment_arm + pdl1_group, data = cohort)

p_km_pdl1 <- ggsurvplot(
  fit              = km_pdl1,
  data             = cohort,
  facet.by         = "pdl1_group",
  palette          = c("firebrick", "steelblue"),
  legend.labs      = c("Chemo", "IO"),
  xlab             = "Days",
  ylab             = "Survival Probability",
  title            = "Survival by Treatment Arm and PD-L1 Expression Status\n(Unadjusted)",
  short.panel.labs = TRUE,
  ggtheme          = theme_bw()
)

print(p_km_pdl1)
summary(km_pdl1)$table

# =============================================================================
# STEP 2.5: LOG-RANK TEST
# =============================================================================
# Tests whether the survival curves are statistically different.
# H0: S_IO(t) = S_Chemo(t) for all t
# H1: at least one time point where they differ
#
# Limitation: log-rank test is most powerful when the hazard ratio is
# CONSTANT over time (proportional hazards). If there is early crossing or
# delayed separation (common with IO), consider weighted log-rank or RMST.

lr_test <- survdiff(Surv(os_days, os_event) ~ treatment_arm, data = cohort)

cat("\n============================================================\n")
cat("LOG-RANK TEST: IO vs Chemo\n")
cat("============================================================\n")
print(lr_test)

# =============================================================================
# LOG-RANK TEST SUMMARY (OVERALL SURVIVAL)
# =============================================================================
# Survival Comparison by Treatment Arm
# ------------------------------------
#                N      Observed    Expected
#   Chemo       203        180         119
#   IO          295        187         248

# Statistical Result
# ------------------
# - Log-rank Chi-square = 47.1
# - Degrees of freedom  = 1
# - p-value             = 7e-12

# Interpretation:
# - Strong statistically significant difference in overall survival
#   between treatment arms.
# - Chemo arm experienced substantially more death events than expected,
#   while IO arm experienced fewer than expected.
# - Findings favor improved survival outcomes in the IO cohort.
# =============================================================================

p_val_lr <- 1 - pchisq(lr_test$chisq, df = 1)
cat(sprintf("Chi-squared = %.3f  |  p-value = %.4f\n",
            lr_test$chisq, p_val_lr))
## Chi-squared = 47.086  |  p-value = 0.0000

if (p_val_lr < 0.05) {
  cat("  => Statistically significant difference (p < 0.05)\n")
} else {
  cat("  => No statistically significant difference at alpha=0.05\n")
}
## Result: Statistically significant difference (p < 0.05)

# =============================================================================
# STEP 2.6: COX PROPORTIONAL HAZARDS MODEL
# =============================================================================
# Cox model = semi-parametric model that estimates the HAZARD RATIO (HR).
# HR = ratio of hazard rates between two groups.
# HR = 0.7 means IO patients die at 70% the rate of Chemo patients.
#
# We fit TWO models:
#   (A) Un-adjusted: treatment_arm only (same as log-rank, expressed as HR)
#   (B) Adjusted  : + age + sex + stage (removes measured confounding)
# Difference between A and B = evidence of confounding by these variables.
# Residual difference after Phase 3 IPTW vs B = unmeasured confounding.

# -- 2.6a: Unadjusted Cox -----------------------------------------------------
cox_unadj <- coxph(Surv(os_days, os_event) ~ treatment_arm, data = cohort)

cat("\n============================================================\n")
cat("COX PH MODEL — UNADJUSTED\n")
cat("============================================================\n")
summary(cox_unadj)

# =============================================================================
# COX PROPORTIONAL HAZARDS MODEL (OVERALL SURVIVAL)
# =============================================================================
#
# Model Summary
# -------------
# - Total patients analyzed : 498
# - Total OS events         : 367
#
# Treatment Effect
# ----------------
#                    HR        95% CI              p-value
#   IO vs Chemo     0.49     (0.40 – 0.60)       1.74e-11
#
# Interpretation:
# - IO treatment was associated with ~51% lower hazard of death
#   compared with Chemo.
# - Strong statistically significant survival benefit observed
#   in the IO cohort.
#
# Model Performance
# -----------------
# - Concordance Index (C-index): 0.582
# Global Model Tests
# - Likelihood Ratio Test : 44.26 (p = 3e-11)
# - Wald Test             : 45.25 (p = 2e-11)
# - Score/Log-rank Test   : 47.08 (p = 7e-12)

# All global tests strongly support treatment arm as a significant
# predictor of overall survival.
# =============================================================================

# -- 2.6b: Adjusted Cox -------------------------------------------------------
# Co-variates chosen a prior based on clinical knowledge:
#   age        : older patients have worse survival (prognostic)
#   sex        : females generally better prognosis in NSCLC
#   pdl1_group : strong prognostic AND predictive bio-marker for IO
# This is NOT a full propensity adjustment (that's Phase 3 IPTW).
# It's a regression adjustment for key measured con-founders.

cox_adj <- coxph(Surv(os_days, os_event) ~ treatment_arm + age_at_index + sex + pdl1_group, data = cohort)

cat("\n============================================================\n")
cat("COX PH MODEL — ADJUSTED (age + sex + PD-L1)\n")
cat("============================================================\n")
summary(cox_adj)

# =============================================================================
# ADJUSTED COX PROPORTIONAL HAZARDS MODEL (OVERALL SURVIVAL)
# =============================================================================
# Model Summary
# - Total patients analyzed : 498
# - Total OS events         : 367
#
# Covariates Included
# -------------------
# - Treatment arm
# - Age at index
# - Sex
# - PD-L1 group
#
# Treatment Effect (Adjusted)
# ---------------------------
#                     Adjusted HR      95% CI            p-value
#   IO vs Chemo          0.50        (0.40 – 0.63)      4.26e-09
#
# Interpretation
# --------------
# - After adjusting for age, sex, and PD-L1 status,
#   IO treatment remained significantly associated with
#   improved overall survival.
#
# - IO was associated with ~50% lower hazard of death
#   compared with Chemo.
#
# Additional Covariates
# - Age, sex, and PD-L1 subgroup variables were not
#   independently significant predictors in the adjusted model.

# Model Performance
# - Concordance Index (C-index): 0.599

# Global Model Tests
# - Likelihood Ratio Test : 49.17 (p = 7e-09)
# - Wald Test             : 50.28 (p = 4e-09)
# - Score/Log-rank Test   : 52.17 (p = 2e-09)
#
# Overall, multivariable model results strongly support
# treatment arm as an independent predictor of survival.
# =============================================================================

# Nicely formatted HR table
hr_table <- data.frame(
  covariate   = names(exp(coef(cox_adj))),
  HR          = round(exp(coef(cox_adj)), 3),
  CI_lower    = round(exp(confint(cox_adj))[, 1], 3),
  CI_upper    = round(exp(confint(cox_adj))[, 2], 3),
  p_value     = round(coef(summary(cox_adj))[, 5], 4)
)
rownames(hr_table) <- NULL
cat("\nHR Table (Adjusted Cox):\n")
print(hr_table)

# =============================================================================
# ADJUSTED COX MODEL — HAZARD RATIO SUMMARY
# =============================================================================
# Covariate                    HR        95% CI              p-value
# ------------------------------------------------------------------
# treatment_armIO             0.501    (0.398 – 0.631)      <0.001
# age_at_index                0.988    (0.972 – 1.003)       0.125
# sexMale                     1.072    (0.871 – 1.319)       0.513
# pdl1_groupPDL1_LOW          1.078    (0.789 – 1.473)       0.636
# pdl1_groupPDL1_HIGH         0.943    (0.670 – 1.327)       0.737
# pdl1_groupPDL1_UNKNOWN      1.148    (0.826 – 1.597)       0.411
#
# Interpretation
# --------------
# - IO treatment remained the only statistically significant
#   predictor of improved overall survival after adjustment.
#
# - IO was associated with ~50% lower hazard of death
#   compared with Chemo.
#
# - Age, sex, and PD-L1 subgroup variables were not
#   independently significant in the adjusted model.

# =============================================================================

# =============================================================================
# STEP 2.7: PROPORTIONAL HAZARDS ASSUMPTION CHECK
# =============================================================================
# Cox model ASSUMES: the HR between groups is CONSTANT over time.
# If this is violated, the HR is a weighted average (not very meaningful).
#
# How to test:
#   Schoenfeld residuals: should show NO trend over time (random scatter around 0)
#   cox.zph() returns: rho (correlation with time) and p-value
#   p < 0.05 = PH assumption violated for that variable
#
# What to do if violated?
#   Time-varying coefficients, restricted mean survival time (RMST), or
#   stratified Cox model.
ph_test <- cox.zph(cox_adj)

cat("\n============================================================\n")
cat("PROPORTIONAL HAZARDS ASSUMPTION TEST (Schoenfeld Residuals)\n")
cat("  p < 0.05 = PH assumption VIOLATED for that variable\n")
cat("============================================================\n")
print(ph_test)

# Visual check — Schoenfeld residual plots
p_ph <- ggcoxzph(ph_test)
print(p_ph)

# =============================================================================
# STEP 2.8: ADVERSE EVENT ANALYSIS
# =============================================================================
# Clinical question: Do IO and Chemo patients have DIFFERENT AE profiles?
# Expected: IO -> immune-related AEs (colitis, pneumonitis, rash)
#           Chemo -> toxicity AEs (neutropenia, nausea, alopecia)
# We compute:
#   (1) Overall AE incidence rate by arm
#   (2) AE term frequency by arm (to show drug-class specificity)
#   (3) Severity distribution

# Build AE dataset: restrict to post-index (treatment-emergent) AEs only
ae_cohort <- adverse_events %>%
  inner_join(
    cohort %>% select(patient_id, treatment_arm, index_date, os_days),
    by = "patient_id"
  ) %>%
  filter(ae_date >= index_date)   # treatment-emergent window only

# -- 2.8a: Overall incidence --------------------------------------------------
# Step 1: one row per patient — total AE count + severe flag
ae_per_patient <- ae_cohort %>%
  group_by(patient_id) %>%
  summarise(
    n_ae       = n(),
    had_severe = as.integer(any(tolower(severity) == "severe")),
    .groups    = "drop"
  )

# Step 2: join to cohort, then summarise by arm
ae_incidence <- cohort %>%
  left_join(ae_per_patient, by = "patient_id") %>%
  mutate(
    had_ae     = as.integer(!is.na(n_ae)),  # 1 = had ≥1 treatment-emergent AE
    had_severe = coalesce(had_severe, 0L)   # 0 = no AE record
  ) %>%
  group_by(treatment_arm) %>%
  summarise(
    n_patients       = n(),
    n_with_ae        = sum(had_ae),
    pct_with_ae      = round(100 * mean(had_ae), 1),
    n_with_severe_ae = sum(had_severe),
    pct_severe_ae    = round(100 * mean(had_severe), 1),
    .groups = "drop"
  )

cat("\n============================================================\n")
cat("AE INCIDENCE BY TREATMENT ARM\n")
cat("============================================================\n")
print(ae_incidence)

# -- 2.8b: Top AE terms by arm ------------------------------------------------
ae_by_term <- ae_cohort %>%
  group_by(treatment_arm, ae_term) %>%
  summarise(
    n_events   = n(),
    n_patients = n_distinct(patient_id),
    .groups    = "drop"
  ) %>%
  arrange(treatment_arm, desc(n_patients))

cat("\nTop 5 AE Terms by Arm:\n")
print(ae_by_term %>% group_by(treatment_arm) %>% slice_head(n = 5))

# -- 2.8c: Severity breakdown --------------------------------------------------
ae_severity <- ae_cohort %>%
  count(treatment_arm, severity) %>%
  group_by(treatment_arm) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup() %>%
  arrange(treatment_arm, desc(pct))

cat("\nAE Severity Distribution:\n")
print(ae_severity)

# -- 2.8d: Cumulative incidence of first AE (time-to-first-AE) ----------------
# Treats AE as a time-to-event outcome.
# Patients who never had an AE are censored at os_days.
ae_tte <- cohort %>%
  left_join(
    ae_cohort %>%
      group_by(patient_id) %>%
      arrange(ae_date) %>%
      slice(1) %>%
      ungroup() %>%
      mutate(ae_days = as.integer(difftime(ae_date, index_date, units = "days"))) %>%
      select(patient_id, ae_days),
    by = "patient_id"
  ) %>%
  mutate(
    ae_event = as.integer(!is.na(ae_days)),
    ae_time  = coalesce(ae_days, os_days)
  ) %>%
  filter(ae_time > 0)

km_ae <- survfit(Surv(ae_time, ae_event) ~ treatment_arm, data = ae_tte)

p_ae_km <- ggsurvplot(
  fit              = km_ae,
  data             = ae_tte,
  fun              = "event",
  palette          = c("firebrick", "steelblue"),
  legend.labs      = c("Docetaxel (Chemo)", "Pembrolizumab (IO)"),
  xlab             = "Days from Treatment Start",
  ylab             = "Cumulative Incidence of First AE",
  title            = "Time to First Adverse Event by Treatment Arm",
  risk.table       = TRUE,
  risk.table.col   = "strata",
  risk.table.y.text = FALSE,
  conf.int         = TRUE,
  ggtheme          = theme_classic(),
  fontsize         = 4,
  tables.height    = 0.28
)

print(p_ae_km)

# =============================================================================
# AE TIME-TO-EVENT INTERPRETATION
# =============================================================================
#
# Both treatment arms accumulated adverse events rapidly within the
# first ~100 days, consistent with an acute toxicity window where
# treatment-related effects are strongest.
#
# After ~300 days, both curves plateaued with minimal new AE events,
# suggesting that long-term survivors either tolerated therapy well
# or had already discontinued treatment.
#
# The Chemo arm plateaued at a higher cumulative AE incidence (~67%)
# compared with the IO arm (~60%). Curve separation emerged early
# (~30–50 days) and persisted throughout follow-up, indicating a
# consistently higher overall AE burden in the Chemo cohort rather
# than simply a difference in AE timing.
#
# =============================================================================

# =============================================================================
# STEP 2.9: RESULTS SUMMARY (for Phase 2 report / medical affairs hand-off)
# =============================================================================

cat("\n")
cat("============================================================\n")
cat("PHASE 2 RESULTS SUMMARY\n")
cat("============================================================\n")

# Median OS
med_os <- summary(km_overall)$table[, "median"]
cat(sprintf("Median OS — IO    : %.0f days (%.1f months)\n",
            med_os["treatment_arm=IO"],    med_os["treatment_arm=IO"] / 30.4))
cat(sprintf("Median OS — Chemo : %.0f days (%.1f months)\n",
            med_os["treatment_arm=Chemo"], med_os["treatment_arm=Chemo"] / 30.4))

# Unadjusted HR
hr_unadj    <- exp(coef(cox_unadj)["treatment_armIO"])
ci_unadj    <- exp(confint(cox_unadj)["treatment_armIO", ])
cat(sprintf("Unadjusted HR (IO vs Chemo): %.3f [95%% CI: %.3f – %.3f]\n",
            hr_unadj, ci_unadj[1], ci_unadj[2]))

# Adjusted HR
hr_adj_val  <- exp(coef(cox_adj)["treatment_armIO"])
ci_adj_val  <- exp(confint(cox_adj)["treatment_armIO", ])
cat(sprintf("Adjusted HR   (IO vs Chemo): %.3f [95%% CI: %.3f – %.3f]\n",
            hr_adj_val, ci_adj_val[1], ci_adj_val[2]))

cat(sprintf("Log-rank p-value           : %.4f\n", p_val_lr))
cat(sprintf("AE rate — IO               : %.1f%%\n",
            100 * mean(ae_tte$ae_event[ae_tte$treatment_arm == "IO"])))
cat(sprintf("AE rate — Chemo            : %.1f%%\n",
            100 * mean(ae_tte$ae_event[ae_tte$treatment_arm == "Chemo"])))

# =============================================================================
# PHASE-2 RESULTS SUMMARY
# =============================================================================
# Overall Survival
# ----------------
# Median OS:
# - IO    : 529 days (17.4 months)
# - Chemo : 257 days (8.5 months)
#
# Survival Benefit
# ----------------
# Unadjusted HR (IO vs Chemo): 0.491 (95% CI: 0.399–0.604)
# Adjusted HR   (IO vs Chemo): 0.501 (95% CI: 0.398–0.631)
# Log-rank p-value           : <0.0001
#
# Interpretation:
# - IO treatment was associated with ~50% lower hazard of death
#   compared with Chemo, both before and after adjustment.
# - Median survival in the IO cohort was approximately double
#   that observed in the Chemo cohort.
#
# Safety Summary
# --------------
# AE rate:
# - IO    : 58.0%
# - Chemo : 65.0%
#
# Interpretation:
# Chemo demonstrated a consistently higher adverse event burden,
# while IO showed improved survival with comparatively lower treatment-emergent toxicity.
# =============================================================================

cat("============================================================\n")
cat("=> Proceed to Phase 3 (Phase_II_Weighted_Survival_Analysis.R)\n")
cat("   for IPTW-adjusted causal estimates\n")
cat("============================================================\n")

