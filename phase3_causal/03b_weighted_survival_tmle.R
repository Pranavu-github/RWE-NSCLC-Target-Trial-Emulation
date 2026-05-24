
# =============================================================================
# Phase III – IPTW Weighted Survival Analysis
# Study : First-line Pembrolizumab vs Docetaxel in Advanced NSCLC
# Input : Phase_3b_weighted_survival_dataset.csv
#         (output of Phase_3a_Propensity_Modeling.ipynb — contains iptw_trimmed)
# Output: Weighted Cox HR, weighted KM curve, interaction by PD-L1 subgroup
# =============================================================================
# -- LIBRARIES -----------------------------------------------------------------
library(survival)    # Surv(), survfit(), cox model
library(survey)      # svydesign(), svycoxph(), svykm() -- design-based inference
library(survminer)   # ggsurvplot() -- publication-quality KM plots
library(dplyr)       # data wrangling

# -- STEP 5.1: LOAD DATA -------------------------------------------------------
# This CSV is exported from Phase_3a_Propensity_Modeling.ipynb
# Key columns needed:
#   observed_time    : follow-up days (survival time)
#   death_event      : 1 = died, 0 = censored
#   treatment_group  : "Pembrolizumab" or "Docetaxel"
#   pdl1_category    : PD-L1 stratum (PDL1_HIGH, PDL1-LOW, PDL1-NEG, PDL1-UNKNOWN)
#   iptw_trimmed     : trimmed IPTW weight from Python notebook (mean ~1, max ~10)

df <- read.csv(
  "C:/Users/PRANAVU.G/Desktop/PORTFOLIO - 2026/GITHUB_REFINED_CLAUDE/phase3_causal/Phase_3b_weighted_survival_dataset.csv"
)

# Quick sanity check -- should see iptw_trimmed column, not iptw_weight
cat("Columns:", paste(names(df), collapse = ", "), "\n")
cat("Rows:", nrow(df), "\n")
cat("Weight summary:\n")
print(summary(df$iptw_trimmed))

View(df)

# WHY iptw_trimmed and not raw IPTW?
#   Extreme weights inflate variance and can destabilise Cox estimates.
#   Trimming at the 1st/99th percentile (done in Python) stabilizes the model
#   while retaining most of the confounding adjustment.
df$weight <- df$iptw_trimmed
summary(df$iptw - df$iptw_trimmed)
sum(df$iptw != df$iptw_trimmed) ## 10 rows actually update by clipping
# Weight diagnostics:
# IPTW and IPTW-trimmed are nearly identical, indicating no extreme weights.
# This suggests good propensity score overlap and stable weighting behavior.

# Binary treatment indicator: 1 = IO (Pembrolizumab), 0 = Chemo (Docetaxel)
cat("\nTreatment arm counts:\n")
print(table(df$treatment_binary))
#   Docetaxel Pembrolizumab 
#    203           295 

# -- STEP 5.2: SURVEY DESIGN OBJECT --------------------------------------------
# svydesign() tells R that each row has a different contribution (weight).
# ids = ~1 assumes independent patient-level observations (no clustering).
# weights = ~weight applies the stabilized IPTW derived from propensity scores.
# Analogy: svydesign() creates the "ballot box" that knows each voter's weight.
design <- svydesign(ids= ~1, weights = ~ weight, data = df)


# -- STEP 5.3: WEIGHTED COX PROPORTIONAL HAZARDS MODEL ------------------------
# svycoxph() = survey-aware Cox model.
# It uses the IPTW weights to create a pseudo-population where IO and Chemo
# patients look similar on measured confounders (age, stage, PD-L1).
#
# Interpretation of HR:
#   HR < 1 => IO reduces the hazard of death (beneficial)
#   HR > 1 => IO increases the hazard of death (harmful)
#   HR = 1 => no difference between arms
# After IPTW, the HR approximates the Average Treatment Effect (ATE)
# in the overall population -- not just in the treated (ATT).

cox_model <- svycoxph(Surv(os_days, os_event) ~ treatment_binary, design = design)
summary(cox_model)

# Extract HR and 95% CI for reporting
hr <- exp(coef(cox_model)["treatment_binary"])
hr_ci <- exp(confint(cox_model)["treatment_binary", ])
cat(sprintf("\nWeighted HR (IO vs Chemo): %.3f [95%% CI: %.3f - %.3f]\n",
            hr, hr_ci[1], hr_ci[2]))

# =============================================================================
# IPTW-Weighted Cox Proportional Hazards Model
# =============================================================================
# The IPTW-weighted Cox model showed significantly improved overall survival
# for Pembrolizumab versus Docetaxel after balancing measured confounders.
#
# HR = 0.51 (95% CI: 0.40–0.64; p < 0.001)
# Interpretation:
# Pembrolizumab was associated with ~49% lower hazard of death compared with
# Docetaxel in the IPTW-adjusted pseudo-population.
#
# Robust standard errors were used via survey-weighted estimation.
# Wald p-value is the primary inferential statistic for svycoxph().
# =============================================================================

# -- STEP 5.4: TREATMENT x PD-L1 INTERACTION -----------------------------------
# Tests whether the IO survival benefit differs by PD-L1 expression level.
# This is called an effect modification analysis / subgroup interaction test.
#
# Why this matters:
#   Pembrolizumab is approved with a PD-L1 >=50% label for 1L monotherapy.
#   If the interaction term is significant, it confirms PD-L1 as a predictive
#   (not just prognostic) biomarker -- a clinically actionable finding.
# We set PDL1_NEG as the reference level so all HRs compare to PD-L1 negative.

df$pdl1_category <- factor(df$pdl1_category, levels = c("PDL1_NEG", "PDL1_LOW", "PDL1_HIGH", "PDL1_UNKNOWN"))

# Rebuild design with updated factor levels
design <- svydesign(ids = ~1, weights = ~weight, data = df)

cox_interaction <- svycoxph(Surv(os_days, os_event) ~ treatment_binary * pdl1_category, design = design)
summary(cox_interaction)

## Results:
# No statistically significant interaction was observed between treatment effect and PD-L1 subgroup status.
# Interaction terms were directionally variable but all confidence intervals
# crossed 1.0 and p-values were non-significant.

# Interpretation:
# The survival benefit of Pembrolizumab appeared broadly consistent across PD-L1 strata within this real-world cohort.
# Limited subgroup sample size may reduce power to detect interaction effects.
# Primary IPTW treatment effect remains the main inferential result.
# =============================================================================

# -- STEP 5.5: WEIGHTED KAPLAN-MEIER (INFERENCE) -------------------------------
# svykm() produces design-based KM curves that correctly propagate IPTW
# uncertainty into the confidence intervals.
# This is the statistically correct estimator for weighted survival curves.

km_fit <- svykm(Surv(os_days, os_event) ~ treatment_binary, design = design)

# Base R plot (quick inference check)
plot(
  km_fit,
  col  = c("firebrick", "steelblue"),
  lty  = 1:2,
  xlab = "Days from Treatment Start",
  ylab = "Survival Probability",
  main = "IPTW-Weighted KM: IO vs Chemo (base R)"
)
legend(
  "bottomleft",
  legend = c("Docetaxel (Chemo)", "Pembrolizumab (IO)"),
  col    = c("firebrick", "steelblue"),
  lty    = 1:2,
  bty    = "n"
)

# -- STEP 5.6: PUBLICATION-QUALITY KM PLOT (ggsurvplot) -----------------------
# survfit() - used here for VISUALISATION ONLY.
# svykm above handles the correct design-based inference.
# ggsurvplot does not accept svykm objects directly, so we feed it a survfit
# object with iptw_trimmed weights for approximate rendering.
#
# NOTE in methods:
#   "KM curves rendered via survfit with IPTW weights for display.
#    Formal inference (HR, CI) is based on svycoxph design-based estimation."

km_viz <- survfit(Surv(os_days, os_event) ~ treatment_binary, 
  data = df,
  weights = df$iptw_trimmed
)

ggsurvplot(
  fit              = km_viz,
  data             = df,
  palette          = c("firebrick", "steelblue"),
  legend.labs      = c("Docetaxel (Chemo)", "Pembrolizumab (IO)"),
  xlab             = "Time from Treatment Start (Days)",
  ylab             = "Overall Survival Probability",
  title            = "IPTW-Weighted KM: Pembrolizumab vs Docetaxel\nAdvanced NSCLC (Real-World Evidence)",
  risk.table       = TRUE,
  conf.int         = TRUE,
  surv.median.line = "hv",
  pval             = TRUE,
  ggtheme          = theme_classic(),
  font.main        = c(11, "bold"),
  tables.height    = 0.28
)

# -- STEP 5.7: PD-L1 SUBGROUP KM PLOTS ----------------------------------------
# Separate KM panels per PD-L1 stratum to visualize the interaction from 5.4.
# Clinical read: IO curve should diverge most from Chemo in PDL1_HIGH panel.

km_pdl1 <- survfit(Surv(os_days, os_event) ~ treatment_binary + pdl1_category,
  data    = df,
  weights = df$iptw_trimmed
)

ggsurvplot(
  fit              = km_pdl1,
  data             = df,
  facet.by         = "pdl1_category",
  palette          = c("firebrick", "steelblue"),
  legend.labs      = c("Chemo", "IO"),
  xlab             = "Days from Treatment Start",
  ylab             = "Survival Probability",
  title            = "Survival by Treatment Arm and PD-L1 Status",
  short.panel.labs = TRUE,
  ggtheme          = theme_bw()
)

# =============================================================================
# STEP 5.8: TMLE — TARGETED MAXIMUM LIKELIHOOD ESTIMATION
# =============================================================================
# TMLE = doubly-robust causal estimator.

# WHY doubly-robust?
#   IPTW relies on a correctly specified PROPENSITY MODEL (g-model).
#   Outcome regression relies on a correctly specified OUTCOME MODEL (Q-model).
#   TMLE combines BOTH — it only fails if BOTH models are mis-specified.
#   "Two chances to be right" — this is the doubly-robust property.
#
# WHAT TMLE estimates here:
#   We define a BINARY outcome: Y_1yr = 1 if patient survived ≥365 days
#   ATE (Average Treatment Effect) = E[Y(IO)] − E[Y(Chemo)]
#     = difference in 12-month survival probability under IO vs Chemo
#     = causal risk difference (RD) for 12-month survival
## "Did IO improve 1-year survival probability vs chemo?"

# ANALOGY:
#   IPTW re-weights the existing patients to look like a balanced trial.
#   TMLE additionally adjusts the outcome model using the propensity score,
#   then "targets" the estimator toward the parameter of interest.
#   TMLE = IPTW + a targeting correction step.
library(tmle)

# -- 5.8a: Define binary 12-month survival outcome ----------------------------
# Y_1yr = 1  if patient survived >= 365 days (regardless of censoring status)
# Y_1yr = 0  if patient died within 365 days (os_event=1 AND os_days < 365)
# Y_1yr = NA if patient was censored before 365 days (unknown outcome — exclude)
#
# WHY exclude censored-before-365?
#   We cannot know if they survived to 12 months. Including them would
#   require additional IPCW (censoring weights) — out of scope here.
#   Sensitivity: check that excluded patients are ~balanced across arms.

df_tmle <- df %>%
  mutate(
    Y_1yr = case_when(
      os_event == 1 & os_days < 365  ~ 0L,   # confirmed death within 12m
      os_days  >= 365                ~ 1L,   # survived at least 12m
      TRUE                           ~ NA_integer_  # censored before 12m
    )
  ) %>%
  filter(!is.na(Y_1yr))

cat(sprintf("\nTMLE analysis set: %d patients (%.1f%% of full cohort)\n",
            nrow(df_tmle), 100 * nrow(df_tmle) / nrow(df)))
cat(sprintf("  12m survivors : %d (%.1f%%)\n",
            sum(df_tmle$Y_1yr), 100 * mean(df_tmle$Y_1yr)))
cat(sprintf("  12m deaths    : %d (%.1f%%)\n",
            sum(df_tmle$Y_1yr == 0), 100 * mean(df_tmle$Y_1yr == 0)))

# Results:
# Full TMLE cohort retained: N = 498 patients (100% retained)

# Interpretation:
#   No patients were excluded due to censoring before 12 months.
#   This simplifies interpretation because all patients had known 1-year status.
#
# 12-month survival outcome:
#   Survivors at 12 months : 260 (52.2%)
#   Deaths within 12 months: 238 (47.8%)
#
# Interpretation:
#   Outcome distribution is reasonably balanced (~50/50),
#   which is statistically favorable for binary causal modeling.
  
# -- 5.8b: Prepare TMLE inputs ------------------------------------------------
# Y = outcome vector (binary: 0/1)
# A = treatment vector (binary: 1=IO, 0=Chemo)
# W = covariate matrix (confounders — same as PS model)
# IMPORTANT: W must be a numeric matrix — factors need to be dummy-coded

# Create dummy variables for categorical covariates
W_matrix <- df_tmle %>%
  mutate(
    sex_male      = as.integer(sex == "Male"),
    pdl1_high     = as.integer(pdl1_category == "PDL1_HIGH"),
    pdl1_low      = as.integer(pdl1_category == "PDL1_LOW"),
    pdl1_neg      = as.integer(pdl1_category == "PDL1_NEG"),
    # PDL1_UNKNOWN is the reference (dropped to avoid collinearity)
    stage_iiib = as.integer(stage == "IIIB"),
    stage_iva  = as.integer(stage == "IVA"),
    stage_ivb  = as.integer(stage == "IVB")
  ) %>%
  select(age, sex_male, pdl1_high, pdl1_low, pdl1_neg,stage_iiib, stage_iva,stage_ivb) %>%
  as.data.frame()

Y_vec <- df_tmle$Y_1yr
A_vec <- df_tmle$treatment_binary

cat("\nTMLE input dimensions:\n")
cat(sprintf("  Y (outcome):  %d obs, mean = %.3f\n", length(Y_vec), mean(Y_vec)))
cat(sprintf("  A (treatment):%d obs, mean = %.3f (prop IO)\n", length(A_vec), mean(A_vec)))
cat(sprintf("  W (covariates): %d x %d\n", nrow(W_matrix), ncol(W_matrix)))

# TMLE inputs:
# Y (outcome):498 observations ; A (treatment):498 observations ; W (covariates):498 x 8 matrix
# Covariates included:
#   - age, sex, PD-L1 categories, stage categories
# Treatment prevalence: IO proportion = 59.2%
# Interpretation: Adequate treatment variability exists for causal estimation.
# =============================================================================

# -- 5.8c: Run TMLE -----------------------------------------------------------
# Q.SL.library = outcome model (Super-learner or single GLM)
# g.SL.library = propensity model (treatment model)
# Using simple GLM for both (interpretable + reproducible)
# In production: SuperLearner with ensemble ("SL.glm", "SL.randomForest", etc.)

set.seed(42)   # reproducibility

tmle_result <- tmle(
  Y          = Y_vec,
  A          = A_vec,
  W          = W_matrix,
  family     = "binomial",           # binary outcome
  Q.SL.library = c("SL.glm"),       # outcome model: logistic regression
  g.SL.library = c("SL.glm")        # propensity model: logistic regression
)

cat("\n============================================================\n")
cat("TMLE RESULT — 12-Month Survival: IO vs Chemo\n")
cat("============================================================\n")
# "How much did IO improve 1-year survival probability?"
summary(tmle_result)

table(A_vec)
table(Y_vec)

# Extract key estimates
ate_rd  <- tmle_result$estimates$ATE$psi        # risk difference
ate_ci  <- tmle_result$estimates$ATE$CI         # 95% CI
ate_p   <- tmle_result$estimates$ATE$pvalue     # p-value
rr      <- tmle_result$estimates$RR$psi         # risk ratio
or      <- tmle_result$estimates$OR$psi         # odds ratio

e1      <- tmle_result$estimates$EY1$psi        # E[Y(1)] = P(survive 12m | IO)
e0      <- tmle_result$estimates$EY0$psi        # E[Y(0)] = P(survive 12m | Chemo)

cat(sprintf("\nP(12m survival | IO)    = %.3f (%.1f%%)\n", e1, 100 * e1))
cat(sprintf("P(12m survival | Chemo) = %.3f (%.1f%%)\n", e0, 100 * e0))
cat(sprintf("\nATE (Risk Difference)   = %.3f [95%% CI: %.3f, %.3f]  p=%.4f\n",
            ate_rd, ate_ci[1], ate_ci[2], ate_p))
cat(sprintf("Risk Ratio (IO/Chemo)   = %.3f\n", rr))
cat(sprintf("Odds Ratio (IO/Chemo)   = %.3f\n", or))

cat("\nInterpretation:\n")
if (ate_rd > 0 & ate_p < 0.05) {
  cat(sprintf("  IO increased 12-month survival probability by %.1f percentage points\n",
              100 * ate_rd))
  cat("  This estimate is statistically significant (p < 0.05)\n")
  cat("  TMLE accounts for both treatment selection and outcome model uncertainty\n")
} else {
  cat("  No statistically significant difference in 12-month survival (p >= 0.05)\n")
}

cat("\n  Comparison of causal estimates:\n")
cat("  ┌──────────────────────────────┬──────────┐\n")
cat(sprintf("  │ Method                       │   HR/RD  │\n"))
cat("  ├──────────────────────────────┼──────────┤\n")
cat(sprintf("  │ IPTW Cox (Phase 3)           │ HR=%.3f │\n",
            exp(coef(cox_model)["treatment_binary"])))
cat(sprintf("  │ TMLE (12m RD)                │ RD=%.3f │\n", ate_rd))
cat("  └──────────────────────────────┴──────────┘\n")
cat("  Consistent direction = robust causal signal\n")

# =============================================================================
# TMLE RESULTS — 12-Month Survival
# =============================================================================
# TMLE estimated the causal effect of first-line Pembrolizumab vs Docetaxel
# on 12-month overall survival using a doubly-robust framework.
#
# Estimated 12-month survival probability:
#   IO (Pembrolizumab) : 62.0% Vs Chemo (Docetaxel)  : 36.7%

# Absolute Risk Difference (ATE):
#   RD = +25.2%
#   95% CI: 14.8% to 35.6%
#   p < 0.001
# Interpretation:
#   Pembrolizumab increased 12-month survival probability by ~25%
#   points compared with Docetaxel after adjustment for measured confounders.
#
# Relative measures:
#   Risk Ratio  = 1.69 ; Patients receiving IO were ~1.7x more likely
#   Odds Ratio  = 2.80 ; Odds of surviving 12 months were ~2.8-fold higher under IO.

# Consistency with primary IPTW Cox model: IPTW Cox HR = 0.506
# Interpretation:
#   Both TMLE and weighted Cox modeling showed a clinically meaningful
#   survival benefit favoring Pembrolizumab, supporting robustness of the
#   causal inference across modeling strategies.
# =============================================================================

# =============================================================================
# STEP 5.9: SENSITIVITY ANALYSES
# =============================================================================
# Sensitivity analyses test whether the primary finding holds under different
# assumptions. In regulatory submissions, at least 2-3 are required.
# We implement:
#   SA1 — E-value (unmeasured confounding threshold)
#   SA2 — Per-protocol analysis (restrict to patients who stayed on treatment)
#   SA3 — Alternate Propensity Score Model (XGBoost)

cat("\n============================================================\n")
cat("SENSITIVITY ANALYSES\n")
cat("============================================================\n")

# ── SA1: E-VALUE ──────────────────────────────────────────────────────────────
# The E-value answers: "How strong would an UNMEASURED confounder need to be
# to fully explain away the observed treatment effect?"
#
# Formula (VanderWeele & Ding, 2017) for HR > 1:
#   E-value = HR + sqrt(HR * (HR - 1))
# For HR < 1, flip: use 1/HR first, then apply formula.
#
# High E-value = result is robust to unmeasured confounding.
# Low E-value = small unmeasured confounder could explain the result.
#
# Compute for the primary IPTW Cox HR
hr_primary <- exp(coef(cox_model)["treatment_binary"])
hr_ci_low  <- exp(confint(cox_model)["treatment_binary", 1])

# If HR < 1 (IO beneficial): flip for formula
hr_for_evalue    <- if (hr_primary < 1) 1 / hr_primary    else hr_primary
hr_ci_for_evalue <- if (hr_primary < 1) 1 / hr_ci_low     else
                    exp(confint(cox_model)["treatment_binary", 2])

evalue_point <- hr_for_evalue + sqrt(hr_for_evalue * (hr_for_evalue - 1))
evalue_ci    <- hr_ci_for_evalue + sqrt(hr_ci_for_evalue * (hr_ci_for_evalue - 1))

cat("\nSA1 — E-Value (Unmeasured Confounding Threshold)\n")
cat("  Primary IPTW HR (IO vs Chemo): ", round(hr_primary, 3), "\n")
cat(sprintf("  E-value (point estimate)  : %.3f\n", evalue_point))
cat(sprintf("  E-value (CI bound)        : %.3f\n", evalue_ci))
cat("\n  Interpretation:\n")
cat(sprintf("  An unmeasured confounder would need to be associated with BOTH\n"))
cat(sprintf("  treatment AND outcome by a factor of at least %.1f (on the RR scale)\n",
            evalue_point))
cat(sprintf("  to fully explain away the observed HR of %.3f.\n", hr_primary))
cat("  The CI-bound E-value is the more conservative and commonly reported figure.\n")

# ── SA2: PER-PROTOCOL ANALYSIS ─────────────────────────────────────────────────
# The primary analysis is INTENTION-TO-TREAT (ITT):
#   All patients analysed in the arm they started in, regardless of what
#   happened next (switching, discontinuation, etc.).
#
# Per-protocol restricts to patients who COMPLETED a minimum treatment course.
# This tests: "Is the effect seen in patients who actually received adequate therapy?"
# Use threshold: ≥90 days on first-line treatment.
#
# Note: per-protocol can introduce selection bias (healthier patients may stay on longer)
# — which is why it's a SENSITIVITY analysis, not the primary.

# IPTW weights estimated from the full cohort were retained for consistency with the primary analysis.
# Re-estimation within the PP cohort may be considered in formal analyses.

df_pp <- df %>%
  filter(tx_duration_days >= 90)

cat(sprintf("\nSA2 — Per-Protocol Analysis (tx duration >= 90 days)\n"))
cat(sprintf("  Full cohort : %d patients\n", nrow(df)))
cat(sprintf("  PP cohort   : %d patients (%.1f%%)\n",
            nrow(df_pp), 100 * nrow(df_pp) / nrow(df)))
cat(sprintf("  IO retained : %d | Chemo retained: %d\n",
            sum(df_pp$treatment_binary == 1),
            sum(df_pp$treatment_binary == 0)))

# Per-protocol weighted Cox
design_pp <- svydesign(ids = ~1, weights = ~iptw_trimmed, data = df_pp)
cox_pp    <- svycoxph(
  Surv(os_days, os_event) ~ treatment_binary,
  design = design_pp
)

hr_pp    <- exp(coef(cox_pp)["treatment_binary"])
ci_pp    <- exp(confint(cox_pp)["treatment_binary", ])
cat(sprintf("  Per-Protocol HR (IO vs Chemo): %.3f [95%% CI: %.3f – %.3f]\n",
            hr_pp, ci_pp[1], ci_pp[2]))
cat(sprintf("  Primary ITT  HR (IO vs Chemo): %.3f\n", hr_primary))
if (sign(log(hr_pp)) == sign(log(hr_primary))) {
  cat("  => Consistent direction — result is robust to minimum-treatment restriction\n")
} else {
  cat("  => Direction changed — investigate informative censoring / selection bias\n")
}

# ── SA3 — Alternate Propensity Score Model (XGBoost) ─────────────────────────────
# Primary analysis used logistic regression PS weights.
# This sensitivity uses the XGBoost PS (ps_xgb column) to derive alternate IPTW.
# If the HR is consistent across both PS models, the result is robust to
# propensity model specification — a key check reviewers ask about.

if ("ps_xgb" %in% names(df)) 
{
  p_treat_sa <- mean(df$treatment_binary)
  df$iptw_xgb_raw <- ifelse(
    df$treatment_binary == 1,
    p_treat_sa         / df$ps_xgb,
    (1 - p_treat_sa)   / (1 - df$ps_xgb)
  )
  # Trim at 1st/99th percentile
  lo <- quantile(df$iptw_xgb_raw, 0.01)
  hi <- quantile(df$iptw_xgb_raw, 0.99)
  df$iptw_xgb_trimmed <- pmin(pmax(df$iptw_xgb_raw, lo), hi)

  design_xgb <- svydesign(ids = ~1, weights = ~iptw_xgb_trimmed, data = df)
  cox_xgb    <- svycoxph(
    Surv(os_days, os_event) ~ treatment_binary,
    design = design_xgb
  )

  hr_xgb <- exp(coef(cox_xgb)["treatment_binary"])
  ci_xgb <- exp(confint(cox_xgb)["treatment_binary", ])

  cat(sprintf("\nSA3 — Alternate PS Model (XGBoost-derived IPTW)\n"))
  
  cat(sprintf("  XGBoost IPTW HR : %.3f [95%% CI: %.3f - %.3f]\n",
              hr_xgb, ci_xgb[1], ci_xgb[2]))
  
  cat(sprintf("  Logistic IPTW HR: %.3f (primary)\n", hr_primary))
  
  if (abs(log(hr_xgb) - log(hr_primary)) < 0.10) {
    cat("  => Results consistent across PS models (difference < 10% on log scale)\n")
  } else {
    cat("  => Non-trivial difference — PS model choice influences estimate\n")
    cat("     Consider ensemble/doubly-robust approach (TMLE already implemented)\n")
  }
}

# =============================================================================
# SENSITIVITY SUMMARY TABLE
# =============================================================================
  
cat("FULL CAUSAL ANALYSIS RESULTS SUMMARY\n")
cat("============================================================\n")
cat("Outcome: Overall Survival (time-to-death from index date)\n")
cat("Comparator: Docetaxel (Chemo) = reference\n")
cat("Estimand: Average Treatment Effect (ATE)\n\n")

# Unadjusted Cox model
cox_unadj <- coxph( Surv(os_days, os_event) ~ treatment_binary, data = df)

# Adjusted Cox model
cox_adj <- coxph( Surv(os_days, os_event) ~ treatment_binary + age + sex + pdl1_category,data = df)

hr_unadj <- exp(coef(cox_unadj)["treatment_binary"])
hr_adj <- exp(coef(cox_adj)["treatment_binary"])

results_summary <- data.frame(
  Analysis      = c("Phase 2: Unadjusted Cox",
                    "Phase 2: Adjusted Cox (age+sex+PD-L1)",
                    "Phase 3: IPTW Cox (primary)",
                    "Phase 3: TMLE (12m RD)",
                    "SA2: Per-Protocol (>=90d)",
                    "SA3: XGBoost IPTW"),
  Estimate      = c("HR", "HR", "HR", "RD", "HR", "HR"),
  Value = c(
    round(hr_unadj, 3),
    round(hr_adj, 3),
    round(hr_primary, 3),
    round(ate_rd, 3),
    round(hr_pp, 3),
    if (exists("hr_xgb")) round(hr_xgb, 3) else NA
  ))

print(results_summary)
cat("============================================================\n")
cat("Consistent direction across analyses = robust causal evidence\n")
cat("============================================================\n")

hr_pp
hr_primary
## every patient in the synthetic cohort had tx_duration_days ≥ 90 days. 
## So the per-protocol filter removed nobody, making df_pp = df exactly, hence the same HR (0.506).

# Patients removed in PP analysis
sum(df$tx_duration_days < 90)

# =============================================================================
# FULL CAUSAL ANALYSIS — RESULTS SUMMARY
# =============================================================================
# Outcome  : Overall Survival (time-to-death from index date)
# Reference: Docetaxel (Chemo) | Estimand: Average Treatment Effect (ATE)
# -----------------------------------------------------------------------------
#
#  Analysis                          | Estimate |  Value | Interpretation
#  ----------------------------------|----------|--------|--------------------
#  Phase 2: Unadjusted Cox           |    HR    |  0.476 | ~52% lower hazard; IO better even without adjustment
#  Phase 2: Adjusted Cox (age+sex+   |    HR    |  0.479 | Minimal change after adjustment → confounders mild
#           PD-L1)                   |          |        |
#  Phase 3: IPTW Cox (primary)       |    HR    |  0.506 | Causal estimate: ~49% lower hazard under IO
#  Phase 3: TMLE (12-month RD)       |    RD    |  0.252 | IO improved 12m survival by +25.2 percentage points
#  SA2: Per-Protocol (tx >= 90d)     |    HR    |  0.506 | Identical to primary; all patients met threshold*
#  SA3: XGBoost IPTW                 |    HR    |  0.495 | Near-identical to logistic IPTW → PS model robust
#
# -----------------------------------------------------------------------------
# KEY TAKEAWAY:
#   All 6 analyses point in the same direction (HR < 1 / RD > 0).
#   Magnitude is consistent across unadjusted, adjusted, IPTW, and TMLE.
#   Result is robust to PS model choice (logistic vs XGBoost: delta < 0.02).
#   Consistent direction = strong causal signal favoring Pembrolizumab.
#
# * SA2 note: Synthetic data — all patients had tx_duration >= 90d.
#   In real-world data, ~15-20% early discontinuers would be excluded here.
# =============================================================================





