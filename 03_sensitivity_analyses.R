# Alternative inference and individual-animal influence analyses.
# REML within-between decomposition uses recalculated paired-observation means.
fit_lmm <- function(d, interaction = FALSE) {
  f <- if (interaction) Outcome ~ Grip_within * Sex + Grip_mean + Age * Sex + (1 | MouseID) else
    Outcome ~ Grip_within + Grip_mean + Age * Sex + (1 | MouseID)
  lmerTest::lmer(f, data = d, REML = TRUE, na.action = na.fail)
}
extract_KR <- function(model, term) {
  co <- summary(model, ddf = "Kenward-Roger")$coefficients[term, ]
  est <- unname(co["Estimate"]); se <- unname(co["Std. Error"]); df <- unname(co["df"])
  data.frame(Estimate = est, SE = se, DF = df,
             Lower_CI = est - qt(.975, df) * se, Upper_CI = est + qt(.975, df) * se,
             t_value = unname(co["t value"]), P_value = unname(co["Pr(>|t|)"]),
             Singular = lme4::isSingular(model))
}
check_lmm <- function(models, model_type) {
  do.call(rbind, lapply(names(models), function(nm) {
    m <- models[[nm]]
    vc <- as.data.frame(lme4::VarCorr(m))
    msg <- m@optinfo$conv$lme4$messages
    opt <- m@optinfo$conv$opt
    data.frame(Dataset = nm, Model = model_type, Observations = nobs(m),
               Mice = length(unique(model.frame(m)$MouseID)), Singular = lme4::isSingular(m),
               Random_intercept_variance = vc$vcov[vc$grp == "MouseID"], Residual_variance = sigma(m)^2,
               Optimiser_code = if (length(opt)) paste(opt, collapse = "; ") else NA_character_,
               Convergence_message = if (length(msg)) paste(msg, collapse = "; ") else "None")
  }))
}

extract_CR2 <- function(model, term) {
  cluster <- model.frame(model)$MouseID
  V <- clubSandwich::vcovCR(model, cluster = cluster, type = "CR2")
  tests <- as.data.frame(clubSandwich::coef_test(model, vcov = V, test = "Satterthwaite"))
  i <- match(term, rownames(tests))
  if (is.na(i) && "Coef" %in% names(tests)) i <- match(term, as.character(tests$Coef))
  stopifnot(!is.na(i))
  est <- tests$beta[i]; se <- tests$SE[i]; df <- tests$df_Satt[i]
  stopifnot(isTRUE(all.equal(est, unname(coef(model)[term]), tolerance = 1e-8)))
  data.frame(Estimate = est, SE = se, DF = df,
             Lower_CI = est - qt(.975, df) * se, Upper_CI = est + qt(.975, df) * se,
             t_value = tests$tstat[i], P_value = tests$p_Satt[i])
}

combine_sensitivity <- function(fe, lmm, cr2) {
  fe$Singular <- FALSE; cr2$Singular <- FALSE
  out <- rbind(cbind(Method = "Fixed effects", fe),
               cbind(Method = "Mixed effects", lmm[names(fe)]),
               cbind(Method = "CR2-adjusted", cr2[names(fe)]))
  rownames(out) <- NULL
  out
}

# Refit each model after excluding all observations of one mouse.
run_LOMO <- function(model, term) {
  d <- model.frame(model)
  full <- unname(coef(model)[term])
  do.call(rbind, lapply(sort(unique(as.character(d$MouseID))), function(mouse) {
    sub <- droplevels(d[d$MouseID != mouse, , drop = FALSE])
    fit <- lm(formula(model), data = sub, na.action = na.fail)
    stopifnot(fit$rank == ncol(model.matrix(fit)), is.finite(coef(fit)[term]))
    res <- extract_fe(fit, term)
    cbind(data.frame(Excluded_mouse = mouse, Observations = nobs(fit),
                     Mice = nlevels(sub$MouseID), Full_beta = full,
                     Beta_change = res$Estimate - full, Absolute_change = abs(res$Estimate - full),
                     Sign_reversal = sign(res$Estimate) != sign(full)), res)
  }))
}
summarise_LOMO <- function(results) {
  do.call(rbind, lapply(unique(results$Dataset), function(nm) {
    d <- results[results$Dataset == nm, ]
    data.frame(Dataset = nm, Refits = nrow(d), Full_beta = d$Full_beta[1],
               Minimum_beta = min(d$Estimate), Maximum_beta = max(d$Estimate), Median_beta = median(d$Estimate),
               Maximum_absolute_change = max(d$Absolute_change),
               Most_influential_mouse = d$Excluded_mouse[which.max(d$Absolute_change)],
               Sign_reversals = sum(d$Sign_reversal), Minimum_P = min(d$P_value), Maximum_P = max(d$P_value))
  }))
}
collect_LOMO <- function(models, term) {
  do.call(rbind, lapply(names(models), function(nm) cbind(Dataset = nm, run_LOMO(models[[nm]], term))))
}

run_sensitivity <- function() {
  LMM_common_models <- lapply(datasets, fit_lmm)
  LMM_interaction_models <- lapply(datasets, fit_lmm, interaction = TRUE)
  diagnostics <- rbind(check_lmm(LMM_common_models, "Common slope"), check_lmm(LMM_interaction_models, "Sex interaction"))
  write_table(diagnostics, "mixed_effects_diagnostics.csv")
  lmm_common <- collect_results(LMM_common_models, extract_KR, "Grip_within")
  lmm_interaction <- collect_results(LMM_interaction_models, extract_KR, "Grip_within:SexMale")
  cr2_common <- collect_results(FE_common_models, extract_CR2, "Grip_within")
  cr2_interaction <- collect_results(FE_interaction_models, extract_CR2, "Male_grip_within")
  common <- combine_sensitivity(FE_common_results, lmm_common, cr2_common)
  interaction <- combine_sensitivity(FE_interaction_results, lmm_interaction, cr2_interaction)
  write_table(common, "A5_4_common_sensitivity.csv")
  write_table(interaction, "A5_4_interaction_sensitivity.csv")
  list(common = common, interaction = interaction)
}

LOMO_common_results <- collect_LOMO(FE_common_models, "Grip_within")
LOMO_interaction_results <- collect_LOMO(FE_interaction_models, "Male_grip_within")
stopifnot(nrow(LOMO_common_results) == 40L, nrow(LOMO_interaction_results) == 40L)
write_table(LOMO_common_results, "LOMO_common_refits.csv")
write_table(LOMO_interaction_results, "LOMO_interaction_refits.csv")
write_table(summarise_LOMO(LOMO_common_results), "A5_5_common_LOMO_summary.csv")
write_table(summarise_LOMO(LOMO_interaction_results), "A5_5_interaction_LOMO_summary.csv")

sensitivity_results <- run_sensitivity()
