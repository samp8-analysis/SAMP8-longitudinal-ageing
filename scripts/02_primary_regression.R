# Mouse fixed effects, categorical age, sex-specific age trajectories.
# Sex main effect is absorbed by mouse identity. Female is reference sex.
fit_fe <- function(d, log_scale = FALSE, interaction = FALSE) {
  predictor <- if (log_scale) "Log10_grip_within" else "Grip_within"
  modifier <- if (log_scale) "Male_log10_grip_within" else "Male_grip_within"
  f <- reformulate(c("MouseID", "Age", predictor, if (interaction) modifier,
                     "Male_16wk", "Male_25wk", "Male_37wk"), response = "Outcome")
  fit <- lm(f, data = d, na.action = na.fail)
  if (fit$rank != ncol(model.matrix(fit))) stop("Rank-deficient fixed-effects model.")
  fit
}

extract_fe <- function(model, term) {
  co <- coef(summary(model))[term, ]
  df <- df.residual(model)
  crit <- qt(0.975, df)
  data.frame(Estimate = unname(co[1]), SE = unname(co[2]), DF = df,
             Lower_CI = unname(co[1] - crit * co[2]), Upper_CI = unname(co[1] + crit * co[2]),
             t_value = unname(co[3]), P_value = unname(co[4]))
}

collect_results <- function(models, extractor, term, adjust = TRUE) {
  out <- do.call(rbind, lapply(names(models), function(nm) {
    cbind(Dataset = nm, extractor(models[[nm]], term))
  }))
  rownames(out) <- NULL
  if (adjust) out$P_adjusted <- p.adjust(out$P_value, method = "holm")
  out
}

FE_common_models <- lapply(datasets, fit_fe)
FE_interaction_models <- lapply(datasets, fit_fe, interaction = TRUE)
FE_common_results <- collect_results(FE_common_models, extract_fe, "Grip_within")
FE_interaction_results <- collect_results(FE_interaction_models, extract_fe, "Male_grip_within")
write_table(FE_common_results, "A5_1_common_slopes.csv")
write_table(FE_interaction_results, "A5_2_interaction_slopes.csv")

# Sex-specific slopes are linear contrasts of the same interaction model.
extract_sex_slopes <- function(model) {
  b <- coef(model)
  V <- vcov(model)
  df <- df.residual(model)
  terms <- c("Grip_within", "Male_grip_within")
  C <- rbind(Female = c(1, 0), Male = c(1, 1), "Male - female" = c(0, 1))
  est <- as.vector(C %*% b[terms])
  se <- sqrt(diag(C %*% V[terms, terms] %*% t(C)))
  data.frame(Effect = rownames(C), Estimate = est, SE = unname(se), DF = df,
             Lower_CI = est - qt(.975, df) * se, Upper_CI = est + qt(.975, df) * se,
             P_value = 2 * pt(-abs(est/se), df))
}
FE_sex_slopes <- do.call(rbind, lapply(names(FE_interaction_models), function(nm) {
  cbind(Dataset = nm, extract_sex_slopes(FE_interaction_models[[nm]]))
}))
write_table(FE_sex_slopes, "A5_2_sex_specific_slopes.csv")

# Verify the male-specific slope by independent reparameterisation.
sex_validation <- do.call(rbind, lapply(names(datasets), function(nm) {
  d <- datasets[[nm]]
  model <- lm(Outcome ~ MouseID + Age + Grip_within + Female_grip_within +
                Male_16wk + Male_25wk + Male_37wk, data = d, na.action = na.fail)
  actual <- extract_fe(model, "Grip_within")
  expected <- subset(FE_sex_slopes, Dataset == nm & Effect == "Male")
  interaction <- extract_fe(model, "Female_grip_within")
  old <- subset(FE_interaction_results, Dataset == nm)
  data.frame(Dataset = nm, Beta_difference = actual$Estimate - expected$Estimate,
             SE_difference = actual$SE - expected$SE, P_difference = actual$P_value - expected$P_value,
             Interaction_sign_check = interaction$Estimate + old$Estimate)
}))
stopifnot(all(abs(as.matrix(sex_validation[-1])) < 1e-8))
write_table(sex_validation, "sex_slope_validation.csv")

# Compare the reconstructed predictors with those in the original workbook.
# This explicitly tests the invariance of fixed-effects inference to centring offsets.
centring_validation <- do.call(rbind, lapply(names(datasets), function(nm) {
  d <- datasets[[nm]]
  do.call(rbind, lapply(c(FALSE, TRUE), function(log_scale) {
    predictor <- if (log_scale) "Log10_grip_within" else "Grip_within"
    modifier <- if (log_scale) "Male_log10_grip_within" else "Male_grip_within"
    imported <- paste0(predictor, "_imported")
    if (!imported %in% names(d)) return(NULL)
    old <- d
    old[[predictor]] <- d[[imported]]
    old[[modifier]] <- if (paste0(modifier, "_imported") %in% names(d)) d[[paste0(modifier, "_imported")]] else old[[predictor]] * (d$Sex == "Male")
    for (v in c("Male_16wk", "Male_25wk", "Male_37wk")) if (paste0(v, "_imported") %in% names(d)) old[[v]] <- d[[paste0(v, "_imported")]]
    do.call(rbind, lapply(c(FALSE, TRUE), function(interaction) {
      term <- if (interaction) modifier else predictor
      a <- extract_fe(fit_fe(old, log_scale, interaction), term)
      b <- extract_fe(fit_fe(d, log_scale, interaction), term)
      data.frame(Dataset = nm, Scale = if (log_scale) "Log10" else "Original",
                 Model = if (interaction) "Sex interaction" else "Common slope",
                 Imported_beta = a$Estimate, Recomputed_beta = b$Estimate,
                 Beta_difference = b$Estimate - a$Estimate, SE_difference = b$SE - a$SE,
                 P_difference = b$P_value - a$P_value)
    }))
  }))
}))
if (!is.null(centring_validation)) {
  write_table(centring_validation, "centring_model_validation.csv")
  if (any(abs(as.matrix(centring_validation[c("Beta_difference", "SE_difference", "P_difference")])) > 1e-6)) {
    warning("Imported and reconstructed predictors give different inference. Inspect centring_model_validation.csv before using results.")
  }
}

# Log10 predictor sensitivity: same fixed-effects structure, original outcome scale.
# This explicit model-fitting block was added from the dissertation specification.
log_common_models <- lapply(datasets, fit_fe, log_scale = TRUE)
log_interaction_models <- lapply(datasets, fit_fe, log_scale = TRUE, interaction = TRUE)
log_common_results <- collect_results(log_common_models, extract_fe, "Log10_grip_within")
log_interaction_results <- collect_results(log_interaction_models, extract_fe, "Male_log10_grip_within")
write_table(log_common_results, "A5_3_log10_common_slopes.csv")
write_table(log_interaction_results, "A5_3_log10_interactions.csv")
