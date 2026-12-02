# Complementary initial-VA models, fixed specifications; no source files edited.
# Usage: Rscript initial_va_bt6_extension.R input/analysis.csv output_directory
# Same HC3 covariance and t-distribution convention as 00_primary_continuous.R.
# Outcome: retained-eye early (4-8 month) BCVA, logMAR.
options(stringsAsFactors = FALSE, digits = 17, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply analysis.csv and output directory")
input <- normalizePath(args[1], mustWork = TRUE)
outdir <- args[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
expected_md5 <- "1a133a232ddb125ccb482d39ce93a4a0"
stopifnot(unname(tools::md5sum(input)) == expected_md5)
d <- read.csv(input, na.strings = c("", "NA", "NaN"),
              fileEncoding = "UTF-8", stringsAsFactors = FALSE)
stopifnot(nrow(d) == 59L, !anyDuplicated(d$eye_id), !anyNA(d$patient_id))
write_table <- function(x, name) write.csv(x, file.path(outdir, name),
                                         row.names = FALSE, na = "", fileEncoding = "UTF-8")
d$eligible44 <- with(d, !is.na(removed) & removed == 0 &
                    is.finite(initial_logmar) & is.finite(ct6) & is.finite(va6_logmar))
d$eligible40 <- d$eligible44 & !is.na(d$va6_type) & d$va6_type == "chart"
full <- d[d$eligible44, , drop = FALSE]
chart <- d[d$eligible40, , drop = FALSE]
stopifnot(nrow(full) == 44L, nrow(chart) == 40L,
          !anyDuplicated(full$patient_id), all(full$removed == 0),
          sum(full$va6_type != "chart") == nrow(full) - nrow(chart))
formulas <- list(initial_VA = va6_logmar ~ initial_logmar,
                 initial_VA_BT6 = va6_logmar ~ initial_logmar + ct6)

hc3_se <- function(fit) {
  x <- model.matrix(fit)
  bread <- chol2inv(chol(crossprod(x)))
  scaled_residual <- as.numeric(residuals(fit) / (1 - hatvalues(fit)))
  sqrt(diag(bread %*% crossprod(x * scaled_residual) %*% bread))
}
coefs <- function(fit, group, model) {
  est <- coef(fit); df <- df.residual(fit); se <- hc3_se(fit)
  ordinary <- summary(fit)$coefficients; critical <- qt(.975, df)
  data.frame(cohort = group, model = model, term = names(est), estimate = unname(est),
    residual_df = df, hc3_se = unname(se),
    hc3_ci_low = unname(est - critical * se), hc3_ci_high = unname(est + critical * se),
    hc3_p = unname(2 * pt(-abs(est / se), df)),
    ols_se = ordinary[, 2], ols_ci_low = unname(est - critical * ordinary[, 2]),
    ols_ci_high = unname(est + critical * ordinary[, 2]), ols_p = ordinary[, 4])
}
leave_one_child_out <- function(formula, dd) {
  pred <- rep(NA_real_, nrow(dd))
  for (pid in unique(dd$patient_id)) {
    test <- dd$patient_id == pid
    train <- dd[!test, , drop = FALSE]
    fit <- lm(formula, data = train)
    stopifnot(fit$rank == ncol(model.matrix(fit)))
    pred[test] <- as.numeric(predict(fit, newdata = dd[test, , drop = FALSE]))
  }
  stopifnot(all(is.finite(pred)))
  # Predictions remain untruncated, including any predictions below zero,
  # matching the original OTS analysis. The held-out child is never in training.
  pred
}

metrics_all <- coefficients_all <- predictions_all <- increments_all <- list()
for (group in c("all_matched_44", "outcome_chart_only_40")) {
  dd <- if (group == "all_matched_44") full else chart
  fits <- lapply(formulas, lm, data = dd)
  pred <- lapply(formulas, leave_one_child_out, dd = dd)
  y <- dd$va6_logmar
  metric <- do.call(rbind, lapply(names(fits), function(label) {
    fit <- fits[[label]]; error <- pred[[label]] - y
    data.frame(cohort = group, model = label, eyes = nrow(dd),
      children = length(unique(dd$patient_id)), cv_folds = length(unique(dd$patient_id)),
      r2 = summary(fit)$r.squared, adjusted_r2 = summary(fit)$adj.r.squared,
      apparent_rmse = sqrt(mean(residuals(fit)^2)), apparent_mae = mean(abs(residuals(fit))),
      cv_rmse = sqrt(mean(error^2)), cv_mae = mean(abs(error)),
      cv_r2 = 1 - sum(error^2) / sum((y - mean(y))^2),
      cv_predictions_below_zero = sum(pred[[label]] < 0),
      cv_predictions_above_three = sum(pred[[label]] > 3))
  }))
  coef_tab <- do.call(rbind, lapply(names(fits), function(label) coefs(fits[[label]], group, label)))
  prediction <- data.frame(cohort = group,
    dd[, c("eye_id", "patient_id", "initial_raw", "initial_logmar", "initial_va_type",
           "ct6", "va6_raw", "va6_logmar", "va6_type")],
    prediction_initial_VA = pred$initial_VA,
    prediction_initial_VA_BT6 = pred$initial_VA_BT6,
    error_initial_VA = pred$initial_VA - y,
    error_initial_VA_BT6 = pred$initial_VA_BT6 - y,
    squared_error_reduction = (pred$initial_VA - y)^2 - (pred$initial_VA_BT6 - y)^2,
    absolute_error_reduction = abs(pred$initial_VA - y) - abs(pred$initial_VA_BT6 - y))
  increment <- data.frame(cohort = group,
    r2_change = diff(metric$r2), adjusted_r2_change = diff(metric$adjusted_r2),
    cv_rmse_change = diff(metric$cv_rmse), cv_mae_change = diff(metric$cv_mae),
    cv_rmse_relative_reduction_percent = 100 * (1 - metric$cv_rmse[2] / metric$cv_rmse[1]),
    cv_mae_relative_reduction_percent = 100 * (1 - metric$cv_mae[2] / metric$cv_mae[1]),
    cv_sse_reduction = sum(prediction$squared_error_reduction),
    cv_sae_reduction = sum(prediction$absolute_error_reduction))
  metrics_all[[group]] <- metric; coefficients_all[[group]] <- coef_tab
  predictions_all[[group]] <- prediction; increments_all[[group]] <- increment
}
metrics <- do.call(rbind, metrics_all); coefficients <- do.call(rbind, coefficients_all)
predictions <- do.call(rbind, predictions_all); increments <- do.call(rbind, increments_all)

# Exact reproduction of the previously reported apparent model statistics.
old_metrics <- read.csv(file.path(dirname(dirname(input)), "results", "secondary", "linear_model_comparison.csv"))
old_coef <- read.csv(file.path(dirname(dirname(input)), "results", "secondary", "linear_extended_coefficients.csv"))
stopifnot(max(abs(metrics_all[[1]]$r2 - old_metrics$r_squared)) < 1e-12,
  abs(coef(lm(formulas$initial_VA_BT6, full))["ct6"] - old_coef$estimate[old_coef$term == "ct6"]) < 1e-12)
# Reproduce the existing bootstrap interval with its original seed and 2000 draws.
g <- split(seq_len(nrow(full)), full$patient_id)
set.seed(2026110450)
betaboot <- replicate(2000, {
  ii <- unlist(g[sample.int(length(g), length(g), replace = TRUE)], use.names = FALSE)
  bb <- full[ii, , drop = FALSE]
  if (length(unique(bb$ct6)) < 2 || length(unique(bb$initial_logmar)) < 2) NA_real_ else {
    fit <- lm(formulas$initial_VA_BT6, data = bb)
    if (fit$rank < 3) NA_real_ else unname(coef(fit)["ct6"])
  }
})
bc <- unname(quantile(betaboot, c(.025, .975), na.rm = TRUE))
old_bc <- unlist(old_coef[old_coef$term == "ct6", c("ci_low_patient_bootstrap", "ci_high_patient_bootstrap")], use.names = FALSE)
stopifnot(max(abs(bc - old_bc)) < 1e-12)
write_table(data.frame(statistic = c("base_R2", "extended_R2", "BT6_coefficient", "bootstrap_low", "bootstrap_high"),
  reproduced = c(metrics_all[[1]]$r2, coef(lm(formulas$initial_VA_BT6, full))["ct6"], bc),
  existing = c(old_metrics$r_squared, old_coef$estimate[old_coef$term == "ct6"], old_bc),
  match_tolerance = 1e-12), "existing_results_reproduction.csv")

write_table(metrics, "model_performance.csv")
write_table(coefficients, "coefficients_HC3.csv")
write_table(predictions, "leave_one_child_out_predictions.csv")
write_table(increments, "incremental_changes.csv")
disposition <- d[, c("eye_id", "patient_id", "removed", "initial_raw", "initial_logmar", "initial_va_type", "ct6", "va6_raw", "va6_logmar", "va6_type", "eligible44", "eligible40")]
disposition$reason_outside44 <- vapply(seq_len(nrow(d)), function(i) {
  if (d$eligible44[i]) return("")
  reasons <- c(if (is.na(d$removed[i]) || d$removed[i] != 0) "eye_removed_or_unknown",
    if (!is.finite(d$initial_logmar[i])) "no_numeric_initial_VA",
    if (!is.finite(d$ct6[i])) "CT6_not_determined",
    if (!is.finite(d$va6_logmar[i])) "no_numeric_early_VA")
  paste(reasons, collapse = ";")
}, character(1))
disposition$reason_removed_from44_for40 <- ifelse(d$eligible44 & !d$eligible40, "early_VA_non_chart", "")
write_table(disposition, "cohort_disposition_all59.csv")
write_table(disposition[disposition$eligible44 & !disposition$eligible40, ], "four_non_chart_eyes.csv")

# Attribution of the full 44-eye held-out errors by outcome measurement type.
# These are stratified summaries of full-cohort predictions, not separate fits.
pr <- predictions_all[[1]]
by_type <- do.call(rbind, lapply(sort(unique(pr$va6_type)), function(type) {
  pp <- pr[pr$va6_type == type, ]; n <- nrow(pp)
  data.frame(va6_type = type, eyes = n,
    initial_VA_cv_sse = sum(pp$error_initial_VA^2),
    initial_VA_BT6_cv_sse = sum(pp$error_initial_VA_BT6^2),
    squared_error_reduction = sum(pp$squared_error_reduction),
    initial_VA_cv_rmse = sqrt(mean(pp$error_initial_VA^2)),
    initial_VA_BT6_cv_rmse = sqrt(mean(pp$error_initial_VA_BT6^2)),
    initial_VA_cv_mae = mean(abs(pp$error_initial_VA)),
    initial_VA_BT6_cv_mae = mean(abs(pp$error_initial_VA_BT6)),
    absolute_error_reduction = sum(pp$absolute_error_reduction))
}))
write_table(by_type, "full_cohort_CV_error_by_outcome_type.csv")
write_table(as.data.frame(table(cohort = rep(c("all_matched_44", "outcome_chart_only_40"), c(nrow(full), nrow(chart))),
  initial_VA_type = c(full$initial_va_type, chart$initial_va_type))), "initial_VA_types.csv")
capture.output(sessionInfo(), file = file.path(outdir, "R_sessionInfo.txt"))
writeLines(c(paste("Input:", input), paste("Input MD5:", expected_md5),
 "Source workbook: Selin_Clinical_CT_Merged_2026-11-04(20261112-164738).xlsx",
 "Fixed models: va6_logmar ~ initial_logmar; va6_logmar ~ initial_logmar + ct6.",
 "Outcome chart-only sensitivity retains all numeric presenting VA types; only non-chart OUTCOME observations are excluded.",
 "Matched complete cases in each comparison; no imputation and no coefficient selection.",
 "HC3 covariance uses residual/(1-leverage); confidence limits and p values use residual-df t distribution.",
 "Leave-one-child-out predictions are pooled across held-out eyes before RMSE/MAE computation.",
 "Both cohorts contain exactly one eye per child; folds are identical for both models.",
 "Predictions are not clipped, rounded, or transformed before error calculation.",
 "Previously reported bootstrap: 2000 patient draws, seed 2026110450, percentile interval.",
 "No external validation; this is a complementary analysis, not a replacement primary analysis."),
 file.path(outdir, "analysis_methods.txt"))
print(metrics, row.names = FALSE)
print(coefficients[coefficients$term == "ct6", ], row.names = FALSE)
print(increments, row.names = FALSE)
print(by_type, row.names = FALSE)
