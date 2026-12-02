# Compare two fixed models of 4–8-month BCVA (logMAR).
# Usage: Rscript compare_ots_continuous.R <final analysis ZIP or analysis.csv> <output directory>
# No add-on R packages are required.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply final analysis ZIP or analysis.csv, then output directory.")
source_file <- normalizePath(args[1], mustWork = TRUE)
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (grepl("\\.zip$", source_file, ignore.case = TRUE)) {
  scratch_dir <- tempfile("selin_ots_")
  dir.create(scratch_dir)
  data_file <- unzip(source_file, files = "Selin_R/data/analysis.csv", exdir = scratch_dir)
} else {
  data_file <- source_file
}
stopifnot(unname(tools::md5sum(data_file)) == "1a133a232ddb125ccb482d39ce93a4a0")
dat <- read.csv(data_file, na.strings = c("", "NA"), stringsAsFactors = FALSE)
stopifnot(nrow(dat) == 59, !anyDuplicated(dat$eye_id))
dat$ots_worse10 <- (100 - dat$ots_raw) / 10
dat$eligible <- with(dat, removed == 0 & is.finite(va6_logmar) & is.finite(ots_raw) & is.finite(ct6))
full <- dat[dat$eligible, ]
chart <- full[full$va6_type == "chart", ]
stopifnot(nrow(full) == 42L, nrow(chart) == 39L, !anyNA(full$patient_id),
          !anyDuplicated(full$patient_id), all(full$removed == 0))
formulas <- list(OTS = va6_logmar ~ ots_worse10, OTS_CT6 = va6_logmar ~ ots_worse10 + ct6)

hc3_se <- function(fit) {
  x <- model.matrix(fit)
  bread <- chol2inv(chol(crossprod(x)))
  sc <- as.numeric(residuals(fit) / (1 - hatvalues(fit)))
  sqrt(diag(bread %*% crossprod(x * sc) %*% bread))
}

coef_table <- function(fit, group, label) {
  est <- coef(fit)
  df <- df.residual(fit)
  critical <- qt(0.975, df)
  ordinary <- summary(fit)$coefficients
  se <- hc3_se(fit)
  data.frame(cohort = group, model = label, term = names(est), estimate = unname(est),
             ols_se = ordinary[, 2], ols_ci_low = est - critical * ordinary[, 2],
             ols_ci_high = est + critical * ordinary[, 2], ols_p = ordinary[, 4],
             hc3_se = se, hc3_ci_low = est - critical * se, hc3_ci_high = est + critical * se,
             hc3_p = 2 * pt(-abs(est / se), df))
}

held_out_predictions <- function(formula, cohort) {
  predictions <- numeric(nrow(cohort))
  for (patient in unique(cohort$patient_id)) {
    test <- cohort$patient_id == patient
    fit <- lm(formula, data = cohort[!test, , drop = FALSE])
    predictions[test] <- predict(fit, newdata = cohort[test, , drop = FALSE])
  }
  predictions
}

model_metrics <- function(fit, group, label, cohort) {
  y <- cohort$va6_logmar
  pred <- held_out_predictions(formula(fit), cohort)
  fit_error <- residuals(fit)
  cv_error <- pred - y
  data.frame(cohort = group, model = label, eyes = nrow(cohort),
             children = length(unique(cohort$patient_id)),
             r2 = summary(fit)$r.squared, adj_r2 = summary(fit)$adj.r.squared,
             rmse = sqrt(mean(fit_error ^ 2)), mae = mean(abs(fit_error)),
             cv_rmse = sqrt(mean(cv_error ^ 2)), cv_mae = mean(abs(cv_error)),
             cv_r2 = 1 - sum(cv_error ^ 2) / sum((y - mean(y)) ^ 2))
}

results <- list()
for (group in c("all_matched", "chart_only")) {
  cohort <- if (group == "all_matched") full else chart
  fits <- lapply(formulas, lm, data = cohort)
  metrics <- do.call(rbind, lapply(names(fits), function(label) {
    model_metrics(fits[[label]], group, label, cohort)
  }))
  coefs <- do.call(rbind, lapply(names(fits), function(label) {
    coef_table(fits[[label]], group, label)
  }))
  model_test <- anova(fits$OTS, fits$OTS_CT6)
  # The study's complete matched cases contain one eye per child. Resampling
  # patient IDs therefore resamples exactly one record per draw.
  set.seed(if (group == "all_matched") 2026110701L else 2026110702L)
  patients <- unique(cohort$patient_id)
  x <- model.matrix(fits$OTS_CT6)
  y <- cohort$va6_logmar
  bootstrap <- replicate(10000, {
    draws <- sample(patients, length(patients), replace = TRUE)
    rows <- match(draws, cohort$patient_id)
    unname(lm.fit(x[rows, , drop = FALSE], y[rows])$coefficients["ct6"])
  })
  ci <- quantile(bootstrap, c(.025, .975), na.rm = TRUE, names = FALSE)
  addition <- data.frame(cohort = group, r2_change = diff(metrics$r2),
                         adj_r2_change = diff(metrics$adj_r2),
                         rmse_change = diff(metrics$rmse), mae_change = diff(metrics$mae),
                         cv_rmse_change = diff(metrics$cv_rmse), cv_mae_change = diff(metrics$cv_mae),
                         cv_r2_change = diff(metrics$cv_r2), partial_F = model_test$F[2],
                         df_num = model_test$Df[2], df_den = model_test$Res.Df[2],
                         partial_F_p = model_test[2, "Pr(>F)"],
                         ct6_beta_boot_low = ci[1], ct6_beta_boot_high = ci[2],
                         valid_bootstrap = sum(is.finite(bootstrap)))
  deleted <- vapply(patients, function(patient) {
    coef(lm(formulas$OTS_CT6, data = cohort[cohort$patient_id != patient, ]))["ct6"]
  }, numeric(1))
  influence <- data.frame(cohort = group, min_ct6_after_omission = min(deleted),
                          max_ct6_after_omission = max(deleted),
                          max_cook = max(cooks.distance(fits$OTS_CT6)),
                          n_cook_above_4_over_n = sum(cooks.distance(fits$OTS_CT6) > 4/nrow(cohort)),
                          n_floor_zero = sum(cohort$va6_logmar == 0))
  results[[group]] <- list(model_performance = metrics, coefficients = coefs,
                           incremental_change = addition, influence = influence)
}
for (table in names(results[[1]])) {
  combined <- do.call(rbind, lapply(results, "[[", table))
  write.csv(combined, file.path(out_dir, paste0(table, ".csv")), row.names = FALSE)
}

# Attribute the change in held-out squared error in the full cohort to the
# chart and low-vision observations. Neither model is refit within these groups.
pred0 <- held_out_predictions(formulas$OTS, full)
pred1 <- held_out_predictions(formulas$OTS_CT6, full)
errors_by_type <- do.call(rbind, lapply(sort(unique(full$va6_type)), function(type) {
  take <- full$va6_type == type
  y <- full$va6_logmar[take]
  sse0 <- sum((y - pred0[take]) ^ 2)
  sse1 <- sum((y - pred1[take]) ^ 2)
  data.frame(va6_type = type, eyes = sum(take), ots_cv_sse = sse0,
             ots_ct6_cv_sse = sse1, squared_error_reduction = sse0 - sse1,
             ots_cv_rmse = sqrt(sse0 / sum(take)), ots_ct6_cv_rmse = sqrt(sse1 / sum(take)))
}))
write.csv(errors_by_type, file.path(out_dir, "held_out_error_by_acuity_type.csv"), row.names = FALSE)

flow <- data.frame(measure = c("All eyes", "Retained eyes with numeric 4–8-month BCVA",
                               "All with numeric raw OTS", "All with CT6",
                               "Retained eyes with numeric BCVA and OTS",
                               "Matched OTS, CT6 and numeric BCVA", "Matched distinct children",
                               "Matched chart VA", "Matched numerical low-vision codes", "Removed eyes"),
                   n = c(nrow(dat), sum(with(dat, removed == 0 & is.finite(va6_logmar))),
                         sum(is.finite(dat$ots_raw)), sum(is.finite(dat$ct6)),
                         sum(with(dat, removed == 0 & is.finite(va6_logmar) & is.finite(ots_raw))),
                         nrow(full), length(unique(full$patient_id)), nrow(chart),
                         sum(full$va6_type == "low_vision"), sum(dat$removed)))
write.csv(flow, file.path(out_dir, "cohort_flow.csv"), row.names = FALSE)
writeLines(c(R.version.string, "Base R only", paste("Input CSV MD5", unname(tools::md5sum(data_file)))),
           file.path(out_dir, "version.txt"))
