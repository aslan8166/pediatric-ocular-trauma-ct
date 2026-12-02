# For retained eyes with observed OTS and six-month VA, enumerate the possible
# CT6 values for the one unresolved eye. Each value is an analytical assumption.
# Usage: Rscript primary_ct6_bounds.R <final analysis.csv> <output.csv>
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Supply the final prepared analysis.csv and output CSV.")
d <- read.csv(args[1L], na.strings=c("", "NA"), stringsAsFactors=FALSE)
cohort <- subset(d, removed == 0 & is.finite(ots_raw) & is.finite(va6_logmar))
index <- which(is.na(cohort$ct6))
stopifnot(nrow(cohort) == 43L, !anyDuplicated(cohort$patient_id), length(index) == 1L,
          is.finite(cohort$ct6_lower[index]), is.finite(cohort$ct6_upper[index]),
          cohort$ct6_lower[index] >= 0, cohort$ct6_upper[index] <= 6,
          cohort$ct6_lower[index] <= cohort$ct6_upper[index])
cohort$ots_worse10 <- (100-cohort$ots_raw)/10
possible <- seq(cohort$ct6_lower[index], cohort$ct6_upper[index])
loo <- function(fit) {
  # Exact leave-one-out for full rank ordinary least squares. Every child contributes one eye.
  prediction_error <- residuals(fit)/(1-hatvalues(fit))
  c(mae=mean(abs(prediction_error)), rmse=sqrt(mean(prediction_error^2)))
}
base <- lm(va6_logmar ~ ots_worse10, data=cohort)
base_cv <- loo(base)
results <- do.call(rbind, lapply(possible, function(value) {
  dd <- cohort
  dd$ct6[index] <- value
  full <- lm(va6_logmar ~ ots_worse10+ct6, data=dd)
  full_cv <- loo(full)
  data.frame(assumed_ct6=value, eyes=nrow(dd), children=length(unique(dd$patient_id)),
             adjusted_ct6_beta=unname(coef(full)["ct6"]),
             r2_ots=summary(base)$r.squared, r2_ots_ct6=summary(full)$r.squared,
             cv_mae_ots=unname(base_cv["mae"]), cv_mae_ots_ct6=unname(full_cv["mae"]),
             cv_rmse_ots=unname(base_cv["rmse"]), cv_rmse_ots_ct6=unname(full_cv["rmse"]))
}))
write.csv(results, args[2L], row.names=FALSE)
