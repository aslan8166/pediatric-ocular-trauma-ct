# Usage: Rscript ct8_when_ots_unavailable.R path/to/Selin_R/data/analysis.csv results
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the final data/analysis.csv and an output directory.")
stopifnot(unname(tools::md5sum(args[1])) == "1a133a232ddb125ccb482d39ce93a4a0")
d <- read.csv(args[1], na.strings = c("", "NA"), stringsAsFactors = FALSE)
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(out), !anyNA(d$patient_id), !anyDuplicated(d$eye_id))
save_table <- function(x, filename) write.csv(x, file.path(out, filename), row.names = FALSE, na = "")

# No verification by initial VA or OTS is needed for the outcome and exposure.
eligible <- with(d, removed == 0 & is.finite(va6_logmar) & is.finite(ct8))
a <- d[eligible, ]
in_groups <- function(x) list(
  all = rep(TRUE, nrow(x)),
  ots_unavailable = is.na(x$ots_raw),
  no_numerical_presenting_va = is.na(x$initial_logmar),
  explicitly_unobtainable_presenting_va = is.na(x$initial_logmar) & x$initial_va_unobtainable_flag %in% 1L
)
g <- in_groups(a)
g_source <- in_groups(d)
n_child <- function(x) length(unique(x$patient_id))
rho <- function(x, y) {
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
  cor(x, y, method = "spearman")
}
correlations <- lapply(names(g), function(label) {
  x <- a[g[[label]], ]
  source <- d[g_source[[label]], ]
  one <- x[order(x$patient_id, x$eye_id), ]
  one <- one[!duplicated(one$patient_id), ]
  data.frame(group = label, source_eyes = nrow(source), source_children = n_child(source),
             eligible_eyes = nrow(x), eligible_children = n_child(x), poor6m = sum(x$poor6m),
             rho = rho(x$ct8, x$va6_logmar), lowest_eye_id_rho = rho(one$ct8, one$va6_logmar))
})
correlations <- do.call(rbind, correlations)

# All-eye seed and method reproduce the main thesis interval exactly. Subgroup
# intervals are exploratory. The five-child strict subgroup has no interval.
seeds <- c(all = 2026110605L, ots_unavailable = 2026110801L,
           no_numerical_presenting_va = 2026110802L)
correlations$ci_low <- correlations$ci_high <- NA_real_
correlations$bootstrap_valid <- correlations$bootstrap_attempts <- NA_integer_
for (label in names(seeds)) {
  x <- a[g[[label]], ]
  clusters <- split(seq_len(nrow(x)), x$patient_id)
  tries <- if (label == "all") 2000L else 10000L
  set.seed(seeds[[label]])
  bs <- replicate(tries, {
    sample_rows <- unlist(clusters[sample.int(length(clusters), length(clusters), replace = TRUE)], use.names = FALSE)
    rho(x$ct8[sample_rows], x$va6_logmar[sample_rows])
  })
  valid <- sum(is.finite(bs))
  row <- match(label, correlations$group)
  correlations$bootstrap_valid[row] <- valid
  correlations$bootstrap_attempts[row] <- tries
  if (valid >= 0.9 * tries) {
    ci <- unname(quantile(bs[is.finite(bs)], c(.025, .975)))
    correlations$ci_low[row] <- ci[1]
    correlations$ci_high[row] <- ci[2]
  }
}
stopifnot(identical(correlations$eligible_eyes, c(55L, 13L, 11L, 6L)),
          isTRUE(all.equal(correlations$ci_low[1], 0.370001532500981)))
save_table(correlations, "ct8_correlations.csv")

# One common training population for both models and all subgroup evaluations.
# Each child's observations are jointly held out, including the bilateral eyes.
a$cv_ct8 <- a$cv_mean <- NA_real_
for (id in unique(a$patient_id)) {
  held <- a$patient_id == id
  train <- a[!held, ]
  xfit <- lm(va6_logmar ~ ct8, train)
  a$cv_ct8[held] <- predict(xfit, newdata = a[held, ])
  a$cv_mean[held] <- mean(train$va6_logmar)
}
errors <- do.call(rbind, lapply(names(g), function(label) {
  x <- a[g[[label]], ]
  base <- x$cv_mean - x$va6_logmar
  ct <- x$cv_ct8 - x$va6_logmar
  data.frame(group = label, eyes = nrow(x), children = n_child(x),
             mae_mean = mean(abs(base)), mae_ct8 = mean(abs(ct)),
             rmse_mean = sqrt(mean(base ^ 2)), rmse_ct8 = sqrt(mean(ct ^ 2)),
             mae_reduction = mean(abs(base)) - mean(abs(ct)))
}))
save_table(errors, "ct8_internal_prediction.csv")

# Range of possible rank correlations if the two unresolved totals among
# OTS-unavailable eyes take any allowed integer value. No score is imputed.
missing_ots <- d[is.na(d$ots_raw) & d$removed == 0 & is.finite(d$va6_logmar), ]
index <- which(!is.finite(missing_ots$ct8))
index <- index[order(missing_ots$ct8_lower[index], decreasing = TRUE)]
stopifnot(length(index) == 2L, all(missing_ots$poor6m[index] == 1L),
          all(missing_ots$ct8_lower[index] == c(4, 0)), all(missing_ots$ct8_upper[index] == c(6, 5)))
states <- expand.grid(ct8_for_eye_bounded_4_to_6 = 4:6, ct8_for_eye_bounded_0_to_5 = 0:5)
states$rho <- apply(states, 1L, function(values) {
  scores <- missing_ots$ct8
  scores[index] <- values
  rho(scores, missing_ots$va6_logmar)
})
save_table(states, "ots_unavailable_ct8_scenarios.csv")
