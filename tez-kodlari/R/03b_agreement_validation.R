#!/usr/bin/env Rscript
# Optional external-package verification of point estimates from 03_agreement.R.
# Package confidence intervals are NOT substituted for patient-bootstrap CIs.
args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args)) normalizePath(args[1]) else normalizePath(getwd())
stopifnot(requireNamespace("irrCAC", quietly = TRUE), requireNamespace("irr", quietly = TRUE))
out <- file.path(project, "results", "agreement")
est <- read.csv(file.path(out, "agreement_estimates.csv"))
tabs <- read.csv(file.path(out, "agreement_contingency_tables.csv"), colClasses = c("character", "character", "character", "character", "integer"))
pairs <- read.csv(file.path(out, "agreement_paired_ratings.csv"))
checks <- lapply(seq_len(nrow(est)), function(i) {
  e <- est[i, ]
  if (!e$metric %in% c("kappa", "ac1", "weighted_kappa", "icc_absolute_single")) return(NULL)
  t <- tabs[tabs$variable == e$variable & tabs$analysis == e$analysis, ]
  q <- sqrt(nrow(t)); m <- matrix(t$count, nrow = q)
  package_estimate <- suppressWarnings(tryCatch({
    if (e$metric == "kappa") irrCAC::kappa2.table(m)$coeff.val else
    if (e$metric == "ac1") irrCAC::gwet.ac1.table(m)$coeff.val else
    if (e$metric == "weighted_kappa") irrCAC::kappa2.table(m, weights = irrCAC::linear.weights(seq_len(q)))$coeff.val else {
      d <- pairs[pairs$variable == e$variable & pairs$analysis == e$analysis, ]
      z <- cbind(as.numeric(d$radiologist), as.numeric(d$ophthalmologist))
      irr::icc(z, model = "twoway", type = "agreement", unit = "single")$value
    }
  }, error = function(e) NA_real_))
  finite_both <- is.finite(e$estimate) && is.finite(package_estimate)
  delta <- if (finite_both) abs(e$estimate - package_estimate) else NA_real_
  passed <- if (finite_both) delta < 1e-10 else !is.finite(e$estimate) && !is.finite(package_estimate)
  data.frame(variable = e$variable, analysis = e$analysis, metric = e$metric, base_R_estimate = e$estimate, package_estimate = package_estimate, absolute_difference = delta, package = if (e$metric == "icc_absolute_single") "irr" else "irrCAC", passed = passed)
})
checks <- do.call(rbind, checks)
write.csv(checks, file.path(out, "agreement_package_validation.csv"), row.names = FALSE, na = "")
stopifnot(all(checks$passed))
notes <- c(paste("Verified", nrow(checks), "point estimates or shared nonestimability against independent packages."), paste("Maximum finite absolute difference:", format(max(checks$absolute_difference, na.rm = TRUE), digits = 16)), paste("irrCAC version:", as.character(packageVersion("irrCAC"))), paste("irr version:", as.character(packageVersion("irr"))), "ICC verification uses irr::icc(model='twoway',type='agreement',unit='single'); the point formula is also appropriate for two fixed readers. Patient-cluster bootstrap inference remains from03_agreement.R.")
writeLines(notes, file.path(out, "agreement_package_validation.txt"))
capture.output(sessionInfo(), file = file.path(project, "logs", "03b_agreement_validation_sessionInfo.txt"))
cat(paste(notes, collapse = "\n"), "\n")
