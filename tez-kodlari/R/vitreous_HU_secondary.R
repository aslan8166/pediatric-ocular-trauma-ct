# Paired vitreous HU sign test and exploratory association with the six-month composite.
# Rscript vitreous_HU_secondary.R MODULE_ROOT OUTPUT_DIRECTORY
vitreous_HU_secondary <- function(root, out) {
  d <- read.csv(file.path(root, "data", "analysis.csv"), na.strings = c("", "NA"))
  stopifnot(!anyNA(d$patient_id), !anyDuplicated(d$eye_id))
  bilateral <- duplicated(d$patient_id) | duplicated(d$patient_id, fromLast = TRUE)
  stopifnot(all(table(d$patient_id) <= 2L), sum(bilateral) == 2L)
  eligible <- d[!bilateral, ]
  paired <- eligible[is.finite(eligible$ct_vitreous_hu_injured) &
                       is.finite(eligible$ct_vitreous_hu_fellow), ]
  stopifnot(!anyDuplicated(paired$patient_id))
  paired$difference <- paired$ct_vitreous_hu_injured - paired$ct_vitreous_hu_fellow
  stopifnot(all(paired$difference == paired$ct_vitreous_hu_difference))

  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE, na = "")
  describe <- function(x) {
    q <- unname(quantile(x, c(.25, .50, .75)))
    data.frame(eyes = length(x), mean = mean(x), sd = sd(x), q1 = q[1],
               median = q[2], q3 = q[3], minimum = min(x), maximum = max(x))
  }
  measurements <- list(injured = paired$ct_vitreous_hu_injured,
                       fellow = paired$ct_vitreous_hu_fellow,
                       injured_minus_fellow = paired$difference)
  save(do.call(rbind, Map(function(x, label) cbind(measure = label, describe(x)),
                          measurements, names(measurements))), "paired_descriptive.csv")

  positive <- sum(paired$difference > 0)
  negative <- sum(paired$difference < 0)
  non_tied <- positive + negative
  exact_p <- if (non_tied) {
    binom.test(positive, non_tied, p = 0.5, alternative = "two.sided")$p.value
  } else NA_real_
  save(data.frame(unilateral_children = nrow(eligible), paired_children = nrow(paired),
                  missing_pair = nrow(eligible) - nrow(paired), positive = positive,
                  negative = negative, ties = sum(paired$difference == 0),
                  non_tied = non_tied, exact_two_sided_p = exact_p), "paired_sign_test.csv")

  binary <- paired[paired$poor6m %in% c(0, 1), ]
  binary$per5HU <- binary$difference / 5
  fit <- logistf::logistf(poor6m ~ per5HU, data = binary, pl = TRUE)
  save(data.frame(eyes = nrow(binary), children = length(unique(binary$patient_id)),
                  events = sum(binary$poor6m == 1), non_events = sum(binary$poor6m == 0),
                  OR_per_5_HU = exp(unname(coef(fit)["per5HU"])),
                  profile_ci_low = exp(unname(fit$ci.lower["per5HU"])),
                  profile_ci_high = exp(unname(fit$ci.upper["per5HU"])),
                  penalized_profile_likelihood_p = unname(fit$prob["per5HU"])), "binary_firth.csv")
  outcome_levels <- split(binary$difference, binary$poor6m)
  save(do.call(rbind, Map(function(x, label) cbind(poor6m = label, describe(x)),
                          outcome_levels, names(outcome_levels))), "difference_by_outcome.csv")
  writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript vitreous_HU_secondary.R MODULE_ROOT OUTPUT_DIRECTORY")
  vitreous_HU_secondary(args[1], args[2])
}
