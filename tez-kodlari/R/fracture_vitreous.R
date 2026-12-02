# Supplement to the final pediatric ocular-trauma CT study.
# Run from any directory: Rscript fracture_vitreous.R PATH_TO_Selin_R OUTPUT_DIR
# Input is the final thesis R package; source tables are never modified.
options(stringsAsFactors = FALSE, digits = 15)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Supply the final Selin_R package directory and output directory.")
root <- args[1]
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_result <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE, na = "")
read_source <- function(path) read.csv(file.path(root, path), na.strings = c("", "NA", "NaN"),
                                       fileEncoding = "UTF-8", check.names = FALSE)
source_paths <- file.path(root, "data", c("analysis.csv", "readers_long.csv"))
expected_md5 <- c("1a133a232ddb125ccb482d39ce93a4a0", "35c17aa43c5fc6b7785239c48a114463")
if (!identical(unname(tools::md5sum(source_paths)), expected_md5)) {
  stop("Input differs from the released data. Review measurements and update the source verification.")
}
d <- read_source("data/analysis.csv")
readers <- read_source("data/readers_long.csv")
reader_rows <- function(who) {
  z <- readers[readers$reader == who, ]
  stopifnot(!anyDuplicated(z$eye_id), setequal(d$eye_id, z$eye_id))
  z[match(d$eye_id, z$eye_id), ]
}
rad <- reader_rows("radiologist")
oph <- reader_rows("ophthalmologist")
stopifnot(!anyDuplicated(d$eye_id), !anyNA(d$patient_id), identical(d$patient_id, rad$patient_id),
          identical(d$ct_fracture_defect_mm, rad$ct_fracture_defect_mm),
          all(is.na(oph$ct_fracture_defect_mm)), all(is.na(d$va6_logmar[d$removed == 1])),
          identical(d$ct_orbital_fracture, as.integer(rad$ct_fracture_defect_mm > 0)),
          identical(d$ct_vh, as.integer(d$ct_vh_grade > 0)))
# Grade is taken from the consensus table. Use recorded radiologist defect measurements,
# including the explicit 0s for absent fractures; do not convert missing values to 0.
d$ct_fracture_defect_mm <- rad$ct_fracture_defect_mm
retained <- d[d$removed == 0 & is.finite(d$va6_logmar), ]
describe <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(data.frame(n = 0, mean = NA, sd = NA, median = NA, q1 = NA, q3 = NA, min = NA, max = NA))
  q <- quantile(x, c(.25, .5, .75), names = FALSE, type = 7)
  data.frame(n = length(x), mean = mean(x), sd = sd(x), median = q[2], q1 = q[1], q3 = q[3],
             min = min(x), max = max(x))
}
fracture_descriptive <- function(z, group) {
  x <- z$ct_fracture_defect_mm
  cbind(data.frame(group = group, eyes = nrow(z), children = length(unique(z$patient_id)),
                   missing_size = sum(is.na(x)), zero = sum(x == 0, na.rm = TRUE),
                   positive = sum(x > 0, na.rm = TRUE)), describe(x))
}
known_positive <- function(z) z[which(z$ct_orbital_fracture == 1), ]
write_result(rbind(fracture_descriptive(d, "whole_cohort"),
                   fracture_descriptive(known_positive(d), "fractures_in_whole_cohort"),
                   fracture_descriptive(retained, "retained_with_numeric_six_month_VA"),
                   fracture_descriptive(known_positive(retained), "fractures_with_numeric_six_month_VA")),
             "fracture_descriptive.csv")
vh_summary <- function(grade) {
  z <- if (is.na(grade)) d[is.na(d$ct_vh_grade), ] else d[which(d$ct_vh_grade == grade), ]
  values <- describe(z$va6_logmar)
  cbind(data.frame(grade = if (is.na(grade)) "ungraded" else as.character(grade),
                   eyes = nrow(z), children = length(unique(z$patient_id)),
                   chart_VA = sum(z$va6_type == "chart"), off_chart_VA = sum(z$va6_type == "low_vision"),
                   removed = sum(z$removed), composite_events = sum(z$poor6m, na.rm = TRUE),
                   composite_known = sum(!is.na(z$poor6m))), values)
}
write_result(do.call(rbind, lapply(c(0:3, NA_integer_), vh_summary)), "vh_grade_descriptive.csv")
spearman_p <- function(x, y) suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)$p.value)
varies <- function(x) length(unique(x)) > 1
correlation <- function(z, variable, seed, name, boot = 2000L) {
  z <- z[is.finite(z[[variable]]) & is.finite(z$va6_logmar), ]
  x <- z[[variable]]
  y <- z$va6_logmar
  groups <- split(seq_len(nrow(z)), z$patient_id)
  one <- z[order(z$patient_id, z$eye_id), ]
  one <- one[!duplicated(one$patient_id), ]
  stopifnot(varies(x), varies(y), varies(one[[variable]]), varies(one$va6_logmar))
  set.seed(seed)
  boots <- replicate(boot, {
    idx <- unlist(groups[sample.int(length(groups), length(groups), replace = TRUE)], use.names = FALSE)
    if (varies(x[idx]) && varies(y[idx])) cor(x[idx], y[idx], method = "spearman") else NA_real_
  })
  good <- boots[is.finite(boots)]
  ci <- if (length(good) >= .90 * boot) quantile(good, c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)
  data.frame(group = name, exposure = variable, eyes = nrow(z), children = length(groups),
             rho = cor(x, y, method = "spearman"), ci_low = ci[1], ci_high = ci[2],
             p_eye_nominal = spearman_p(x, y), n_boot = boot, valid_boot = length(good),
             one_eye_rho = cor(one[[variable]], one$va6_logmar, method = "spearman"),
             one_eye_p = spearman_p(one[[variable]], one$va6_logmar))
}
extra <- rbind(correlation(known_positive(retained), "ct_fracture_defect_mm", 2026110808L,
                           "fractures_only"),
               correlation(retained, "ct_vh_grade", 2026110809L, "VH_all_observed_grades"),
               correlation(retained[retained$va6_type == "chart", ], "ct_vh_grade", 2026110810L,
                           "VH_chart_acuity_only"))
write_result(extra, "fracture_VH_additional_correlations.csv")
# In the nine eyes with confirmed VH and measured six-month VA there is only one
# grade II and no grade III; exact test conditions on the observed grades and VAs.
pos <- retained[which(retained$ct_vh_grade > 0), ]
grade <- pos$ct_vh_grade
v <- pos$va6_logmar
stopifnot(!anyDuplicated(pos$patient_id), sum(grade == 1) == nrow(pos) - 1,
          sum(grade == 2) == 1, sum(grade == 3) == 0)
observed <- cor(grade, v, method = "spearman")
permuted <- vapply(seq_along(v), function(i) {
  labels <- rep(1L, length(v))
  labels[i] <- 2L
  cor(labels, v, method = "spearman")
}, numeric(1))
hits <- sum(abs(permuted) >= abs(observed) - 1e-12)
write_result(data.frame(eyes = nrow(pos), children = length(unique(pos$patient_id)),
                        grade_I = sum(grade == 1), grade_II = sum(grade == 2), grade_III = sum(grade == 3),
                        rho = observed, allocations = length(permuted), two_sided_extreme = hits,
                        two_sided_abs_permutation_p = hits / length(permuted)),
             "VH_positive_grades_exact.csv")
# Recount independent reader pairs and validate the grade agreement in the released package.
complete <- is.finite(rad$ct_vh_grade) & is.finite(oph$ct_vh_grade)
pair <- data.frame(radiologist = factor(rad$ct_vh_grade[complete], levels = 0:3),
                   ophthalmologist = factor(oph$ct_vh_grade[complete], levels = 0:3))
tab <- table(pair$radiologist, pair$ophthalmologist)
write_result(as.data.frame(tab, responseName = "count", stringsAsFactors = FALSE) |>
               setNames(c("radiologist","ophthalmologist","count")), "VH_grade_reader_cross_tab.csv")
agreement <- read_source("results/agreement/agreement_estimates.csv")
agreement <- agreement[which(agreement$variable == "ct_vh_grade"), ]
stopifnot(all(agreement$paired_eyes == sum(complete)), all(agreement$paired_patients == length(unique(d$patient_id[complete]))),
          all(c("agreement","weighted_kappa") %in% agreement$metric),
          isTRUE(all.equal(agreement$estimate[agreement$metric == "agreement"], sum(diag(tab))/sum(tab))))
write_result(agreement, "VH_reader_agreement.csv")
writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))
