# Open-globe 10–14-month visual and anatomical outcomes, Selin tez.
# Run with base R: Rscript open_globe_year_one.R package_directory output_directory
# Writes summary tables and deidentified threshold-crossing eye IDs, using the unmodified normalized cohort and full-cohort reference tables.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript open_globe_year_one.R package_directory output_directory")
root <- normalizePath(args[1], mustWork = TRUE)
source(file.path(root, "R", "acuity_band_definitions.R"), local = TRUE)
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not open output directory")
source_file <- file.path(root, "data", "analysis.csv")
stopifnot(file.exists(source_file))
source_md5 <- unname(tools::md5sum(source_file))
read_csv <- function(path) read.csv(path, na.strings = c("", "NA"), stringsAsFactors = FALSE, check.names = FALSE)
d <- read_csv(source_file)
ref <- function(name) read_csv(file.path(root, "results", "secondary", paste0(name, ".csv")))
save_csv <- function(tbl, name) write.csv(tbl, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
stopifnot(!anyDuplicated(d$eye_id), !anyNA(d[, c("patient_id", "ogi", "followup_months", "removed", "poor6m")]))

# Reuse the full-report annual definition. Total follow-up is a minimum
# eligibility criterion; the annual fields denote the 10–14-month assessment.
eligible <- d$removed == 0 & d$followup_months >= 10
stopifnot(all(eligible == d$annual_retained_eye_eligible),
          all(is.finite(d$va12_logmar) == eligible))
open <- d[d$ogi == 1, ]
annual <- open[open$annual_retained_eye_eligible == 1, ]
stopifnot(!anyDuplicated(open$patient_id)) # one open-globe eye per patient
seen <- open$annual_retained_eye_eligible == 1
classifications <- list(
  "All confirmed open-globe injuries" = rep(TRUE, nrow(open)),
  "Retained open-globe eyes" = open$removed == 0,
  "Retained and eligible for annual assessment" = seen,
  "Retained with numerical annual BCVA" = seen & is.finite(open$va12_logmar),
  "Retained with less than ten months of follow-up" = open$removed == 0 & open$followup_months < 10,
  "Eye removed before annual assessment" = open$removed == 1
)
flow <- do.call(rbind, lapply(names(classifications), function(label) {
  i <- classifications[[label]]
  data.frame(group = label, eyes = sum(i), patients = length(unique(open$patient_id[i])))
}))

# Unknown annual status may leave no evaluable eyes for an anatomical outcome.
proportion <- function(k, n) {
  if (!n) return(data.frame(percent = NA_real_, ci95_low_percent = NA_real_, ci95_high_percent = NA_real_))
  wilson_percent(k, n)
}
summarize_va <- function(x) {
  qs <- unname(quantile(x, c(0.25, 0.5, 0.75), type = 7))
  data.frame(n = length(x), mean = mean(x), sd = sd(x), median = qs[2],
             q1 = qs[1], q3 = qs[3], minimum = min(x), maximum = max(x))
}
annual_va <- annual[is.finite(annual$va12_logmar), ]
chart <- annual_va$va12_type == "chart"
coded <- annual_va$va12_type == "low_vision"
stopifnot(all(chart | coded), all(is.finite(annual_va$va12_decimal[chart])),
          all(annual_va$va12_logmar[coded] >= 1))
va <- rbind(
  data.frame(group = "All annual BCVA, including assigned low-vision logMAR", summarize_va(annual_va$va12_logmar)),
  data.frame(group = "Chart-measured annual BCVA only", summarize_va(annual_va$va12_logmar[chart]))
)
# Ordinal transitions use the same retained eye at each assessment.
stopifnot(!anyDuplicated(annual_va$patient_id), all(is.finite(annual_va$va6_logmar)))
first_year <- with(annual_va, acuity_band(va12_decimal, va12_type, va12_logmar))
six_month <- with(annual_va, acuity_band(va6_decimal, va6_type, va6_logmar))
counts <- as.integer(table(first_year))
va_bands <- data.frame(category = acuity_band_labels, eyes = counts,
                       observed = nrow(annual_va), wilson_percent(counts, nrow(annual_va)))
cross_tab <- as.matrix(table(six_month, first_year))
stopifnot(identical(as.integer(colSums(cross_tab)), counts),
          sum(cross_tab) == nrow(annual_va))
cross_frame <- data.frame(six_month_band = rownames(cross_tab), as.data.frame.matrix(cross_tab),
                          row_total = as.integer(rowSums(cross_tab)), check.names = FALSE)
save_csv(cross_frame, "six_month_by_first_year_bands")
step <- sign(as.integer(first_year) - as.integer(six_month))
movement <- factor(step, levels = c(1, -1, 0), labels = c("Moved up", "Moved down", "Same band"))
save_csv(data.frame(movement = levels(movement), eyes = as.integer(table(movement)),
                    matched_eyes = nrow(annual_va)), "band_movement")
crossed <- (six_month == acuity_band_labels[1]) != (first_year == acuity_band_labels[1])
changed <- data.frame(Goz_ID = annual_va$eye_id, six_month_band = six_month,
                      first_year_band = first_year, six_month_record = annual_va$va6_raw,
                      first_year_record = annual_va$va12_raw)
save_csv(changed[crossed, ], "threshold_0_1_crossings")
low_map <- c("1.9" = "Counting fingers", "2.3" = "Hand movements",
             "2.7" = "Light perception", "3" = "No light perception")
code_labels <- unname(low_map[as.character(annual_va$va12_logmar[coded])])
stopifnot(!anyNA(code_labels))
va_types <- data.frame(type = c("Chart measured", unname(low_map)),
                       eyes = c(sum(chart), as.integer(table(factor(code_labels, levels = unname(low_map))))))

source(file.path(root, "R", "annual_outcome_labels.R"), local = TRUE)
annual_fields <- annual_outcome_dictionary$outcome
annual_status <- function(a) {
  do.call(rbind, lapply(annual_fields, function(v) {
    x <- a[[paste0(v, "_year1_eligible_status")]]
    stopifnot(all(x %in% c(0, 1, NA)))
    k <- sum(x == 1, na.rm = TRUE)
    n <- sum(!is.na(x))
    description <- annual_outcome_dictionary[annual_outcome_dictionary$outcome == v, , drop = FALSE]
    data.frame(description, eligible_retained_eyes = nrow(a), present = k, absent = n - k,
               unknown = nrow(a) - n, evaluable = n, proportion(k, n))
  }))
}
status <- annual_status(annual)

# Use the full-report RD ascertainment rules; these partition all open-globe
# eyes, including removal. An event counts even if a later repair succeeded.
rd_groups <- function(a) {
  fu <- a$followup_months
  no <- !is.na(a$followup_rd_recorded) & a$followup_rd_recorded == 0
  event <- !is.na(a$rd_event_year1_confirmed) & a$rd_event_year1_confirmed == 1
  label <- rep("Unknown RD event status despite at least 10 months total follow-up", nrow(a))
  label[fu < 10] <- "Unknown RD event status; follow-up under 10 months"
  label[no & fu < 10] <- "No recorded RD; follow-up under 10 months"
  label[no & fu >= 10 & fu < 12] <- "No recorded RD; 10 to under 12 months (incomplete 12-month ascertainment)"
  label[no & fu >= 12] <- "Recorded no RD with at least 12 months total follow-up (candidate negative)"
  label[a$removed == 1] <- "Eye removal (competing anatomical outcome; no confirmed prior RD event)"
  label[event] <- "RD event within 12 months confirmed"
  label
}
rd_ref <- ref("rd_ascertainment_disposition")
rd_tab <- function(a) {
  x <- rd_groups(a)
  stopifnot(all(x %in% rd_ref$category))
  data.frame(category = rd_ref$category, n = as.integer(table(factor(x, levels = rd_ref$category))))
}
rd <- rd_tab(open)

# Completeness checks against the released, full cohort's aggregate outputs.
cohort <- ref("cohort_counts")
expected <- setNames(cohort$value, cohort$metric)
stopifnot(nrow(d) == expected[["Eyes"]], length(unique(d$patient_id)) == expected[["Patients"]],
          nrow(open) == expected[["Open globe eyes"]], sum(eligible) == expected[["One-year numeric VA observed"]],
          sum(open$poor6m) == ref("poor_outcome_breakdown")$poor[ref("poor_outcome_breakdown")$group == "Open globe"])
published <- ref("annual_complications")
replicated <- annual_status(d[eligible, ])
cols <- c("outcome", "outcome_type", "outcome_label", "eligible_retained_eyes", "present", "absent", "unknown", "evaluable")
stopifnot(identical(published[, cols], replicated[, cols]),
          identical(rd_tab(d), rd_ref), sum(rd$n) == nrow(open),
          sum(va_bands$eyes) == nrow(annual_va), sum(va_types$eyes) == nrow(annual_va))
full_numeric <- ref("numeric_descriptives")
row <- full_numeric[full_numeric$variable == "va12_logmar", ]
s <- summarize_va(d$va12_logmar[eligible])
summary_cols <- c("mean", "sd", "median", "q1", "q3", "minimum", "maximum")
stopifnot(isTRUE(all.equal(unlist(row[summary_cols]), unlist(s[summary_cols]), tolerance = 1e-10)))

# Optional attendance audit. Labels refer to the previously defined six-month
# composite and do not treat removal or lost follow-up as numerical annual VA.
disposition <- ifelse(seen, "Annual assessment available",
                      ifelse(open$removed == 1, "Eye removed", "Retained, follow-up under ten months"))
attrition <- do.call(rbind, lapply(unique(disposition), function(label) {
  a <- open[disposition == label, ]
  data.frame(disposition = label, eyes = nrow(a), six_month_composite_events = sum(a$poor6m))
}))
save_csv(flow, "cohort_flow")
save_csv(va, "annual_bcva_summary")
save_csv(va_bands, "annual_bcva_categories")

save_csv(va_types, "annual_bcva_methods")
save_csv(status, "annual_anatomical_status")
save_csv(rd, "first_year_rd_ascertainment")
save_csv(attrition, "attendance_audit")
save_csv(data.frame(R_version = R.version.string, analysis_csv_md5 = source_md5,
                    full_cohort_eyes = nrow(d), full_cohort_annual_eyes = sum(eligible),
                    full_cohort_seven_annual_status_tables_reproduced = TRUE,
                    full_cohort_annual_VA_summary_reproduced = TRUE,
                    full_cohort_RD_dispositions_reproduced = TRUE), "validation")
message("Validated seven annual outcomes, annual VA and RD dispositions against the full report.")
