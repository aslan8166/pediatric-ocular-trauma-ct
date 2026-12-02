# Rscript findings_by_globe.R package_directory results
# Aggregate, post hoc description of clinical findings in the Sel7n tez cohort.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript findings_by_globe.R package_directory output_directory")
root <- normalizePath(args[1], mustWork = TRUE)
output <- args[2]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output)) stop("Could not open output directory")
file <- file.path(root, "data", "analysis.csv")
expected_md5 <- "1a133a232ddb125ccb482d39ce93a4a0"
stopifnot(file.exists(file), unname(tools::md5sum(file)) == expected_md5)
data <- read.csv(file, na.strings = c("", "NA"), stringsAsFactors = FALSE)
annual_ref <- read.csv(file.path(root, "results", "secondary", "annual_complications.csv"))
stopifnot(nrow(data) == 59, length(unique(data$patient_id)) == 58,
          !anyDuplicated(data$eye_id), all(data$ogi %in% c(0, 1)),
          !anyNA(data$patient_id))
groups <- list(OGI = data[data$ogi == 1, ], CGI = data[data$ogi == 0, ])
save <- function(table, name) {
  write.csv(table, file.path(output, paste0(name, ".csv")), row.names = FALSE, na = "")
}

clinical <- c(hyphema = "Hyphema",
              hypopyon = "Hypopyon",
              iris_prolapse = "Iris prolapse",
              commotio = "Commotio retinae",
              clinical_vh = "Clinical vitreous hemorrhage",
              motility_restriction = "Ocular motility restriction",
              traumatic_cataract = "Traumatic cataract",
              rapd = "Relative afferent pupillary defect",
              baseline_rd = "Index clinical retinal detachment",
              endophthalmitis = "Endophthalmitis")
classification <- c(rupture = "Globe rupture", perforating_injury = "Perforating injury")
status_counts <- function(x) {
  statuses <- c("present", "absent", "unknown", "unassessable", "missing")
  stopifnot(!anyNA(x), all(x %in% statuses))
  count <- setNames(as.integer(table(factor(x, levels = statuses))), statuses)
  definite <- unname(sum(count[c("present", "absent")]))
  pct <- if (definite > 0) 100 * unname(count["present"]) / definite else NA_real_
  data.frame(as.list(count), assessable = definite,
             unresolved = length(x) - definite, total_eyes = length(x),
             percent_among_assessable = pct, documented_percent_of_all = 100 * count[["present"]] / length(x),
             check.names = FALSE, row.names = NULL)
}
clinical_table <- function(fields, include_rank) {
  parts <- lapply(names(groups), function(group) {
    eyes <- groups[[group]]
    rows <- do.call(rbind, lapply(names(fields), function(field) {
      raw <- eyes[[field]]
      status <- eyes[[paste0(field, "_status")]]
      definite <- status %in% c("present", "absent")
      stopifnot(all(is.na(raw[!definite])), all(raw[definite] == as.integer(status[definite] == "present")))
      data.frame(group = group, variable = field, finding = unname(fields[field]), status_counts(status))
    }))
    if (include_rank) {
      rows$rank_percent <- rank(-rows$percent_among_assessable, ties.method = "min", na.last = "keep")
      rows$rank_documented_count <- rank(-rows$present, ties.method = "min")
      rows <- rows[order(rows$rank_percent, -rows$present, rows$finding), ]
    }
    rows
  })
  do.call(rbind, parts)
}
index <- clinical_table(clinical, TRUE)
save(index, "index_clinical_findings")
save(clinical_table(classification, FALSE), "injury_classification_flags")

# A lower and upper bound use every possible binary assignment to unresolved statuses.
commotio <- index[index$variable == "commotio", ]
commotio$lower_percent_if_none_unresolved_positive <- 100 * commotio$present / commotio$total_eyes
commotio$upper_percent_if_all_unresolved_positive <- 100 * (commotio$present + commotio$unresolved) / commotio$total_eyes
save(commotio, "commotio_frequency_and_bounds")

full_sample <- c(list(All = data), groups)
clusters <- do.call(rbind, lapply(names(full_sample), function(group) {
  eyes <- full_sample[[group]]
  cstatus <- eyes$commotio_status
  data.frame(group = group, eyes = nrow(eyes), patients = length(unique(eyes$patient_id)),
             patients_with_two_eyes = sum(table(eyes$patient_id) == 2),
             commotio_assessable_eyes = sum(cstatus %in% c("absent", "present")),
             commotio_assessable_patients = length(unique(eyes$patient_id[cstatus %in% c("absent", "present")])),
             commotio_present_eyes = sum(cstatus == "present"),
             commotio_present_patients = length(unique(eyes$patient_id[cstatus == "present"])))
}))
save(clusters, "eyes_and_patients")

# Time point distinct from index findings. Reproduce final report's retained-eye
# annual eligibility rule using recorded annual fields and >=10 months total follow-up.
eligibility <- data$removed == 0 & data$followup_months >= 10
stopifnot(!anyNA(eligibility), all(eligibility == data$annual_retained_eye_eligible))
source(file.path(root, "R", "annual_outcome_labels.R"), local = TRUE)
annual_fields <- setNames(annual_outcome_dictionary$outcome_label, annual_outcome_dictionary$outcome)
annual <- do.call(rbind, lapply(names(groups), function(group) {
  eyes <- groups[[group]]
  a <- eyes[eyes$annual_retained_eye_eligible == 1, ]
  rows <- do.call(rbind, lapply(names(annual_fields), function(field) {
    x <- a[[paste0(field, "_year1_eligible_status")]]
    stopifnot(all(x %in% c(0, 1, NA)))
    positive <- sum(x == 1, na.rm = TRUE)
    n <- sum(!is.na(x))
    outcome_type <- annual_outcome_dictionary$outcome_type[annual_outcome_dictionary$outcome == field]
    data.frame(group = group, variable = field, finding = unname(annual_fields[field]), outcome_type = outcome_type,
               total_injury_group = nrow(eyes), annual_eligible = nrow(a),
               present = positive, absent = n - positive, unknown = nrow(a) - n,
               assessable = n, percent_among_assessable = 100 * positive / n)
  }))
  rows$rank_across_listed_outcomes <- rank(-rows$percent_among_assessable, ties.method = "min")
  rows[order(rows$rank_across_listed_outcomes, rows$finding), ]
}))
save(annual, "annual_anatomical_findings")
for (field in names(annual_fields)) {
  rows <- annual[annual$variable == field, ]
  ref <- annual_ref[annual_ref$outcome == field, ]
  stopifnot(nrow(ref) == 1, sum(rows$present) == ref$present, sum(rows$absent) == ref$absent,
            sum(rows$unknown) == ref$unknown, sum(rows$assessable) == ref$evaluable)
}

# Positive eyes only. No adjusted model or comparison of prognosis is fitted.
pos <- data[data$commotio_status == "present", ]
stopifnot(nrow(pos) == 9, all(pos$ogi == 0), length(unique(pos$patient_id)) == nrow(pos),
          all(pos$removed == 0), all(pos$va6_type == "chart"), all(is.finite(pos$va6_decimal)),
          all(pos$poor6m == as.integer(pos$va6_decimal <= 0.1)))
va_context <- function(va, label) {
  q <- quantile(va[is.finite(va)], c(.25, .5, .75), type = 7, names = FALSE)
  data.frame(assessment = label, commotio_positive_eyes = nrow(pos), annual_or_6m_numeric_eyes = sum(is.finite(va)),
             missing_numeric_eyes = sum(!is.finite(va)), median_logmar = q[2], q1_logmar = q[1], q3_logmar = q[3])
}
vision <- rbind(va_context(pos$va6_logmar, "4–8 months"), va_context(pos$va12_logmar, "10–14 months"))
save(vision, "commotio_positive_followup_vision")
decimal <- as.data.frame(table(pos$va6_decimal), stringsAsFactors = FALSE)
names(decimal) <- c("chart_decimal_bcva", "eyes")
decimal$chart_decimal_bcva <- as.numeric(as.character(decimal$chart_decimal_bcva))
save(decimal[order(decimal$chart_decimal_bcva), ], "commotio_positive_six_month_decimal")
save(data.frame(commotio_positive_eyes = nrow(pos), six_month_poor_composite = sum(pos$poor6m),
                six_month_bcva_decimal_ge_0_5 = sum(pos$va6_decimal >= .5),
                six_month_removed = sum(pos$removed_within6m_confirmed)),
     "commotio_positive_six_month_outcomes")
stopifnot(all(index$present + index$absent + index$unresolved == index$total_eyes),
          sum(clusters$eyes[clusters$group != "All"]) == 59)
writeLines(capture.output(sessionInfo()), file.path(output, "R_session.txt"))
message("Verified the input, definite clinical ratings, eye and patient counts, and annual totals.")
