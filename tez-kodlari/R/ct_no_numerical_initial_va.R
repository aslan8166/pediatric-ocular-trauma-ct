# Exploratory, post hoc subgroup analysis of the verified Sel7n tez study data.
# Usage: Rscript ct_no_numerical_initial_va.R package_directory results
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript ct_no_numerical_initial_va.R package_directory results")
}
root <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(out)) stop("Cannot create results directory")
file <- file.path(root, "data", "analysis.csv")
stopifnot(file.exists(file),
          unname(tools::md5sum(file)) == "1a133a232ddb125ccb482d39ce93a4a0")
data <- read.csv(file, na.strings = c("", "NA"), stringsAsFactors = FALSE,
                 fileEncoding = "UTF-8")
stopifnot(nrow(data) == 59L, length(unique(data$patient_id)) == 58L,
          !anyDuplicated(data$eye_id), !anyNA(data$patient_id))
write_result <- function(table, name) {
  write.csv(table, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}

# Use the actual clinical data availability, which includes qualitative VA entries.
no_initial <- data[is.na(data$initial_logmar), ]
stopifnot(all(no_initial$initial_va_type == "unavailable"),
          all(is.na(no_initial$ots_raw)),
          all(complete.cases(no_initial[c("ct6", "ct8", "poor6m", "va6_logmar")])),
          all(no_initial$removed_within6m_confirmed == 0L),
          all(no_initial$poor6m == as.integer(no_initial$va6_logmar >= 1)),
          all(no_initial$ct8 == no_initial$ct6 + no_initial$d7 + no_initial$d8))
no_initial <- no_initial[order(no_initial$patient_id, no_initial$eye_id), ]
n_patient <- function(group) length(unique(group$patient_id))

flag_yes <- no_initial$initial_va_unobtainable_flag %in% 1L
strict <- no_initial[flag_yes, ]
one_low <- no_initial[!duplicated(no_initial$patient_id), ]
one_high <- no_initial[!duplicated(no_initial$patient_id, fromLast = TRUE), ]
chart <- no_initial[no_initial$va6_type == "chart", ]
groups <- list(full_subgroup = no_initial, one_eye_lowest_id = one_low,
               one_eye_highest_id = one_high, chart_outcome_only = chart,
               explicit_unobtainable_flag_yes = strict)

cohort <- function(group, name) {
  data.frame(sample = name, eyes = nrow(group), children = n_patient(group),
             ots_available = sum(!is.na(group$ots_raw)),
             pots_available = sum(!is.na(group$pots_raw)),
             open_globe = sum(group$ogi == 1), closed_globe = sum(group$ogi == 0),
             retained_eyes = sum(group$removed_within6m_confirmed == 0),
             eye_removal_within_6m = sum(group$removed_within6m_confirmed == 1),
             poor6m_eyes = sum(group$poor6m), poor6m_children = n_patient(group[group$poor6m == 1, ]),
             chart_outcomes = sum(group$va6_type == "chart"),
             assigned_low_vision_outcomes = sum(group$va6_type == "low_vision"),
             median_logmar = median(group$va6_logmar),
             q1_logmar = unname(quantile(group$va6_logmar, .25)),
             q3_logmar = unname(quantile(group$va6_logmar, .75)),
             d7_present = sum(group$d7 == 1), d8_present = sum(group$d8 == 1))
}
write_result(do.call(rbind, Map(cohort, groups, names(groups))), "cohort_profiles")

score_table <- function(group, score, group_name) {
  do.call(rbind, lapply(sort(unique(group[[score]])), function(value) {
    x <- group[group[[score]] == value, ]
    data.frame(sample = group_name, ct_score = toupper(score), score_value = value,
               eyes = nrow(x), children = n_patient(x),
               poor6m = sum(x$poor6m), other6m = sum(x$poor6m == 0),
               median_logmar = median(x$va6_logmar),
               min_logmar = min(x$va6_logmar), max_logmar = max(x$va6_logmar))
  }))
}
score_tables <- list()
rank_correlations <- list()
for (name in names(groups)) {
  group <- groups[[name]]
  for (score in c("ct6", "ct8")) {
    key <- paste(name, score)
    score_tables[[key]] <- score_table(group, score, name)
    rank_correlations[[key]] <- data.frame(sample = name, ct_score = toupper(score),
        eyes = nrow(group), children = n_patient(group), poor6m = sum(group$poor6m),
        spearman_rho = cor(group[[score]], group$va6_logmar, method = "spearman"))
  }
}
write_result(do.call(rbind, score_tables), "outcomes_by_observed_score")
write_result(do.call(rbind, rank_correlations), "continuous_associations")

# Check the availability flag against the qualitative source field (aggregate only).
raw <- trimws(tolower(no_initial$initial_raw))
qualitative <- raw == "iot"
source_label <- rep(NA_character_, length(raw))
source_label[qualitative] <- "Qualitative IOT entry"
source_label[grepl("^değerlendirilemedi", raw)] <- "Recorded unassessable"
source_label[raw == "belirtilmemiş"] <- "Unspecified"
flag <- ifelse(is.na(no_initial$initial_va_unobtainable_flag), "Blank",
               ifelse(flag_yes, "Yes", "No"))
stopifnot(!anyNA(source_label), nrow(no_initial) == 11L, n_patient(no_initial) == 10L,
          nrow(strict) == 6L, sum(qualitative) == 5L,
          sum(no_initial$poor6m) == 2L, sum(no_initial$d7) == 1L, sum(no_initial$d8) == 0L)
t <- as.data.frame(table(source_entry = source_label, explicit_unobtainable_flag = flag),
                   stringsAsFactors = FALSE)
names(t)[3] <- "eyes"
write_result(t[t$eyes > 0L, ], "source_availability")
writeLines(c(R.version.string, "Analysis uses base R and bundled tools and utils."),
           file.path(out, "R_version.txt"))
