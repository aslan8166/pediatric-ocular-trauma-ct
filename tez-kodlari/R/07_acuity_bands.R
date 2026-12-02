# Rscript --vanilla R/07_acuity_bands.R package_directory
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".")
out <- file.path(root, "results", "acuity_bands")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "acuity_band_definitions.R"), local = TRUE)
d <- read.csv(file.path(root, "data", "analysis.csv"), na.strings = c("", "NA"))
save_table <- function(x, filename) write.csv(x, file.path(out, filename), row.names = FALSE, na = "")

retained <- d$removed == 0 & is.finite(d$va6_logmar)
matched <- retained & is.finite(d$ots_raw) & is.finite(d$ct6)
open <- d$ogi == 1
stopifnot(!anyNA(d[, c("eye_id", "removed", "ogi", "poor6m")]), !anyDuplicated(d$eye_id))
six_month_groups <- list("All retained eyes" = retained,
                         "Matched OTS and CT6" = matched,
                         "Retained open-globe eyes" = retained & open,
                         "Retained closed-globe eyes" = retained & !open)
six_month <- do.call(rbind, lapply(names(six_month_groups), function(group) {
  eyes <- d[six_month_groups[[group]], ]
  band <- with(eyes, acuity_band(va6_decimal, va6_type, va6_logmar))
  counts <- as.integer(table(band))
  stopifnot(all((band == acuity_band_labels[1]) == (eyes$poor6m == 1)))
  data.frame(group = group, band = acuity_band_labels, eyes = counts,
             denominator = nrow(eyes), wilson_percent(counts, nrow(eyes)))
}))
save_table(six_month, "six_month_bcva_bands.csv")

boundary <- function(include, group) {
  x <- d[include, ]
  data.frame(group = group, total_eyes = nrow(x), removed = sum(x$removed),
             exactly_0_1 = sum(x$va6_decimal == 0.1, na.rm = TRUE),
             exactly_0_5 = sum(x$va6_decimal == 0.5, na.rm = TRUE),
             composite_inclusive = sum(x$poor6m),
             composite_strict = sum(x$removed_within6m_confirmed == 1 | x$va6_logmar > 1, na.rm = TRUE))
}
checks <- rbind(boundary(rep(TRUE, nrow(d)), "Full cohort"), boundary(matched, "Matched OTS and CT6"),
                boundary(open, "All open-globe eyes"), boundary(!open, "All closed-globe eyes"))
save_table(checks, "boundary_and_removal_counts.csv")
removed <- d[open & d$removed_within6m_confirmed == 1, ]
open_retained_low <- sum(d$poor6m[open & retained])
open_events <- sum(d$poor6m[open])
stopifnot(open_events == open_retained_low + nrow(removed))
save_table(data.frame(eyes = sum(open), retained_low = open_retained_low,
                      removed = nrow(removed), removed_Goz_ID = paste(removed$eye_id, collapse = ", "),
                      composite_events = open_events, wilson_percent(open_events, sum(open))),
           "open_globe_secondary_outcome.csv")
writeLines(c(R.version.string, R.version$platform), file.path(out, "R_version.txt"))
