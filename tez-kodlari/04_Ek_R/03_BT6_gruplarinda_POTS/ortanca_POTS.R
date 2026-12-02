# Kullanım: Rscript ortanca_POTS.R Selin_R/data/analysis.csv cikti_klasoru
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
eyes <- read.csv(args[1], na.strings = c("", "NA"), fileEncoding = "UTF-8")
matched <- subset(eyes, pots_eligible == 1 & is.finite(pots_raw) & is.finite(ct6))
stopifnot(!anyDuplicated(matched$eye_id), nrow(matched) == 22L)
by_score <- split(matched, matched$ct6)
summary_table <- do.call(rbind, lapply(by_score, function(group) {
  data.frame(BT6 = unique(group$ct6), goz_sayisi = nrow(group),
             ortanca_POTS = median(group$pots_raw))
}))
dir.create(args[2], showWarnings = FALSE, recursive = TRUE)
write.csv(summary_table, file.path(args[2], "ortanca_POTS.csv"), row.names = FALSE)
detail <- matched[order(matched$ct6, matched$eye_id), c("eye_id","ct6","pots_raw")]
write.csv(detail, file.path(args[2], "goz_duzeyinde_kontrol.csv"), row.names = FALSE)
