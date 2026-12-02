# Kullanım: Rscript BT8_kesirleri.R <analiz CSV dosyası> <çıktı klasörü>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
d <- read.csv(args[1], na.strings = c("", "NA"))
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
all_eyes <- subset(d, is.na(ots_raw), select = c(eye_id, patient_id, ots_raw, ct6, ct8,
                                                 va6_logmar, va6_type, poor6m, removed))
eligible <- subset(all_eyes, is.finite(ct8))
stopifnot(nrow(all_eyes) == 15L, nrow(eligible) == 13L,
          all(is.finite(eligible$va6_logmar)), all(eligible$removed == 0L),
          sum(eligible$poor6m) == 3L)
tab <- do.call(rbind, lapply(sort(unique(eligible$ct8)), function(score) {
  eyes <- eligible[eligible$ct8 == score, ]
  data.frame(BT8 = score, n = nrow(eyes), key_secondary = sum(eyes$poor6m),
             fraction = paste0(sum(eyes$poor6m), "/", nrow(eyes)),
             Goz_ID = paste(eyes$eye_id, collapse = ", "))
}))
stopifnot(identical(tab$fraction, c("0/3", "0/6", "2/2", "1/2")))
write.csv(tab, file.path(out, "Sekil_05C_BT8_kesirleri.csv"), row.names = FALSE)
write.csv(eligible, file.path(out, "Sekil_05C_uygun_gozler.csv"), row.names = FALSE, na = "")
write.csv(all_eyes, file.path(out, "Sekil_05C_OTS_hesaplanamayan_gozler.csv"), row.names = FALSE, na = "")
