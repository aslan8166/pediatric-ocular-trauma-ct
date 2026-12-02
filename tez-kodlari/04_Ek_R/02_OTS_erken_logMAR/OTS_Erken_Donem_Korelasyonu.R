# OTS ham puanı ve travma sonrası 4–8. ay EİDGK (logMAR)
# Kullanım: Rscript OTS_Erken_Donem_Korelasyonu.R Selin_Final_R_Analysis.zip
# Arşivdeki Selin_R/data/analysis.csv dosyası da doğrudan girdi olarak verilebilir.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else file.choose()
if (grepl("\\.zip$", path, ignore.case = TRUE)) {
  path <- unzip(path, files = "Selin_R/data/analysis.csv", exdir = tempdir())
}
data <- read.csv(path, na.strings = c("", "NA"), stringsAsFactors = FALSE)
eligible <- with(data, removed == 0 & is.finite(ots_raw) & is.finite(ct6) &
                   is.finite(va6_logmar))
eyes <- data[eligible, ]
stopifnot(nrow(eyes) == 42L, !anyDuplicated(eyes$eye_id), !anyNA(eyes$patient_id))
clusters <- split(seq_len(nrow(eyes)), eyes$patient_id)
stopifnot(length(clusters) == 42L)
test <- cor.test(eyes$ots_raw, eyes$va6_logmar, method = "spearman", exact = FALSE,
                 alternative = "two.sided")

# Tablo 14'te aynı 42 gözün BT6–OTS satırı için kullanılan çocuk örneklemeleri.
set.seed(2026110402L)
bootstrap <- replicate(2000L, {
  picked <- sample.int(length(clusters), length(clusters), replace = TRUE)
  idx <- unlist(clusters[picked], use.names = FALSE)
  if (length(unique(eyes$ots_raw[idx])) < 2L || length(unique(eyes$va6_logmar[idx])) < 2L)
    NA_real_
  else
    cor(eyes$ots_raw[idx], eyes$va6_logmar[idx], method = "spearman")
})
valid <- is.finite(bootstrap)
stopifnot(sum(valid) >= 0.9 * length(bootstrap))
interval <- quantile(bootstrap[valid], c(0.025, 0.975), type = 7, names = FALSE)
result <- data.frame(eyes = nrow(eyes), children = length(clusters),
                     open_globe = sum(eyes$ogi == 1), closed_globe = sum(eyes$ogi == 0),
                     rho = unname(test$estimate), ci_low = interval[1], ci_high = interval[2],
                     p_two_sided = test$p.value, valid_bootstrap = sum(valid))
print(result, digits = 9, row.names = FALSE)
if (length(args) >= 2L) {
  write.csv(result, args[2], row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
