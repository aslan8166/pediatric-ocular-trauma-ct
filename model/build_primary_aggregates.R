# Rscript --vanilla build_primary_aggregates.R /yol/analysis.csv /yol/yeni_ozet.csv
# Yayınlanabilir tek satırlık özeti yetkili girdiden üretir.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("İki yol verin: kaynak analysis.csv ve yeni çıktı CSV.")
if (file.exists(args[2])) stop("Çıktı dosyası zaten var. Yeni bir ad kullanın.")
d <- read.csv(args[1], na.strings = c("", "NA"), stringsAsFactors = FALSE)
stopifnot(!anyNA(d$eye_id), !anyDuplicated(d$eye_id))
eligible <- with(d, removed == 0 & is.finite(va6_logmar) & is.finite(ots_raw) & is.finite(ct6))
matched <- d[which(eligible), , drop = FALSE]
stopifnot(!anyNA(matched$patient_id), nrow(matched) > 3L)
w <- (100 - matched$ots_raw) / 10
c_score <- matched$ct6
y <- matched$va6_logmar
s <- data.frame(n = length(y), sum_w = sum(w), sum_c = sum(c_score), sum_y = sum(y),
                sum_ww = sum(w*w), sum_wc = sum(w*c_score), sum_cc = sum(c_score*c_score),
                sum_wy = sum(w*y), sum_cy = sum(c_score*y), sum_yy = sum(y*y))
x <- cbind(sabit = 1, w = w, c_score = c_score)
for (label in c("ots", "ots_ct6")) {
  cols <- if (label == "ots") 1:2 else 1:3
  design <- x[, cols, drop = FALSE]
  prediction <- numeric(length(y))
  for (child in unique(matched$patient_id)) {
    test <- matched$patient_id == child
    fit <- lm.fit(design[!test, , drop = FALSE], y[!test])
    if (fit$rank != ncol(design)) stop("Çapraz doğrulamada tasarım matrisi tekil.")
    prediction[test] <- design[test, , drop = FALSE] %*% fit$coefficients
  }
  errors <- prediction - y
  s[[paste0(label, "_cv_sae")]] <- sum(abs(errors))
  s[[paste0(label, "_cv_sse")]] <- sum(errors^2)
}
write.csv(s, args[2], row.names = FALSE)
