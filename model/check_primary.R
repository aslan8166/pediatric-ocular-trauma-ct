# Çalışma dizini: model/. Girdi: primary_aggregates.csv, 42 gözün tek satırlık özeti.
g <- read.csv("primary_aggregates.csv", check.names = FALSE)
alanlar <- c("n", "sum_w", "sum_c", "sum_y", "sum_ww", "sum_wc", "sum_cc",
             "sum_wy", "sum_cy", "sum_yy", "ots_cv_sae", "ots_cv_sse",
             "ots_ct6_cv_sae", "ots_ct6_cv_sse")
stopifnot(nrow(g) == 1L, all(alanlar %in% names(g)),
          all(is.finite(unlist(g[alanlar]))), g$n > 3)

# X sütunları: sabit, w = (100 − OTS)/10, c = BT6. y = 4–8 ay logMAR.
xtx <- with(g, matrix(c(n, sum_w, sum_c,
                        sum_w, sum_ww, sum_wc,
                        sum_c, sum_wc, sum_cc), nrow = 3, byrow = TRUE))
xty <- with(g, c(sum_y, sum_wy, sum_cy))

model_ozeti <- function(ix, etiket, mutlak_hata_toplami, hata_kareleri_toplami) {
  beta <- solve(xtx[ix, ix], xty[ix])
  hata_kare <- g$sum_yy - sum(beta * xty[ix])
  toplam_kare <- g$sum_yy - g$sum_y ^ 2 / g$n
  data.frame(model = etiket, goz = g$n, R2 = 1 - hata_kare / toplam_kare,
             beta_BT6 = if (length(ix) == 3) beta[3] else NA_real_,
             CV_MAE = mutlak_hata_toplami / g$n,
             CV_RMSE = sqrt(hata_kareleri_toplami / g$n))
}
sonuc <- rbind(model_ozeti(1:2, "OTS", g$ots_cv_sae, g$ots_cv_sse),
               model_ozeti(1:3, "OTS + BT6", g$ots_ct6_cv_sae, g$ots_ct6_cv_sse))
print(sonuc, row.names = FALSE, digits = 6)
# Karşılaştırma değerleri, 25 Kasım 2026 ana analiz arşivinin
# primary_continuous/coefficients.csv ve model_performance.csv dosyalarındandır.
beklenen <- c(0.631115275455661, 0.711808839508676, 0.291957969614220,
              0.318068517305245, 0.304668395178044, 0.469115459399152, 0.426978027880481)
hesaplanan <- c(sonuc$R2, sonuc$beta_BT6[2], sonuc$CV_MAE, sonuc$CV_RMSE)
if (g$n != 42 || max(abs(hesaplanan - beklenen)) > 1e-9) {
  stop("Hesaplanan örneklem veya ölçüler tez referanslarından farklı.")
}
cat("Tez referansıyla eşleşti: 42 göz, iki R², BT6 katsayısı ve dört hata ölçüsü.\n")
cat("β ve R² çapraz çarpımlardan, CV hataları çocuk dışarıda bırakılarak elde edilen hata toplamlarından hesaplandı.\n")
