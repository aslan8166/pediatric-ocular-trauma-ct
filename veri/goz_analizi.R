# Girdi: aynı klasördeki goz_analizi.csv. R'nin standart kurulumu yeterlidir.
d <- read.csv("goz_analizi.csv", na.strings = c("", "NA"), stringsAsFactors = FALSE)
fields <- c("ots_raw", "bt6", "erken_logmar", "temel_ikincil")
stopifnot(identical(names(d), fields), !anyNA(d$temel_ikincil),
          all(d$temel_ikincil %in% 0:1), all(na.omit(d$bt6) %in% 0:6),
          all(na.omit(d$ots_raw) >= 0 & na.omit(d$ots_raw) <= 100))

# İki model aynı gözlere uydurulur. Bu sürümde gözü alınan olgunun erken
# logMAR ölçümü eksiktir ve kendisi yalnızca ikili sonuca katkı verir.
usable <- with(d, is.finite(ots_raw) & is.finite(bt6) & is.finite(erken_logmar))
m <- d[usable, , drop = FALSE]
m$ots_kotu10 <- (100 - m$ots_raw) / 10
forms <- list(OTS = erken_logmar ~ ots_kotu10,
              OTS_BT6 = erken_logmar ~ ots_kotu10 + bt6)
fits <- lapply(forms, lm, data = m)
# Özgün kayıtlarla denetlendi: 42 uygun gözün her biri farklı bir çocuğa ait.
# Bu kohortta bir gözün çıkarılması bir çocuğun çıkarılmasına eşdeğerdir.
# Tüm 59 gözde bu eşdeğerlik geçerli değildir.
child_rows <- seq_len(nrow(m))

# Her çocuk için iki modeli kalan çocuklarda yeniden uydur.
metric <- function(label) {
  pred <- numeric(nrow(m))
  for (test in child_rows) {
    fit <- lm(forms[[label]], data = m[-test, , drop = FALSE])
    pred[test] <- predict(fit, newdata = m[test, , drop = FALSE])
  }
  error <- pred - m$erken_logmar
  data.frame(model = label, R2 = summary(fits[[label]])$r.squared,
             CV_MAE = mean(abs(error)), CV_RMSE = sqrt(mean(error ^ 2)))
}
performance <- do.call(rbind, lapply(names(forms), metric))
bt6_beta <- unname(coef(fits$OTS_BT6)["bt6"])

# Uygun kohortta tek göz/çocuk olduğu için çocuk düzeyinde bootstrap satırlardan yapılır.
set.seed(2026110701L)
x <- model.matrix(fits$OTS_BT6)
y <- m$erken_logmar
boot_beta <- replicate(10000L, {
  sample_children <- sample.int(length(child_rows), length(child_rows), replace = TRUE)
  idx <- child_rows[sample_children]
  lm.fit(x[idx, , drop = FALSE], y[idx])$coefficients["bt6"]
})
valid <- is.finite(boot_beta)
stopifnot(any(valid))
interval <- unname(quantile(boot_beta[valid], c(0.025, 0.975)))

# 4–8 ayda ondalık görme ≤0,1 veya gözün alınması. Payda her tabakada
# BT6'sı bilinen tüm gözlerdir. Göz düzeyinde Wilson güven aralığı.
bin_summary <- function(idx, group) {
  n <- length(idx)
  events <- sum(d$temel_ikincil[idx])
  p <- events / n
  z <- qnorm(0.975)
  den <- 1 + z^2/n
  mid <- (p + z^2/(2*n)) / den
  radius <- z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / den
  data.frame(BT6 = group, goz = n, olay = events, yuzde = 100*p,
             alt95_yuzde = 100*(mid-radius), ust95_yuzde = 100*(mid+radius))
}
secondary <- rbind(bin_summary(which(d$bt6 < 2), "0–1"), bin_summary(which(d$bt6 >= 2), "≥2"))
cat(sprintf("Kaynak örneklem: %d göz. Birincil analiz: %d göz (özgün kayıtta 42 ayrı çocuk).\n",
            nrow(d), nrow(m)))
print(performance, row.names = FALSE, digits = 6)
cat(sprintf("Düzeltilmiş BT6 katsayısı: %+.6f logMAR/puan.\n", bt6_beta))
cat(sprintf("Çocuk düzeyi bootstrap %%95 GA: [%.4f, %.4f] (%d geçerli çekiliş).\n",
            interval[1], interval[2], sum(valid)))
cat("Tez arşivinde %95 GA [-0.0132, 0.4769]. Satırlar karıştırıldığı için sabit tohumla seçilen örneklemler değişir.\n")
paired <- with(d, is.finite(bt6) & is.finite(erken_logmar))
rho <- cor(d$bt6[paired], d$erken_logmar[paired], method = "spearman")
cat(sprintf("BT6 ve 4–8 ay logMAR: %d gözde Spearman rho = %.4f.\n", sum(paired), rho))
cat("Temel ikincil sonuç, BT6 düzeyine göre:\n")
print(secondary, row.names = FALSE, digits = 5)

# 25 Kasım tez arşivinin kayıtlı değerleri. R² ve CV hata ölçüleri bir
# önceki aşamada göz düzeyindeki veriden yeniden hesaplanmıştır.
ref <- c(0.631115275455661, 0.711808839508676, 0.291957969614220,
         0.318068517305245, 0.304668395178044, 0.469115459399152, 0.426978027880481)
actual <- c(performance$R2, bt6_beta, performance$CV_MAE, performance$CV_RMSE)
match_ref <- nrow(d) == 59 && nrow(m) == 42 && sum(paired) == 55 &&
  abs(rho - 0.588996448169856) <= 1e-9 && sum(is.finite(d$bt6)) == 55 &&
  all(secondary$goz == c(45,10)) && all(secondary$olay == c(3,7)) &&
  max(abs(actual-ref)) <= 1e-9
if (!match_ref) stop("Tez referansıyla farklılık var; örneklem ve sayısal sonuçları inceleyin.")
cat("Tez ile eşleşti: örneklem, R², BT6 katsayısı, MAE, RMSE, Spearman rho ve iki BT6 grubunun olay sayıları.\n")
