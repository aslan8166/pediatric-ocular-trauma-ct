# model/ klasöründe çalıştırılır. Modeli kurgusal gözlerden yeniden uyarlar.
demo <- read.csv("synthetic_eyes.csv", na.strings = c("", "NA"), stringsAsFactors = FALSE)
stopifnot(!anyNA(demo$eye_id), !anyDuplicated(demo$eye_id),
          all(startsWith(demo$eye_id, "SIM_E")), all(startsWith(demo$patient_id, "SIM_C")))
demo$ots_worse10 <- (100 - demo$ots_raw) / 10
eligible <- with(demo, removed == 0 & is.finite(va6_logmar) & is.finite(ots_raw) & is.finite(ct6))
all_matched <- demo[eligible, ]
chart_only <- all_matched[all_matched$va6_type == "chart", ]

demo_fit <- function(cohort, cohort_name, seed, draws = 10000L) {
  predictors <- list(OTS = va6_logmar ~ ots_worse10,
                     OTS_BT6 = va6_logmar ~ ots_worse10 + ct6)
  ids <- unique(cohort$patient_id)
  # Aynı çocuğun tüm gözleri eğitim kümesinden birlikte ayrılır.
  held_out <- lapply(ids, function(child) which(cohort$patient_id == child))
  fits <- lapply(predictors, lm, data = cohort)
  rows <- lapply(names(predictors), function(label) {
    est <- numeric(nrow(cohort))
    for (test in held_out) {
      train_fit <- lm(predictors[[label]], data = cohort[-test, , drop = FALSE])
      est[test] <- predict(train_fit, newdata = cohort[test, , drop = FALSE])
    }
    error <- est - cohort$va6_logmar
    data.frame(kohort = cohort_name, model = label, goz = nrow(cohort), cocuk = length(ids),
               R2 = summary(fits[[label]])$r.squared,
               CV_MAE = mean(abs(error)), CV_RMSE = sqrt(mean(error ^ 2)))
  })
  # Her çekilen çocuk tüm gözleriyle, tekrar seçildiyse seçim sayısı kadar alınır.
  x <- model.matrix(fits$OTS_BT6)
  y <- cohort$va6_logmar
  set.seed(seed)
  boot_beta <- replicate(draws, {
    samples <- sample.int(length(held_out), length(held_out), replace = TRUE)
    idx <- unlist(held_out[samples], use.names = FALSE)
    lm.fit(x[idx, , drop = FALSE], y[idx])$coefficients["ct6"]
  })
  valid <- is.finite(boot_beta)
  if (!any(valid)) stop("Geçerli bootstrap örneklemi elde edilemedi.")
  ci <- unname(quantile(boot_beta[valid], c(0.025, 0.975)))
  list(metrics = do.call(rbind, rows),
       beta = data.frame(kohort = cohort_name, beta_BT6 = unname(coef(fits$OTS_BT6)["ct6"]),
                         alt_95 = ci[1], ust_95 = ci[2], gecerli_cekilis = sum(valid)))
}
all_demo <- demo_fit(all_matched, "Tam eşleşme", 2026110701L)
chart_demo <- demo_fit(chart_only, "Eşel alt grubu", 2026110702L)
cat("YAPAY VERİ — eğitim amaçlı model sonuçları\n")
print(rbind(all_demo$metrics, chart_demo$metrics), row.names = FALSE, digits = 4)
print(rbind(all_demo$beta, chart_demo$beta), row.names = FALSE, digits = 4)
