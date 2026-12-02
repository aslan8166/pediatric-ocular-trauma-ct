# Descriptive BCVA groups for six months and one year. Band assignment uses
# chart decimals as recorded; the numeric surrogates for off-chart vision
# are not converted back into chart decimals.
acuity_band_labels <- c("decimal <= 0.1", "0.1 < decimal < 0.5", "decimal >= 0.5")

acuity_band <- function(decimal, method, logmar) {
  chart <- method == "chart"
  low <- method == "low_vision"
  stopifnot(!anyNA(method), all(chart | low), all(is.finite(logmar)),
            all(is.finite(decimal[chart])), all(decimal[chart] > 0),
            all(logmar[low] %in% c(1.9, 2.3, 2.7, 3.0)))
  index <- rep(1L, length(decimal))
  index[chart & decimal > 0.1 & decimal < 0.5] <- 2L
  index[chart & decimal >= 0.5] <- 3L
  factor(index, levels = 1:3, labels = acuity_band_labels, ordered = TRUE)
}

# Two-sided, uncorrected Wilson score interval for a single eye-level
# proportion. Intervals are marginal, not simultaneous across categories.
wilson_percent <- function(k, n) {
  stopifnot(all(n > 0), all(k >= 0 & k <= n))
  p <- k / n
  z <- qnorm(0.975)
  divisor <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / divisor
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / divisor
  data.frame(percent = 100 * p, ci95_low_percent = 100 * pmax(0, center - half),
             ci95_high_percent = 100 * pmin(1, center + half))
}
