# Tek başına çalıştırmak için: Rscript --vanilla aggregate/analyze.R
# webR veya R konsolunda: üç dosyayı aynı klasöre koyun ve source("analyze.R") çağırın.
# analytic_results nesnesi yuvarlanmamış sayısal sonuçları içerir.

locate_count_tables <- function() {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  paths <- c(".", "aggregate")
  if (length(script_arg)) paths <- c(paths, dirname(sub("^--file=", "", script_arg[1])))
  for (path in unique(paths)) {
    if (all(file.exists(file.path(path, c("bt6_risk_counts.csv", "va_band_counts.csv"))))) {
      return(path)
    }
  }
  stop("bt6_risk_counts.csv ile va_band_counts.csv aynı klasörde bulunmalıdır.")
}

wilson_percent <- function(events, total) {
  z <- qnorm(0.975)
  p <- events / total
  denom <- 1 + z^2 / total
  center <- (p + z^2 / (2 * total)) / denom
  half_width <- (z / denom) * sqrt(p * (1 - p) / total + z^2 / (4 * total^2))
  data.frame(percent = 100 * p, lower = 100 * pmax(0, center - half_width),
             upper = 100 * pmin(1, center + half_width))
}

aggregate_analysis <- function(path) {
  risk <- read.csv(file.path(path, "bt6_risk_counts.csv"), stringsAsFactors = FALSE)
  va <- read.csv(file.path(path, "va_band_counts.csv"), stringsAsFactors = FALSE)
  whole_counts <- function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x == floor(x))
  stopifnot(identical(names(risk), c("bt6_group", "events", "nonevents")),
            identical(names(va), c("group", "band", "eyes", "total")),
            nrow(risk) == 2, setequal(risk$bt6_group, c("0-1", "2+")),
            whole_counts(risk$events), whole_counts(risk$nonevents),
            whole_counts(va$eyes), whole_counts(va$total), all(va$total > 0))
  risk$total <- risk$events + risk$nonevents
  stopifnot(all(risk$total > 0), sum(risk$events) > 0, sum(risk$nonevents) > 0)
  groups <- c("all_retained", "matched_ots_bt6", "open_retained", "closed_retained")
  bands <- c("low", "middle", "high")
  stopifnot(nrow(va) == length(groups) * length(bands), setequal(va$group, groups),
            setequal(va$band, bands), !anyDuplicated(va[c("group", "band")]))
  for (group in groups) {
    rows <- va[va$group == group, ]
    stopifnot(length(unique(rows$total)) == 1L, sum(rows$eyes) == rows$total[1])
  }
  risk <- risk[match(c("0-1", "2+"), risk$bt6_group), ]
  va <- va[order(match(va$group, groups), match(va$band, bands)), ]
  contingency <- as.matrix(risk[, c("events", "nonevents")])
  list(bt6 = cbind(risk, wilson_percent(risk$events, risk$total)),
       fisher_p = unname(fisher.test(contingency, alternative = "two.sided")$p.value),
       va = cbind(va, wilson_percent(va$eyes, va$total)))
}

print_aggregate_results <- function(x) {
  fmt <- function(n, digits = 1L) {
    formatC(n, digits = digits, format = "f", decimal.mark = ",")
  }
  format_row <- function(label, event, total, percent, lower, upper) {
    sprintf("%s  %d/%d  %s%%  [ %s – %s ]", label, event, total,
            fmt(percent), fmt(lower), fmt(upper))
  }
  risk <- x$bt6
  cat("Temel ikincil sonuç · 4–8 ayda ondalık EİDGK ≤0,1 veya ilk altı ayda gözün alınması\n")
  cat("BT6     Olay/Göz   Yüzde   [%95 Wilson GA]\n")
  cat(format_row(c("0–1 ", "≥2  "), risk$events, risk$total, risk$percent,
                 risk$lower, risk$upper), sep = "\n")
  cat("İki yönlü Fisher kesin testi (keşifsel), p =", fmt(x$fisher_p, 7L), "\n")
  cat("\n4–8 ay görme keskinliği · Gözün korunduğu olgular\n")
  groups <- c(all_retained = "Tüm korunan gözler", matched_ots_bt6 = "OTS ve BT6 değerlendirilebilen",
              open_retained = "Açık glob", closed_retained = "Kapalı glob")
  bands <- c(low = "≤0,1", middle = ">0,1 ve <0,5", high = "≥0,5")
  v <- x$va
  for (group in names(groups)) {
    rows <- v[v$group == group, ]
    cat(groups[[group]], "\n")
    cat(format_row(unname(bands[rows$band]), rows$eyes, rows$total, rows$percent,
                   rows$lower, rows$upper), sep = "\n")
  }
}
analytic_results <- aggregate_analysis(locate_count_tables())
print_aggregate_results(analytic_results)
