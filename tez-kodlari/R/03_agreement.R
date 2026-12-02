#!/usr/bin/env Rscript
# Inter-reader agreement. Source workbooks remain unchanged.
# Base R implementation; all computations and 5,000-attempt cluster bootstrap in R.
# Original fixed seed retained for reproducibility; all latest independent ratings are reread.
options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args)) normalizePath(args[1], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)
out <- file.path(project, "results", "agreement")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project, "logs"), recursive = TRUE, showWarnings = FALSE)
atomic_csv <- function(x,file,...) {
 tmp <- tempfile(pattern=paste0(".",basename(file),"-"),tmpdir=dirname(file))
 utils::write.csv(x,tmp,...); stopifnot(file.rename(tmp,file)); invisible(NULL)
}
B <- 5000L
seed <- 2026110403L
set.seed(seed)
readers <- read.csv(file.path(project, "data", "readers_long.csv"), check.names = FALSE, na.strings = c("", "NA"))
stopifnot(!anyDuplicated(readers[c("eye_id", "reader")]))
stopifnot(all(c("eye_id", "patient_id", "reader") %in% names(readers)))
reader_order <- c("radiologist", "ophthalmologist")
stopifnot(setequal(unique(readers$reader), reader_order))
nominal_levels <- c("absent", "present", "uncertain")
binary_levels <- c("absent", "present")
findings <- c("shallow_ac", "gas", "lens_subluxation", "lens_dislocation", "aphakia", "iofb", "vh", "subretinal_suprachoroidal_hemorrhage", "choroidal_detachment", "retinal_detachment", "contour_loss", "scleral_discontinuity", "retrobulbar_hemorrhage", "tenting", "optic_nerve_abnormality", "optic_canal", "orbital_fracture", "eom_entrapment", "orbital_emphysema")
finding_labels <- c("Shallow/flat anterior chamber", "Intraocular gas", "Lens subluxation", "Lens dislocation", "Traumatic aphakia", "Intraocular foreign body", "Vitreous hemorrhage (presence)", "Subretinal/suprachoroidal hemorrhage", "Choroidal detachment", "Retinal detachment", "Globe contour loss", "Scleral discontinuity", "Retrobulbar hemorrhage/mass effect", "Globe tenting (<130 degrees)", "Optic nerve abnormality", "Optic canal involvement", "Orbital fracture", "Extraocular muscle entrapment", "Orbital emphysema")
variables <- c(paste0("ct_", findings), paste0("d", 1:8))
labels <- c(finding_labels, paste0("D", 1:8))
stopifnot(all(paste0(variables, "_agreement") %in% names(readers)))
r1 <- readers[readers$reader == reader_order[1], , drop = FALSE]
r2 <- readers[readers$reader == reader_order[2], , drop = FALSE]
stopifnot(setequal(r1$eye_id, r2$eye_id))
r1 <- r1[order(r1$eye_id), , drop = FALSE]
r2 <- r2[match(r1$eye_id, r2$eye_id), , drop = FALSE]
stopifnot(identical(r1$eye_id, r2$eye_id), identical(r1$patient_id, r2$patient_id))

# Each row of counts uses column-major contingency-table order: reader1 rows,
# reader2 columns. The fixed category set remains present in every resample.
agreement_metrics <- function(counts, levels, weighted = FALSE, specific = FALSE) {
  if (is.null(dim(counts))) counts <- matrix(counts, nrow = 1L)
  q <- length(levels)
  n <- rowSums(counts)
  po <- rowSums(counts[, 1L + (0:(q - 1L)) * (q + 1L), drop = FALSE]) / n
  rm <- vapply(seq_len(q), function(i) rowSums(counts[, i + (0:(q - 1L)) * q, drop = FALSE]), numeric(nrow(counts)))
  cm <- vapply(seq_len(q), function(j) rowSums(counts[, (j - 1L) * q + seq_len(q), drop = FALSE]), numeric(nrow(counts)))
  rm <- matrix(rm, nrow = nrow(counts), ncol = q)
  cm <- matrix(cm, nrow = nrow(counts), ncol = q)
  pe <- rowSums(rm * cm) / n^2
  kappa <- (po - pe) / (1 - pe)
  kappa[!is.finite(kappa) | abs(1 - pe) < 1e-12] <- NA_real_
  pooled <- (rm + cm) / (2 * n)
  pe_ac1 <- rowSums(pooled * (1 - pooled)) / (q - 1)
  ac1 <- (po - pe_ac1) / (1 - pe_ac1)
  ans <- cbind(agreement = po, kappa = kappa, ac1 = ac1)
  if (weighted) {
    weights <- 1 - abs(outer(seq_len(q), seq_len(q), "-")) / (q - 1)
    pwo <- as.vector(counts %*% as.vector(weights)) / n
    pwe <- rowSums((rm %*% weights) * cm) / n^2
    wk <- (pwo - pwe) / (1 - pwe)
    wk[!is.finite(wk) | abs(1 - pwe) < 1e-12] <- NA_real_
    ans <- cbind(ans, weighted_kappa = wk)
  }
  if (specific) {
    stopifnot(identical(levels, c("absent", "present")))
    denom_pos <- 2 * counts[, 4] + counts[, 2] + counts[, 3]
    denom_neg <- 2 * counts[, 1] + counts[, 2] + counts[, 3]
    pos <- ifelse(denom_pos > 0, 2 * counts[, 4] / denom_pos, NA_real_)
    neg <- ifelse(denom_neg > 0, 2 * counts[, 1] / denom_neg, NA_real_)
    ans <- cbind(ans, positive_agreement = pos, negative_agreement = neg)
  }
  ans
}

# Two-way mixed, single-measure, absolute-agreement ICC, ICC(A,1).
# Formula matches Koo & Li (2016) and Liljequist et al. (2019). The point
# formula also equals the random-reader absolute ICC; inference here concerns
# these two fixed readers, not a population of radiologists/ophthalmologists.
icc_metrics <- function(s) {
  if (is.null(dim(s))) s <- matrix(s, nrow = 1L)
  n <- s[, 1]; sx <- s[, 2]; sy <- s[, 3]
  sxx <- s[, 4]; syy <- s[, 5]; sxy <- s[, 6]
  grand <- (sx + sy) / (2 * n)
  sum_row_mean_sq <- (sxx + 2 * sxy + syy) / 4
  ms_rows <- 2 * (sum_row_mean_sq - n * grand^2) / (n - 1)
  ms_cols <- n * ((sx / n - grand)^2 + (sy / n - grand)^2)
  ss_error <- sxx + syy - 2 * sum_row_mean_sq - (sx^2 + sy^2) / n + 2 * n * grand^2
  ss_error[abs(ss_error) < 1e-10] <- 0
  ms_error <- ss_error / (n - 1)
  denom <- ms_rows + ms_error + 2 * (ms_cols - ms_error) / n
  icc <- (ms_rows - ms_error) / denom
  icc[n < 2 | abs(denom) < 1e-12 | !is.finite(icc)] <- NA_real_
  cbind(icc_absolute_single = icc, mean_absolute_difference = s[, 7] / n)
}

interpret_kappa <- function(x) {
  ifelse(is.na(x), "Not estimable", ifelse(x < 0, "Poor (<0)", ifelse(x <= .20, "Slight", ifelse(x <= .40, "Fair", ifelse(x <= .60, "Moderate", ifelse(x <= .80, "Substantial", "Almost perfect"))))))
}

ci_result <- function(estimate, boot) {
  finite <- is.finite(boot)
  n_valid <- sum(finite)
  status <- if (!is.finite(estimate)) "point_not_estimable" else if (n_valid < ceiling(.95 * B)) "withheld_under_95pct_finite" else if (diff(range(boot[finite])) < 1e-12) "withheld_degenerate_bootstrap" else "percentile"
  ci <- if (status == "percentile") unname(quantile(boot[finite], c(.025, .975), type = 7)) else c(NA_real_, NA_real_)
  # A percentile interval can still collapse with a nonconstant bootstrap
  # distribution if >97.5% of its mass is at one point; withhold it as well.
  if (status == "percentile" && abs(diff(ci)) < 1e-12) {
    ci[] <- NA_real_; status <- "withheld_collapsed_percentile"
  }
  data.frame(estimate = estimate, ci_low = ci[1], ci_high = ci[2], bootstrap_attempted = B, bootstrap_valid = n_valid, bootstrap_undefined = B - n_valid, ci_status = status)
}

# Unit checks use simple known contingency tables and independent ANOVA ICC.
u <- agreement_metrics(c(47, 1, 1, 1), binary_levels, specific = TRUE)
stopifnot(abs(u[1, "agreement"] - .96) < 1e-12,
          abs(u[1, "kappa"] - .4791666666666667) < 1e-12,
          abs(u[1, "ac1"] - .9566724436741768) < 1e-10,
          abs(u[1, "positive_agreement"] - .5) < 1e-12)
u0 <- agreement_metrics(c(50, 0, 0, 0), binary_levels, specific = TRUE)
stopifnot(is.na(u0[1, "kappa"]), u0[1, "ac1"] == 1, is.na(u0[1, "positive_agreement"]))
ut <- matrix(c(1, 0, 0, 1), 1)
stopifnot(agreement_metrics(ut, binary_levels, weighted = TRUE)[1, "weighted_kappa"] == 1)
icc_anova <- function(x, y) {
  z <- cbind(x, y); n <- nrow(z); k <- ncol(z)
  g <- mean(z); mr <- rowMeans(z); mc <- colMeans(z)
  msr <- k * sum((mr - g)^2) / (n - 1)
  msc <- n * sum((mc - g)^2) / (k - 1)
  mse <- sum((z - mr - rep(mc, each = n) + g)^2) / ((n - 1) * (k - 1))
  (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)
}
test_x <- c(0, 0, 1, 1, 2, 3); test_y <- c(0, 1, 1, 2, 2, 3)
test_stats <- c(length(test_x), sum(test_x), sum(test_y), sum(test_x^2), sum(test_y^2), sum(test_x * test_y), sum(abs(test_x - test_y)))
stopifnot(abs(icc_metrics(test_stats)[1, 1] - icc_anova(test_x, test_y)) < 1e-12)

all_results <- list(); all_tabs <- list(); all_pairs <- list(); pair_diagnostics <- list()
run_categorical <- function(variable, label, analysis, x, y, levels, weighted = FALSE, specific = FALSE, numeric_totals = FALSE) {
  keep <- !is.na(x) & !is.na(y) & x %in% levels & y %in% levels
  xx <- as.character(x[keep]); yy <- as.character(y[keep]); ids <- r1$patient_id[keep]
  eye_ids <- r1$eye_id[keep]
  q <- length(levels); clusters <- unique(ids); g <- length(clusters)
  if (!length(xx)) stop(paste("No paired ratings for", variable, analysis))
  cell <- match(xx, levels) + (match(yy, levels) - 1L) * q
  cluster_counts <- matrix(0, g, q^2)
  for (i in seq_along(xx)) cluster_counts[match(ids[i], clusters), cell[i]] <- cluster_counts[match(ids[i], clusters), cell[i]] + 1
  point_counts <- colSums(cluster_counts)
  sampled_cluster_counts <- t(rmultinom(B, g, rep(1 / g, g)))
  boot_counts <- sampled_cluster_counts %*% cluster_counts
  point <- agreement_metrics(point_counts, levels, weighted, specific)
  boot <- agreement_metrics(boot_counts, levels, weighted, specific)
  if (weighted) {
    # AC1 and nominal kappa are not the requested ordinal estimands.
    point <- point[, c("agreement", "weighted_kappa"), drop = FALSE]
    boot <- boot[, c("agreement", "weighted_kappa"), drop = FALSE]
  }
  if (numeric_totals) {
    nx <- as.numeric(xx); ny <- as.numeric(yy)
    individual_stats <- cbind(1, nx, ny, nx^2, ny^2, nx * ny, abs(nx - ny))
    cs <- rowsum(individual_stats, group = factor(ids, levels = clusters), reorder = FALSE)
    cs <- cs[match(clusters, rownames(cs)), , drop = FALSE]
    point <- cbind(point, icc_metrics(colSums(cs)))
    boot <- cbind(boot, icc_metrics(sampled_cluster_counts %*% cs))
  }
  key <- paste(variable, analysis, sep = "__")
  all_results[[key]] <<- do.call(rbind, lapply(colnames(point), function(metric) {
    cbind(data.frame(variable = variable, label = label, analysis = analysis, metric = metric, paired_eyes = length(xx), paired_patients = g, excluded_eyes = nrow(r1) - length(xx), category_count = q),
      ci_result(point[1, metric], boot[, metric]),
      data.frame(kappa_interpretation = if (metric %in% c("kappa", "weighted_kappa")) interpret_kappa(point[1, metric]) else NA_character_))
  }))
  tab <- expand.grid(radiologist = levels, ophthalmologist = levels, stringsAsFactors = FALSE)
  tab$count <- point_counts; tab$variable <- variable; tab$analysis <- analysis
  all_tabs[[key]] <<- tab[c("variable", "analysis", "radiologist", "ophthalmologist", "count")]
  all_pairs[[key]] <<- data.frame(eye_id = eye_ids, patient_id = ids, variable = variable, analysis = analysis, radiologist = xx, ophthalmologist = yy)
  uncertainty_pairs <- sum(!is.na(x) & !is.na(y) & (x == "uncertain" | y == "uncertain"))
  pair_diagnostics[[key]] <<- data.frame(variable = variable, label = label, analysis = analysis, total_eyes = nrow(r1), paired_eyes = length(xx), paired_patients = g, exact_agreements = sum(xx == yy), disagreements = sum(xx != yy), missing_either_reader = sum(is.na(x) | is.na(y)), pairs_with_explicit_uncertainty = uncertainty_pairs, excluded_for_uncertainty = if (analysis == "definite_binary") uncertainty_pairs else 0L, observed_categories_radiologist = paste(sort(unique(xx)), collapse = ";"), observed_categories_ophthalmologist = paste(sort(unique(yy)), collapse = ";"))
  invisible(NULL)
}

for (i in seq_along(variables)) {
  v <- variables[i]; x <- r1[[paste0(v, "_agreement")]]; y <- r2[[paste0(v, "_agreement")]]
  stopifnot(all(is.na(x) | x %in% nominal_levels), all(is.na(y) | y %in% nominal_levels))
  run_categorical(v, labels[i], "main_three_category", x, y, nominal_levels)
  run_categorical(v, labels[i], "definite_binary", x, y, binary_levels, specific = TRUE)
}
run_categorical("ct_vh_grade", "Vitreous hemorrhage grade", "ordinal_grade", r1$ct_vh_grade, r2$ct_vh_grade, as.character(0:3), weighted = TRUE)
run_categorical("ct6", "CT6 exact total", "exact_total", r1$ct6, r2$ct6, as.character(0:6), weighted = TRUE, numeric_totals = TRUE)
run_categorical("ct8", "CT8 exact total", "exact_total", r1$ct8, r2$ct8, as.character(0:8), weighted = TRUE, numeric_totals = TRUE)

results <- do.call(rbind, all_results); rownames(results) <- NULL
tabs <- do.call(rbind, all_tabs); rownames(tabs) <- NULL
pairs <- do.call(rbind, all_pairs); rownames(pairs) <- NULL
diagnostics <- do.call(rbind, pair_diagnostics); rownames(diagnostics) <- NULL
atomic_csv(results, file.path(out, "agreement_estimates.csv"), row.names = FALSE, na = "")
atomic_csv(tabs, file.path(out, "agreement_contingency_tables.csv"), row.names = FALSE, na = "")
atomic_csv(pairs, file.path(out, "agreement_paired_ratings.csv"), row.names = FALSE, na = "")
atomic_csv(diagnostics, file.path(out, "agreement_pair_diagnostics.csv"), row.names = FALSE, na = "")
frequency <- do.call(rbind, lapply(seq_along(variables), function(i) {
  v <- variables[i]
  do.call(rbind, lapply(reader_order, function(reader) {
    x <- readers[readers$reader == reader, paste0(v, "_agreement")]
    category <- c(nominal_levels, "missing")
    n <- c(vapply(nominal_levels, function(z) sum(x == z, na.rm = TRUE), integer(1)), sum(is.na(x)))
    data.frame(variable = v, label = labels[i], reader = reader, category = category, n = n, denominator = length(x), proportion = n / length(x))
  }))
}))
atomic_csv(frequency, file.path(out, "reader_rating_frequencies.csv"), row.names = FALSE, na = "")

# Wide tables for thesis drafting, with explicit CI status and paired denominator.
wide_table <- function(vars, analysis, metrics) {
  d <- results[results$variable %in% vars & results$analysis == analysis & results$metric %in% metrics, ]
  d <- d[match(paste(rep(vars, each = length(metrics)), rep(metrics, length(vars))), paste(d$variable, d$metric)), ]
  outw <- unique(d[c("variable", "label", "analysis", "paired_eyes", "paired_patients", "excluded_eyes")])
  for (m in metrics) {
    dm <- d[d$metric == m, ]; dm <- dm[match(outw$variable, dm$variable), ]
    for (s in c("estimate", "ci_low", "ci_high", "bootstrap_valid", "ci_status")) outw[[paste(m, s, sep = "_")]] <- dm[[s]]
    if (m %in% c("kappa", "weighted_kappa")) outw[[paste0(m, "_interpretation")]] <- dm$kappa_interpretation
  }
  outw
}
for (analysis in c("main_three_category", "definite_binary")) {
  metrics <- if (analysis == "main_three_category") c("agreement", "kappa", "ac1") else c("agreement", "kappa", "ac1", "positive_agreement", "negative_agreement")
  atomic_csv(wide_table(paste0("ct_", findings), analysis, metrics), file.path(out, paste0("findings_", analysis, ".csv")), row.names = FALSE, na = "")
  atomic_csv(wide_table(paste0("d", 1:8), analysis, metrics), file.path(out, paste0("domains_", analysis, ".csv")), row.names = FALSE, na = "")
}
atomic_csv(wide_table(c("ct6", "ct8"), "exact_total", c("agreement", "weighted_kappa", "icc_absolute_single", "mean_absolute_difference")), file.path(out, "total_score_agreement.csv"), row.names = FALSE, na = "")

# Consensus resolution is descriptive: it is not a third independent reader or
# a reference standard. Preserve missingness patterns separately.
consensus_path <- file.path(project, "data", "analysis.csv")
if (file.exists(consensus_path)) {
  consensus <- read.csv(consensus_path, check.names = FALSE, na.strings = c("", "NA"))
  stopifnot(!anyDuplicated(consensus$eye_id), all(r1$eye_id %in% consensus$eye_id))
  consensus <- consensus[match(r1$eye_id, consensus$eye_id), , drop = FALSE]
  adjudications <- lapply(seq_along(variables), function(i) {
    v <- variables[i]; f <- paste0(v, "_agreement")
    if (!f %in% names(consensus)) return(NULL)
    x <- r1[[f]]; y <- r2[[f]]; z <- consensus[[f]]
    pattern <- ifelse(is.na(x) & is.na(y), "both_missing", ifelse(is.na(x) | is.na(y), "one_missing", ifelse(x == y & x == "uncertain", "both_uncertain", ifelse(x == y, "definite_agreement", ifelse(x == "uncertain" | y == "uncertain", "uncertain_vs_definite", "definite_disagreement")))))
    resolution <- ifelse(is.na(z), "consensus_missing", ifelse(z == "uncertain", "consensus_uncertain", ifelse(!is.na(x) & !is.na(y) & z == x & z == y, "matches_both", ifelse(!is.na(x) & z == x, "matches_radiologist", ifelse(!is.na(y) & z == y, "matches_ophthalmologist", "matches_neither")))))
    data.frame(eye_id = r1$eye_id, patient_id = r1$patient_id, variable = v, label = labels[i], radiologist = x, ophthalmologist = y, consensus = z, original_pair_pattern = pattern, consensus_resolution = resolution)
  })
  adjudications <- do.call(rbind, adjudications)
  if (nrow(adjudications)) {
    atomic_csv(adjudications, file.path(out, "consensus_resolution_by_eye.csv"), row.names = FALSE, na = "")
    summary_groups <- adjudications[c("variable", "label", "original_pair_pattern", "consensus_resolution", "consensus")]
    summary_groups$consensus[is.na(summary_groups$consensus)] <- "missing"
    atomic_csv(aggregate(list(n = rep(1L, nrow(adjudications))), summary_groups, sum), file.path(out, "consensus_resolution_summary.csv"), row.names = FALSE, na = "")
  }
  # Grade adjudication remains separate from the 19 binary finding counts:
  # changing a known VH grade may leave binary VH presence unchanged.
  if ("ct_vh_grade" %in% names(consensus)) {
    gx <- r1$ct_vh_grade; gy <- r2$ct_vh_grade; gz <- consensus$ct_vh_grade
    gp <- ifelse(is.na(gx) & is.na(gy), "both_grades_unavailable", ifelse(is.na(gx) | is.na(gy), "one_grade_unavailable", ifelse(gx == gy, "grade_agreement", "grade_disagreement")))
    gr <- ifelse(is.na(gz), "consensus_grade_unavailable", ifelse(!is.na(gx) & !is.na(gy) & gz == gx & gz == gy, "matches_both", ifelse(!is.na(gx) & gz == gx, "matches_radiologist", ifelse(!is.na(gy) & gz == gy, "matches_ophthalmologist", "matches_neither"))))
    vh_adjudications <- data.frame(eye_id = r1$eye_id, patient_id = r1$patient_id, radiologist_grade = gx, ophthalmologist_grade = gy, consensus_grade = gz, radiologist_presence = r1$ct_vh_agreement, ophthalmologist_presence = r2$ct_vh_agreement, consensus_presence = consensus$ct_vh_agreement, original_pair_pattern = gp, consensus_resolution = gr)
    atomic_csv(vh_adjudications, file.path(out, "consensus_vh_grade_resolution_by_eye.csv"), row.names = FALSE, na = "")
    source_vh <- data.frame(
      eye_id = r1$eye_id, patient_id = r1$patient_id,
      radiologist = r1$ct_vh_raw, ophthalmologist = r2$ct_vh_raw,
      radiologist_grade = gx, ophthalmologist_grade = gy,
      eligible_for_presence = !is.na(r1$ct_vh_agreement) & !is.na(r2$ct_vh_agreement),
      eligible_for_grade = !is.na(gx) & !is.na(gy)
    )
    atomic_csv(source_vh[!source_vh$eligible_for_grade, ], file.path(out, "vh_grade_excluded_eyes.csv"), row.names = FALSE, na = "")
    paired <- source_vh[source_vh$eligible_for_grade, ]
    grades <- data.frame(radiologist_grade = paired$radiologist_grade,
                         ophthalmologist_grade = paired$ophthalmologist_grade)
    atomic_csv(aggregate(list(pairs = rep(1L, nrow(grades))), grades, sum),
               file.path(out, "vh_grade_observed_pairs.csv"), row.names = FALSE, na = "")
    atomic_csv(aggregate(list(n = rep(1L, nrow(vh_adjudications))), vh_adjudications[c("original_pair_pattern", "consensus_resolution")], sum), file.path(out, "consensus_vh_grade_resolution_summary.csv"), row.names = FALSE, na = "")
  }
}

# Publication-oriented static graphics use only R graphics; no PHI in plots.
draw_finding_plot <- function() {
  d <- results[results$analysis == "main_three_category" & results$variable %in% paste0("ct_", findings) & results$metric %in% c("kappa", "ac1"), ]
  oldpar <- par(mar = c(6.5, 17, 4, 2), xpd = FALSE); on.exit(par(oldpar))
  plot(NA, xlim = c(-.15, 1.05), ylim = c(.5, length(findings) + .5), xaxt = "n", yaxt = "n", xlab = "Agreement coefficient (95% patient-bootstrap interval)", ylab = "", main = "Independent CT findings: three-category analysis")
  axis(1, at = seq(0, 1, .2)); axis(2, at = seq_along(findings), labels = rev(finding_labels), las = 1, cex.axis = .75)
  abline(v = seq(0, 1, .2), col = "#E4E7EB", lty = 3)
  for (m in c("kappa", "ac1")) {
    dm <- d[d$metric == m, ]; dm <- dm[match(paste0("ct_", findings), dm$variable), ]
    yy <- rev(seq_along(findings)) + if (m == "kappa") .12 else -.12
    color <- if (m == "kappa") "#0F5C81" else "#B75D29"
    good <- is.finite(dm$ci_low) & is.finite(dm$ci_high)
    segments(dm$ci_low[good], yy[good], dm$ci_high[good], yy[good], col = color, lwd = 1.6)
    points(dm$estimate, yy, col = color, pch = if (m == "kappa") 16 else 17, cex = .8)
    if (any(!is.finite(dm$estimate))) text(-.08, yy[!is.finite(dm$estimate)], "NE", col = color, cex = .65)
  }
  legend("bottomleft", legend = c("Cohen kappa", "Gwet AC1"), col = c("#0F5C81", "#B75D29"), pch = c(16, 17), bty = "n", cex = .85)
  mtext("Uncertain retained; blanks excluded. Points without bars have withheld bootstrap intervals.", side = 1, line = 5, cex = .7)
}
save_plot_atomic <- function(name,draw,width,height,png_width,png_height) {
 folder <- file.path(project,"figures")
 tmp_pdf <- tempfile(pattern=paste0(".",name,"-"),tmpdir=folder,fileext=".pdf")
 tmp_png <- tempfile(pattern=paste0(".",name,"-"),tmpdir=folder,fileext=".png")
 pdf(tmp_pdf,width=width,height=height); draw(); invisible(dev.off())
 stopifnot(file.rename(tmp_pdf,file.path(folder,paste0(name,".pdf"))))
 png(tmp_png,width=png_width,height=png_height,res=180,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType")); draw(); invisible(dev.off())
 stopifnot(file.rename(tmp_png,file.path(folder,paste0(name,".png"))))
}
save_plot_atomic("agreement_findings",draw_finding_plot,10,9,1800,1600)

draw_total_plot <- function() {
  oldpar <- par(mfrow = c(1, 2), mar = c(6.5, 5, 4, 2)); on.exit(par(oldpar))
  for (v in c("ct6", "ct8")) {
    d <- pairs[pairs$variable == v & pairs$analysis == "exact_total", ]
    x <- as.numeric(d$radiologist); y <- as.numeric(d$ophthalmologist)
    max_total <- if (v == "ct6") 6 else 8
    t <- table(factor(x, levels = 0:max_total), factor(y, levels = 0:max_total))
    idx <- which(t > 0, arr.ind = TRUE)
    plot(NA, xlim = c(-.5, max_total + .5), ylim = c(-.5, max_total + .5), asp = 1, xlab = "Radiologist", ylab = "Ophthalmologist", main = paste0(toupper(v), ": ", length(x), " complete pairs"), xaxt = "n", yaxt = "n")
    axis(1, at = 0:max_total); axis(2, at = 0:max_total, las = 1)
    abline(0, 1, col = "#AFB7C0", lty = 2)
    points(idx[, 1] - 1, idx[, 2] - 1, pch = 21, bg = "#DFEBF1", col = "#0F5C81", cex = sqrt(t[idx]) * .55 + 1.3)
    text(idx[, 1] - 1, idx[, 2] - 1, labels = t[idx], cex = .8)
    mtext("Numbers are eyes; only exact totals are compared.", side = 1, line = 5, cex = .75)
  }
}
save_plot_atomic("agreement_ct_totals",draw_total_plot,10,5.5,1800,990)

notes <- c(
  "Independent-reader agreement analysis", paste("R version:", R.version.string), paste("Seed:", seed), paste("Bootstrap attempts per analysis:", B),
  paste("Eyes:", nrow(r1), "; patients:", length(unique(r1$patient_id))),
  "Cohorts are analysis-specific complete reader pairs. Resampling unit is patient; eligible fellow eyes stay together.",
  "Main analysis: absent, present, explicit uncertain; fixed q=3. Actual blanks are excluded, never recoded as uncertain.",
  "Definite sensitivity: absent/present only; fixed q=2; pairs containing uncertainty or blanks are excluded.",
  "Domain uncertainty follows component logic; influential blanks remain missing. Exact CT6/CT8 totals require every component domain known.",
  "VH grade: fixed levels 0,1,2,3 and linear weighted kappa; explicit uncertainty, missing, and unspecified positive grade excluded.",
  "CT6/CT8: fixed full ranges 0:6 / 0:8, linear weighted kappa; two-way mixed, single-measure absolute-agreement ICC(A,1), exact agreement, mean absolute difference.",
  "AC1 chance agreement=sum(pooled_category_probability*(1-pooled_category_probability))/(q-1). Three-category and binary AC1 are distinct estimands.",
  "Bootstrap percentile 95% CIs use finite resamples only, with valid and undefined counts reported. CIs withheld if <95% finite, if all finite resamples equal, or if 2.5th and97.5th percentiles coincide.",
  "Withheld/undefined CIs are not evidence of perfect certainty. Constant findings can have AC1=1 while kappa is not estimable.",
  "Positive/negative specific agreement accompanies definite binary results. High overall agreement for rare findings may chiefly reflect agreement on absence.",
  "Landis-Koch labels are descriptive for kappa only; they are not clinical validity thresholds and are not applied to AC1 or ICC.",
  "Readers are fixed: these estimates do not support generalization to all radiologists/ophthalmologists. Consensus is an adjudication record, not a reference standard.",
  "No reader ratings or continuous measurements were imputed. Radiologist-only quantitative variables and IOFB material were excluded from agreement.",
  "Unit checks passed: rare-positive binary contingency, all-negative contingency, perfect weighted agreement, independent ANOVA verification of ICC.",
  "Formula references: https://www.stat.ethz.ch/CRAN/web/packages/irrCAC/refman/irrCAC.html ; https://pmc.ncbi.nlm.nih.gov/articles/PMC4913118/ ; https://pmc.ncbi.nlm.nih.gov/articles/PMC6645485/"
)
writeLines(notes, file.path(out, "agreement_methods.txt"))
capture.output(sessionInfo(), file = file.path(project, "logs", "03_agreement_sessionInfo.txt"))
cat("Agreement analysis complete.\n")
print(results[results$variable %in% c("ct_vh_grade", "ct6", "ct8"), c("variable", "metric", "paired_eyes", "estimate", "ci_low", "ci_high", "bootstrap_valid", "ci_status")], row.names = FALSE)
