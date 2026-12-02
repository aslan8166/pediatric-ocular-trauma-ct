#!/usr/bin/env Rscript
# Sensitivity analyses for the binary composite endpoint.
# This is not a claim of prospective preregistration. Source observations are never overwritten.
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1], mustWork = TRUE) else normalizePath(getwd())
source(file.path(root, "R", "sensitivity_plot_helpers.R"))
dir.create(file.path(root, "results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("logistf", quietly = TRUE)) stop("logistf is required")
set.seed(2026110404)
dat <- read.csv(file.path(root, "data", "analysis.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
dat$ots_worse10 <- (100-dat$ots_raw)/10
model_terms <- list(CT6_only="ct6", initial_VA_CT6=c("initial_logmar","ct6"),
                    OTS_CT6=c("ots_worse10","ct6"))
incomplete <- which(is.na(dat$ct6))
expected_assignments <- prod(dat$ct6_upper[incomplete]-dat$ct6_lower[incomplete]+1)
domain_support <- do.call(rbind, lapply(paste0("d", 1:6), function(v) data.frame(
  domain=v,absent=sum(dat[[v]]==0,na.rm=TRUE),present=sum(dat[[v]]==1,na.rm=TRUE),
  unresolved=sum(is.na(dat[[v]])),sparse_support_flag=min(sum(dat[[v]]==0,na.rm=TRUE),sum(dat[[v]]==1,na.rm=TRUE))<5)))
protocol <- c(
  "Sensitivity analyses for the binary composite.",
  "Unknown CT domains remain unknown in the source data. The following are analytical assumptions only.",
  "CT6 possible integer totals are derived from known and unresolved binary domains.",
  sprintf("Enumerate every possible combination of CT6 totals for %d incomplete eyes (expected %d).",length(incomplete),expected_assignments),
  sprintf("Fit Firth logistic CT6-only models to all %d eyes, initial-logMAR + CT6 models to %d eyes with measured/assigned initial logMAR, and OTS + CT6 models to %d eyes with observed OTS.",nrow(dat),sum(!is.na(dat$initial_logmar)),sum(!is.na(dat$ots_worse10))),
  "OTS + CT6 is the key secondary adjusted binary comparison; initial-VA adjusted sensitivities are retained. OTS is coded per 10-point decrease, and no missing OTS is imputed.",
  "Named scenarios: all lower bounds, all upper bounds, higher score in poor-outcome eyes/lower in others, and the reverse.",
  "These scenarios are stress tests, not imputed observations. Their effect range is not a confidence interval and need not be an extremum over richer models.",
  "Additional restrictions: lowest eye_id per patient selected before considering data completeness/outcome, and chart-measured initial VA only.",
  "Optional MI feasibility experiment: six binary CT domains only; no initial VA, OTS, POTS, outcome or postoperative VA imputation.",
  "For CT6-only association, MI model A uses observed poor6m, age and ogi, and model B omits age (full cohort). The initial-VA adjusted imputation is restricted to observed initial logMAR and uses poor6m, initial_logmar and ogi. The OTS-adjusted imputation is separately restricted to observed OTS and uses poor6m, ots_worse10 and ogi. Neither initial VA nor OTS is imputed.",
  "Domains are conditionally independent given each model's predictors; this is an explicit simplifying assumption. Each imputation model includes every variable in its corresponding outcome model.",
  "Run 50 imputations, 30 iterations, seed 2026110404. Preserve observed domains, recompute CT6 and enforce each eye's logical bounds.",
  "Diagnostic flags specified before results: fewer than 5 observed positives/negatives for any imputed domain, logged imputation events, fit failures, constraint violations, and model-dependence of imputed probabilities.",
  paste("Sparse support in unresolved domains:",paste(apply(domain_support[domain_support$unresolved>0 & domain_support$sparse_support_flag,,drop=FALSE],1,function(z) paste(z[['domain']],z[['present']],"present",z[['absent']],"absent")),collapse="; ")),
  "If all 50 completed datasets yield finite Firth fits, report exploratory Rubin-pooled Wald/t intervals from coefficients and inverse-information variances. These are not pooled profile-likelihood intervals.",
  "MI analyses are association sensitivities only. No MI AUC, calibration, Brier score or claims of validated prediction are computed without nested imputation/resampling.",
  "All comparisons are descriptive sensitivities, without selection by significance. Source data and master workbook remain unchanged."
)
writeLines(protocol, file.path(root, "logs", "sensitivity_protocol.txt"))
required <- c("eye_id", "patient_id", "poor6m", "initial_logmar", "ots_raw", "ots_worse10", "ct6", "ct6_lower", "ct6_upper", "initial_va_type", "age", "ogi", paste0("d", 1:6))
stopifnot(all(required %in% names(dat)), !anyDuplicated(dat$eye_id))
stopifnot(nrow(dat)>0, all(dat$poor6m %in% 0:1), !anyNA(dat$poor6m))

messages <- character()
fit_sensitivity <- function(d, terms, job, model, pl = TRUE) {
  cols <- c("poor6m", terms)
  d <- d[complete.cases(d[, cols, drop = FALSE]), , drop = FALSE]
  if (nrow(d) == 0L || length(unique(d$poor6m)) != 2L) return(NULL)
  warnings <- character()
  f <- tryCatch(withCallingHandlers(
    logistf::logistf(reformulate(terms, "poor6m"), data = d, pl = pl,
      control = logistf::logistf.control(maxit = 1000),
      plcontrol = logistf::logistpl.control(maxit = 1000)),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) { messages <<- c(messages, paste(job, model, conditionMessage(e))); NULL })
  if (is.null(f)) return(NULL)
  b <- coef(f)
  v <- f$var
  if (any(!is.finite(b)) || any(!is.finite(diag(v)))) {
    messages <<- c(messages, paste(job, model, "nonfinite coefficient or variance")); return(NULL)
  }
  cv <- unlist(f$conv)
  pcv <- if (pl) unlist(f$pl.conv) else numeric()
  bad_warning <- any(grepl("maximum number.*iterations|did not converge|non.?converg|not converg", warnings, ignore.case = TRUE))
  converged <- length(cv) == 3L && all(is.finite(cv)) && max(abs(cv)) <= 1e-4
  profile_converged <- !pl || (length(pcv) > 0L && all(is.finite(pcv)) && max(abs(pcv)) <= 1e-4)
  if (!converged || !profile_converged || bad_warning) {
    messages <<- c(messages, paste(job, model, "excluded for convergence failure", paste(cv, collapse = ","), paste(warnings, collapse = " | ")))
    return(NULL)
  }
  if (length(warnings)) messages <<- c(messages, paste(job, model, unique(warnings)))
  effects <- data.frame(job = job, model = model, n = nrow(d), patients = length(unique(d$patient_id)),
    events = sum(d$poor6m), term = names(b), beta_firth = unname(b), se_information = sqrt(diag(v)),
    or = exp(unname(b)), ci_lower = exp(unname(f$ci.lower)), ci_upper = exp(unname(f$ci.upper)),
    p_profile = unname(f$prob), interval_method = if (pl) "Firth profile penalized likelihood" else "Wald approximation",
    convergence_max = max(abs(cv)), profile_convergence_max = if (pl) max(abs(pcv)) else NA_real_,
    warnings = paste(unique(warnings), collapse = " | "), row.names = NULL)
  list(fit = f, effects = effects, data = d)
}

effects <- list()
add_fit <- function(d, terms, job, model, pl = TRUE) {
  z <- fit_sensitivity(d, terms, job, model, pl)
  if (!is.null(z)) effects[[length(effects) + 1L]] <<- z$effects
  invisible(z)
}
add_fit(dat, "ct6", "observed", "CT6_only")
add_fit(dat, c("initial_logmar", "ct6"), "observed", "initial_VA_CT6")
add_fit(dat, "initial_logmar", "all_initial_VA_available", "initial_VA_only")
add_fit(dat, c("ots_worse10", "ct6"), "observed", "OTS_CT6")
add_fit(dat, "ots_worse10", "all_OTS_available", "OTS_only")
add_fit(dat[!is.na(dat$ct6),], "ots_worse10", "observed_OTS_CT6_common_sample", "OTS_only")

stopifnot(length(incomplete)>0)
bounds <- dat[incomplete, c("eye_id", "patient_id", "poor6m", "ct6_lower", "ct6_upper")]
write.csv(bounds, file.path(root, "results", "ct6_logical_bounds.csv"), row.names = FALSE)
named <- list(
  lower_bound = dat$ct6_lower,
  upper_bound = dat$ct6_upper,
  outcome_aligned_stress = ifelse(dat$poor6m == 1, dat$ct6_upper, dat$ct6_lower),
  outcome_opposed_stress = ifelse(dat$poor6m == 1, dat$ct6_lower, dat$ct6_upper)
)
for (name in names(named)) {
  dd <- dat; dd$ct6 <- named[[name]]
  add_fit(dd, "ct6", name, "CT6_only")
  add_fit(dd, c("initial_logmar", "ct6"), name, "initial_VA_CT6")
  add_fit(dd, c("ots_worse10", "ct6"), name, "OTS_CT6")
}

# This ordering criterion does not inspect either outcome or measurement availability.
oneeye <- dat[order(dat$eye_id), ]
oneeye <- oneeye[!duplicated(oneeye$patient_id), ]
add_fit(oneeye, "ct6", "one_eye_per_patient_lowest_eye_id", "CT6_only")
add_fit(oneeye, c("initial_logmar", "ct6"), "one_eye_per_patient_lowest_eye_id", "initial_VA_CT6")
add_fit(oneeye, c("ots_worse10", "ct6"), "one_eye_per_patient_lowest_eye_id", "OTS_CT6")
chart <- dat[dat$initial_va_type == "chart", ]
add_fit(chart, "initial_logmar", "chart_initial_VA_only", "initial_VA_only")
add_fit(chart, c("initial_logmar", "ct6"), "chart_initial_VA_only", "initial_VA_CT6")
# Same-eye baseline comparator for the chart restriction.
chart_pair <- chart[complete.cases(chart[, c("initial_logmar", "ct6")]), ]
add_fit(chart_pair, "initial_logmar", "chart_initial_VA_CT6_common_sample", "initial_VA_only")

states <- lapply(seq_len(nrow(bounds)), function(i) seq(bounds$ct6_lower[i], bounds$ct6_upper[i]))
names(states) <- bounds$eye_id
grid <- do.call(expand.grid, c(states, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
stopifnot(nrow(grid) == expected_assignments)
grid$assignment_id <- seq_len(nrow(grid))
write.csv(grid, file.path(root, "results", "ct6_all_feasible_assignments.csv"), row.names = FALSE)
enumeration <- list()
for (i in seq_len(nrow(grid))) {
  dd <- dat; dd$ct6[incomplete] <- as.numeric(grid[i, bounds$eye_id])
  for (mod in names(model_terms)) {
    terms <- model_terms[[mod]]
    z <- fit_sensitivity(dd, terms, paste0("assignment_", i), mod, pl = FALSE)
    if (is.null(z)) {
      enumeration[[length(enumeration) + 1L]] <- data.frame(assignment_id = i, model = mod, n = NA, events = NA, beta_ct6 = NA, or_ct6 = NA, fit_success = FALSE)
    } else {
      zz <- z$effects[z$effects$term == "ct6", ]
      enumeration[[length(enumeration) + 1L]] <- data.frame(assignment_id = i, model = mod, n = zz$n, events = zz$events, beta_ct6 = zz$beta_firth, or_ct6 = zz$or, fit_success = TRUE)
    }
  }
}
enum <- do.call(rbind, enumeration)
write.csv(enum, file.path(root, "results", "ct6_assignment_sensitivity.csv"), row.names = FALSE)
enum_summary <- do.call(rbind, lapply(split(enum, enum$model), function(x) data.frame(
  model = x$model[1], attempted = nrow(x), fitted = sum(x$fit_success), n = unique(na.omit(x$n))[1],
  events = unique(na.omit(x$events))[1], or_min = min(x$or_ct6, na.rm = TRUE), or_max = max(x$or_ct6, na.rm = TRUE),
  positive_coefficient_assignments = sum(x$beta_ct6 > 0, na.rm = TRUE), negative_coefficient_assignments = sum(x$beta_ct6 < 0, na.rm = TRUE),
  interpretation = "Range across feasible assumed CT6 totals; NOT a confidence interval, probability distribution, or recovery of missing observations")))
write.csv(enum_summary, file.path(root, "results", "ct6_assignment_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, effects), file.path(root, "results", "sensitivity_named_effects.csv"), row.names = FALSE)

domain_support <- do.call(rbind, lapply(paste0("d", 1:6), function(v) data.frame(
  domain = v, absent = sum(dat[[v]] == 0, na.rm = TRUE), present = sum(dat[[v]] == 1, na.rm = TRUE),
  unresolved = sum(is.na(dat[[v]])), sparse_support_flag = min(sum(dat[[v]] == 0, na.rm = TRUE), sum(dat[[v]] == 1, na.rm = TRUE)) < 5)))
write.csv(domain_support, file.path(root, "results", "mi_domain_support.csv"), row.names = FALSE)
mi_notes <- c("MI feasibility experiment specified in logs/sensitivity_protocol.txt.",
  "See results/mi_domain_support.csv for observed support and remaining missing domains. Fully observed domains are never imputed. Logistic imputation uses augmentation to address perfect prediction, so numerical stability does not imply empirical support.")
mi_pooled <- list(); mi_probabilities <- list(); mi_diagnostics <- list(); mi_events <- list()
if (!requireNamespace("mice", quietly = TRUE)) {
  mi_notes <- c(mi_notes, "mice package unavailable: no MI estimates fitted. All logical-bound analyses were still completed.")
} else {
  specs <- list(
    outcome_age_ogi = list(data = dat, predictors = c("poor6m", "age", "ogi"), models = "CT6_only"),
    outcome_ogi = list(data = dat, predictors = c("poor6m", "ogi"), models = "CT6_only"),
    outcome_initialVA_ogi = list(data = dat[!is.na(dat$initial_logmar), ], predictors = c("poor6m", "initial_logmar", "ogi"), models = "initial_VA_CT6"),
    outcome_OTS_ogi = list(data = dat[!is.na(dat$ots_worse10), ], predictors = c("poor6m", "ots_worse10", "ogi"), models = "OTS_CT6")
  )
  for (spec in names(specs)) {
    workdat <- specs[[spec]]$data
    rownames(workdat) <- NULL
    predictors <- specs[[spec]]$predictors
    mids_data <- workdat[, c(paste0("d", 1:6), predictors)]
    stopifnot(!anyNA(mids_data[, predictors, drop = FALSE]))
    imputed_domains <- paste0("d", 1:6)[vapply(mids_data[, paste0("d", 1:6)], anyNA, logical(1))]
    # logreg is specified for categorical variables; explicit 0/1 factor levels
    # prevent implicit type handling and preserve the meaning of the event level.
    mids_data[, paste0("d", 1:6)] <- lapply(mids_data[, paste0("d", 1:6)], factor, levels = 0:1)
    pred <- matrix(0L, ncol(mids_data), ncol(mids_data), dimnames = list(names(mids_data), names(mids_data)))
    pred[imputed_domains, predictors] <- 1L
    meth <- setNames(rep("", ncol(mids_data)), names(mids_data)); meth[imputed_domains] <- "logreg"
    impwarnings <- character()
    imp <- tryCatch(withCallingHandlers(mice::mice(mids_data, m = 50, maxit = 30, method = meth,
      predictorMatrix = pred, seed = 2026110404, printFlag = FALSE),
      warning = function(w) { impwarnings <<- c(impwarnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) { mi_notes <<- c(mi_notes, paste(spec, "failed:", conditionMessage(e))); NULL })
    if (is.null(imp)) next
    saveRDS(imp, file.path(root, "results", paste0("mi_diagnostic_", spec, ".rds")))
    if (!is.null(imp$loggedEvents)) {
      ev <- imp$loggedEvents; ev$specification <- spec
      mi_events[[length(mi_events) + 1L]] <- ev
    }
    allfits <- setNames(lapply(specs[[spec]]$models, function(x) list()), specs[[spec]]$models)
    valid_constraints <- TRUE
    for (k in seq_len(imp$m)) {
      completed <- mice::complete(imp, k)
      for (v in paste0("d", 1:6)) {
        completed[[v]] <- as.integer(as.character(completed[[v]]))
        observed <- !is.na(workdat[[v]])
        if (any(completed[[v]][observed] != workdat[[v]][observed]) || any(!completed[[v]] %in% 0:1)) valid_constraints <- FALSE
      }
      dd <- workdat; dd$ct6 <- rowSums(completed[, paste0("d", 1:6)])
      if (any(dd$ct6 < workdat$ct6_lower | dd$ct6 > workdat$ct6_upper)) valid_constraints <- FALSE
      for (mod in names(allfits)) {
        terms <- model_terms[[mod]]
        z <- fit_sensitivity(dd, terms, paste(spec, "MI", k), mod, pl = FALSE)
        if (!is.null(z)) allfits[[mod]][[length(allfits[[mod]]) + 1L]] <- z
      }
    }
    if (!valid_constraints) stop("MI constraint preservation failed")
    for (v in imputed_domains) {
      rr <- which(is.na(workdat[[v]]))
      for (r in rr) {
        # mice preserves source row names; imputation tables contain missing rows only.
        iv <- vapply(imp$imp[[v]][as.character(r), , drop = FALSE], function(x) as.integer(as.character(x[1])), integer(1))
        mi_probabilities[[length(mi_probabilities) + 1L]] <- data.frame(specification = spec, eye_id = workdat$eye_id[r], domain = v,
          imputations = length(iv), imputed_present_fraction = mean(iv), observed_outcome = workdat$poor6m[r])
      }
      # mice stores factor-level codes 1/2 in chainMean; convert to 0/1 means.
      cm <- imp$chainMean[v, , , drop = TRUE] - 1
      if (is.null(dim(cm))) cm <- matrix(cm, nrow = imp$iteration)
      mi_diagnostics[[length(mi_diagnostics) + 1L]] <- data.frame(specification = spec, domain = v,
        iterations = imp$iteration, chains = imp$m, first_10_iteration_mean = mean(cm[seq_len(10), ], na.rm = TRUE),
        last_10_iteration_mean = mean(cm[(nrow(cm) - 9):nrow(cm), ], na.rm = TRUE),
        logged_events = if (is.null(imp$loggedEvents)) 0 else nrow(imp$loggedEvents),
        constraints_preserved = valid_constraints, warning_text = paste(unique(impwarnings), collapse = " | "))
    }
    plot_mi_diagnostic(imp, spec, file.path(root, "figures", paste0("mi_trace_", spec, ".png")))
    for (mod in names(allfits)) {
      fitted <- allfits[[mod]]
      if (length(fitted) != imp$m) {
        mi_notes <- c(mi_notes, paste(spec, mod, "not pooled: only", length(fitted), "of", imp$m, "fits succeeded")); next
      }
      for (term in setdiff(names(coef(fitted[[1]]$fit)), "(Intercept)")) {
        q <- vapply(fitted, function(z) unname(coef(z$fit)[term]), numeric(1))
        u <- vapply(fitted, function(z) { j <- match(term, names(coef(z$fit))); z$fit$var[j, j] }, numeric(1))
        pool <- mice::pool.scalar(Q = q, U = u, n = nrow(fitted[[1]]$data), k = length(coef(fitted[[1]]$fit)))
        crit <- qt(.975, df = pool$df)
        se <- sqrt(pool$t)
        mi_pooled[[length(mi_pooled) + 1L]] <- data.frame(specification = spec, model = mod, n = nrow(fitted[[1]]$data),
          events = sum(fitted[[1]]$data$poor6m), term = term, imputations = imp$m, beta = pool$qbar, se = se,
          or = exp(pool$qbar), ci_lower = exp(pool$qbar - crit * se), ci_upper = exp(pool$qbar + crit * se),
          df = pool$df, p_wald = 2 * pt(-abs(pool$qbar / se), df = pool$df), fmi = pool$fmi,
          within_variance = pool$ubar, between_variance = pool$b,
          interpretation = "Exploratory Rubin-pooled Firth coefficients with information-based Wald/t uncertainty; not profile likelihood or validated predictive performance")
      }
    }
  }
}
write_if_any <- function(x, name) if (length(x)) write.csv(do.call(rbind, x), file.path(root, "results", name), row.names = FALSE)
write_if_any(mi_pooled, "mi_exploratory_pooled_effects.csv")
write_if_any(mi_probabilities, "mi_imputed_domain_probabilities.csv")
write_if_any(mi_diagnostics, "mi_chain_diagnostics.csv")
write_if_any(mi_events, "mi_logged_events.csv")
mi_notes <- c(mi_notes,
  "MI is an exploratory sensitivity experiment, not the primary missing-data analysis. Numerical convergence, preserved logical constraints and stable trace means do not establish the missing-at-random assumption or empirical identification of the imputation distributions.",
  "The imputation models assume conditional independence of the unresolved domains given the selected predictors. Initial-VA and OTS adjusted analyses use separate observed-score cohorts and include the corresponding clinical score in each imputation model; neither clinical score is imputed.",
  "The exhaustive CT6 logical-bound enumeration is the principal assumption-transparent missing-CT sensitivity analysis. Its effect range is not a confidence interval, and the assignments are not assumed equally probable.")
if (length(mi_probabilities)) {
  pp <- do.call(rbind, mi_probabilities)
  sparse <- pp[pp$domain %in% domain_support$domain[domain_support$sparse_support_flag], ]
  mi_notes <- c(mi_notes, "Sparse-domain diagnostic: imputed present fractions below are simulation diagnostics, not estimated clinical probabilities:",
    apply(sparse, 1, function(z) paste(z[["specification"]], z[["eye_id"]], toupper(z[["domain"]]), "imputed present fraction =", z[["imputed_present_fraction"]])),
    "Weak empirical support and model dependence prevent treating these MI results as confirmatory or as a repair of the observed data. The diagnostics refer only to domains that remain unresolved in the corrected source.")
}
writeLines(mi_notes, file.path(root, "logs", "mi_feasibility_notes.txt"))
writeLines(unique(messages), file.path(root, "logs", "sensitivity_fit_warnings.txt"))
writeLines(capture.output(sessionInfo()), file.path(root, "logs", "sensitivity_sessionInfo.txt"))
cat("Sensitivity analysis completed. Named fits:", length(effects), "; feasible assignments:", nrow(grid), "; MI pooled rows:", length(mi_pooled), "\n")
