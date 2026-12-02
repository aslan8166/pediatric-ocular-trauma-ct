# Exploratory radiologist-derived quantitative CT measures in pediatric ocular trauma.
# Rscript quantitative_CT.R MODULE_ROOT OUTPUT
options(stringsAsFactors = FALSE)

quantitative_CT <- function(root, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(data, name) write.csv(data, file.path(out, name), row.names = FALSE, na = "")
  d <- read.csv(file.path(root, "data", "analysis.csv"), na.strings = c("", "NA"), check.names = FALSE)
  stopifnot(!anyDuplicated(d$eye_id), !anyNA(d$patient_id), all(!is.na(d$removed)),
            all(is.na(d$va6_logmar[d$removed == 1])))
  # Use the finalized merged radiology measurements, not the independent reads used for agreement.
  bilateral <- duplicated(d$patient_id) | duplicated(d$patient_id, fromLast = TRUE)
  # This cohort has one bilateral injury. Never exclude both eyes from fracture-size inference.
  stopifnot(sum(bilateral) == 2, length(unique(d$patient_id[bilateral])) == 1,
            all(table(d$patient_id[!bilateral]) == 1))
  via_pair <- function(injured, fellow, ratio = FALSE) {
    x <- if (ratio) injured / fellow else injured - fellow
    x[!is.finite(x) | bilateral] <- NA_real_
    x
  }
  axial <- via_pair(d$ct_axial_injured_mm, d$ct_axial_fellow_mm, TRUE)
  chamber <- via_pair(d$ct_ac_injured_mm, d$ct_ac_fellow_mm)
  vitreous <- via_pair(d$ct_vitreous_hu_injured, d$ct_vitreous_hu_fellow)
  aphakia <- d$ct_aphakia %in% 1L
  dislocation <- d$ct_lens_dislocation %in% 1L
  # Lens deformity has no distinct field in this extract. Record a verified flag if supplied.
  deformity <- if ("ct_lens_deformity" %in% names(d)) d$ct_lens_deformity %in% 1L else rep(FALSE, nrow(d))
  contraindicated <- aphakia | dislocation | deformity
  chamber[contraindicated] <- NA_real_

  # Source 02_CT_Okuma!AI is already injured minus fellow in mm; positive denotes proptosis.
  # Do not subtract the fellow eye a second time. Recorded zeros are valid.
  globe <- d$ct_globe_position_difference_mm
  globe[bilateral | !is.finite(globe)] <- NA_real_
  has_fracture <- d$ct_orbital_fracture %in% 1L
  fracture <- d$ct_fracture_defect_mm
  fracture[!has_fracture] <- NA_real_
  ids <- c("ct_axial_ratio", "ct_ac_difference_mm", "ct_vitreous_hu_difference",
           "ct_globe_position_difference_mm", "ct_fracture_defect_mm")
  values <- setNames(list(axial, chamber, vitreous, globe, fracture), ids)
  applicable <- list(!bilateral, !bilateral & !contraindicated, !bilateral, !bilateral, has_fracture)
  # Report the applicable population separately from available measurements.
  retained_observed <- d$removed == 0 & is.finite(d$va6_logmar)
  usable_reason <- function(value) ifelse(is.finite(value), "measured", "source_measurement_incomplete")
  reasons <- lapply(values, usable_reason)
  for (i in 1:4) reasons[[i]][bilateral] <- "bilateral_injury_no_valid_fellow_reference"
  reasons[[2]][!bilateral & aphakia] <- "aphakia"
  reasons[[2]][!bilateral & !aphakia & dislocation] <- "lens_dislocation"
  reasons[[2]][!bilateral & !aphakia & !dislocation & deformity] <- "lens_deformity"
  reasons[[4]][!bilateral & !is.finite(globe)] <- "signed_position_missing_or_uncertain"
  reasons[[5]][d$ct_orbital_fracture %in% 0L] <- "no_orbital_wall_fracture"
  reasons[[5]][is.na(d$ct_orbital_fracture)] <- "fracture_status_unknown"

  describe <- function(x) {
    nothing <- c(mean = NA, sd = NA, median = NA, q1 = NA, q3 = NA, min = NA, max = NA)
    if (!length(x)) return(nothing)
    q <- quantile(x, c(.25, .5, .75), names = FALSE)
    c(mean = mean(x), sd = sd(x), median = q[2], q1 = q[1], q3 = q[3], min = min(x), max = max(x))
  }
  desc <- status <- audit <- vector("list", length(ids))
  for (i in seq_along(ids)) {
    x <- values[[i]]
    applicable_i <- applicable[[i]]
    pair <- is.finite(x) & retained_observed
    desc[[i]] <- do.call(rbind, lapply(c("all_measured", "six_month_pairs"), function(scope) {
      included <- if (scope == "all_measured") is.finite(x) else pair
      cbind(data.frame(x = ids[i], scope = scope, n = sum(included), children = length(unique(d$patient_id[included]))),
            as.data.frame(as.list(describe(x[included]))))
    }))
    status[[i]] <- data.frame(x = ids[i], cohort = nrow(d), applicable = sum(applicable_i), measured = sum(is.finite(x)),
                              applicable_missing_measurement = sum(applicable_i & !is.finite(x)),
                              structural_or_unknown_eligibility = sum(!applicable_i),
                              complete_six_month_pairs = sum(pair),
                              complete_children = length(unique(d$patient_id[pair])))
    audit[[i]] <- data.frame(eye_id = d$eye_id, x = ids[i], patient_id = d$patient_id, applicable = applicable_i,
                             analysis_value = x,
                             status = ifelse(reasons[[i]] == "fracture_status_unknown", "eligibility_unknown",
                                             ifelse(!applicable_i, "not_applicable", ifelse(is.finite(x), "measured", "missing"))),
                             reason = reasons[[i]], complete_six_month_pair = pair)
  }
  save_table(do.call(rbind, desc), "quantitative_CT_descriptive.csv")
  save_table(do.call(rbind, status), "quantitative_CT_missingness.csv")
  save_table(do.call(rbind, audit), "eye_level_quantitative_CT_audit.csv")
  raw_cols <- c("eye_id","patient_id","ct_axial_injured_mm","ct_axial_fellow_mm","ct_ac_injured_mm","ct_ac_fellow_mm",
                "ct_vitreous_hu_injured","ct_vitreous_hu_fellow","ct_proptosis_mm","ct_fracture_defect_mm")
  raw_bilateral <- d[bilateral,raw_cols]
  save_table(raw_bilateral, "bilateral_raw_descriptive.csv")

  # Refit a rank correlation in each resample; sampling a child carries every eligible eye.
  estimate <- function(z, seed, attempts = 2000L) {
    nchildren <- length(unique(z$patient))
    varies <- function(x) length(unique(x)) >= 2
    blank <- list(rho = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, requested = 0L,
                  valid = 0L, boots = numeric())
    if (nchildren < 3 || !varies(z$x) || !varies(z$y)) return(blank)
    by_child <- split(seq_len(nrow(z)), z$patient)
    set.seed(seed)
    boots <- replicate(attempts, {
      indices <- unlist(by_child[sample.int(nchildren, nchildren, replace=TRUE)], use.names=FALSE)
      if (varies(z$x[indices]) && varies(z$y[indices]))
        cor(z$x[indices], z$y[indices], method="spearman") else NA_real_
    })
    finite <- is.finite(boots)
    limits <- if (sum(finite) >= .90*attempts) quantile(boots[finite], c(.025,.975), names=FALSE) else c(NA_real_,NA_real_)
    test <- suppressWarnings(cor.test(z$x,z$y,method="spearman",exact=FALSE))
    list(rho=unname(test$estimate), lo=limits[1], hi=limits[2], p=test$p.value,
         requested=attempts, valid=sum(finite), boots=boots)
  }
  full_boot <- one_boot <- setNames(vector("list",length(ids)), ids)
  tables <- vector("list", length(ids))
  for (i in seq_along(ids)) {
    x <- values[[i]]
    keep <- is.finite(x) & retained_observed
    z <- data.frame(patient=d$patient_id[keep],eye=d$eye_id[keep],x=x[keep],y=d$va6_logmar[keep])
    z <- z[order(z$patient,z$eye),]
    one <- z[!duplicated(z$patient),]
    # Existing fixed fracture-positive seed ensures its point and interval are reproducible.
    seeds <- c(2026110404L,2026110405L,2026110406L,2026110807L,2026110808L)
    primary <- estimate(z, seeds[i])
    single <- if (nrow(one) == nrow(z)) primary else estimate(one,seeds[i]+100L)
    full_boot[[ids[i]]] <- primary$boots
    one_boot[[ids[i]]] <- single$boots
    tables[[i]] <- data.frame(family="Quantitative CT and six-month VA",x=ids[i],y="va6_logmar",
      n_eyes=nrow(z),n_patients=length(unique(z$patient)),rho=primary$rho,ci_low=primary$lo,
      ci_high=primary$hi,bootstrap_requested=primary$requested,bootstrap_valid=primary$valid,p_nominal_eye_level=primary$p,
      rho_one_eye_per_patient=single$rho,p_one_eye_per_patient=single$p,p_for_BH=primary$p,
      p_method=if (!is.finite(primary$rho)) "Not estimable" else if(nrow(z)==nrow(one)) "Spearman; independent complete-pair eyes" else "Nominal eye-level Spearman; bilateral dependence not adjusted in this p value",
      one_eye_n=nrow(one),one_ci_low=single$lo,one_ci_high=single$hi,one_boot_valid=single$valid)
  }
  results <- do.call(rbind,tables)
  # All five tests are estimable in this final cohort. Adjust within this family.
  stopifnot(nrow(results) == 5L, all(is.finite(results$p_for_BH)),
            all(is.finite(results$p_one_eye_per_patient)))
  results$q_BH_within_family <- p.adjust(results$p_for_BH, method="BH")
  results$q_BH_one_eye_sensitivity <- p.adjust(results$p_one_eye_per_patient, method="BH")
  save_table(results, "quantitative_CT_family.csv")
  saveRDS(full_boot,file.path(out,"quantitative_CT_bootstraps.rds"))
  saveRDS(one_boot,file.path(out,"quantitative_CT_one_eye_bootstraps.rds"))
  writeLines(capture.output(sessionInfo()),file.path(out,"R_session.txt"))
  invisible(results)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) != 2L) stop("Usage: Rscript quantitative_CT.R MODULE_ROOT OUTPUT")
  quantitative_CT(args[1], args[2])
}
