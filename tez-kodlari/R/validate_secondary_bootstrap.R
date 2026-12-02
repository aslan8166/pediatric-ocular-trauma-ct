# Read-only verification that reported percentile CIs match saved resamples.
args<-commandArgs(trailingOnly=TRUE)
root<-normalizePath(if(length(args))args[1] else getwd())
check_ci<-function(x,lo,hi){stopifnot(length(x)==2000L);good<-x[is.finite(x)];stopifnot(length(good)>=1800L);q<-unname(quantile(good,c(.025,.975)));stopifnot(max(abs(q-c(lo,hi)))<1e-12)}
cors<-read.csv(file.path(root,"results/secondary/prespecified_spearman.csv"))
boots<-readRDS(file.path(root,"results/secondary/spearman_cluster_bootstrap.rds"))
for(i in seq_len(nrow(cors))){z<-cors[i,];if(!is.finite(z$rho)){stopifnot(!is.finite(z$ci_low),!is.finite(z$ci_high));next};check_ci(boots[[paste(z$x,z$y,sep="__")]],z$ci_low,z$ci_high)}
qt <- read.csv(file.path(root,"results/quantitative_CT/quantitative_CT_family.csv"))
qone <- readRDS(file.path(root,"results/quantitative_CT/quantitative_CT_one_eye_bootstraps.rds"))
for(i in seq_len(nrow(qt))){
 z <- qt[i,]
 if(is.finite(z$rho_one_eye_per_patient)) check_ci(qone[[z$x]],z$one_ci_low,z$one_ci_high)
 else stopifnot(length(qone[[z$x]])==0L,!is.finite(z$one_ci_low),!is.finite(z$one_ci_high))
}
globe <- qt[qt$x == "ct_globe_position_difference_mm", ]
stopifnot(nrow(qt) == 5L, all(is.finite(qt$p_for_BH)), nrow(globe) == 1L,
          globe$n_eyes == globe$n_patients,
          isTRUE(all.equal(globe$ci_low, globe$one_ci_low)))
models<-readRDS(file.path(root,"results/secondary/linear_models.rds"))
cf<-read.csv(file.path(root,"results/secondary/linear_extended_coefficients.csv"))
z<-cf[cf$term=="ct6",];check_ci(models$bootstrap_ct6_beta,z$ci_low_patient_bootstrap,z$ci_high_patient_bootstrap)
new<-readRDS(file.path(root,"results/continuous_ct8/ct8_continuous_bootstrap.rds"))
full<-read.csv(file.path(root,"results/continuous_ct8/continuous_full_cohort_correlations.csv"))
for(i in seq_len(nrow(full))){z<-full[i,];check_ci(new[[paste0(z$score,"_full")]],z$ci_low,z$ci_high)}
stopifnot(identical(new$ct6_full,boots$ct6__va6_logmar))
paired<-read.csv(file.path(root,"results/continuous_ct8/ct6_ct8_paired_comparison.csv"))
for(i in seq_len(nrow(paired))){z<-paired[i,];check_ci(new$paired_common[,z$metric],z$ci_low,z$ci_high)}
stopifnot(max(abs(new$paired_common[,"delta_ct8_minus_ct6"]-(new$paired_common[,"ct8"]-new$paired_common[,"ct6"])),na.rm=TRUE)<1e-12)
chart<-read.csv(file.path(root,"results/continuous_ct8/ct8_chart_acuity_sensitivity.csv"))
check_ci(new$ct8_chart_only,chart$ci_low,chart$ci_high)
msg<-c("All estimable secondary full-eye percentile CI pairs reproduce from their saved 2,000 resamples within 1e-12.","R05 full CT6 bootstrap vector is identical to R01 full CT6 vector.","Each saved paired-bootstrap delta equals CT8 rho minus CT6 rho in the same patient resample.")
writeLines(msg,file.path(root,"results/secondary/secondary_bootstrap_validation.txt"));cat(paste(msg,collapse="\n"),"\n")
