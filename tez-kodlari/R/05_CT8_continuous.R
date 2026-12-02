#!/usr/bin/env Rscript
# Secondary analysis of CT8 and six-month acuity.
# CT8 and continuous six-month acuity: all eligible retained eyes, with no
# presenting-acuity or OTS availability restriction. Sources remain untouched.
options(stringsAsFactors=FALSE, digits=10, warn=1)
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[1] else getwd(), mustWork=TRUE)
out <- file.path(root,"results","continuous_ct8")
figdir <- file.path(root,"figures")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(figdir,recursive=TRUE,showWarnings=FALSE)
d <- read.csv(file.path(root,"data","analysis.csv"),na.strings=c("","NA"),check.names=FALSE)
need <- c("eye_id","patient_id","removed","poor6m","initial_logmar","va6_logmar","va6_type",
          "ots_raw","ct6","ct8","ct8_lower","ct8_upper","ct8_unresolved_domains",paste0("d",1:8))
stopifnot(all(need %in% names(d)),!anyDuplicated(d$eye_id),!anyNA(d$patient_id))
for(v in setdiff(need,c("eye_id","patient_id","va6_type")))d[[v]]<-suppressWarnings(as.numeric(d[[v]]))
stopifnot(all(is.na(d$va6_logmar[d$removed==1 & !is.na(d$removed)])))
B <- 2000L
seed_ct8 <- 2026110605L
seed_pair <- 2026110606L
seed_chart <- 2026110607L
write_csv <- function(x,name){p<-file.path(out,name);t<-tempfile(tmpdir=out);write.csv(x,t,row.names=FALSE,na="");stopifnot(file.rename(t,p))}
save_rds <- function(x,name){p<-file.path(out,name);t<-tempfile(tmpdir=out);saveRDS(x,t);readRDS(t);stopifnot(file.rename(t,p))}
groups <- function(z)split(seq_len(nrow(z)),z$patient_id)
sample_rows <- function(g)unlist(g[sample.int(length(g),length(g),replace=TRUE)],use.names=FALSE)
rho <- function(x,y)if(length(x)>=3 && length(unique(x))>1 && length(unique(y))>1)cor(x,y,method="spearman") else NA_real_
pvalue <- function(x,y)if(is.finite(rho(x,y)))suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)$p.value) else NA_real_
ci <- function(x){good<-x[is.finite(x)];if(length(good)>=.9*B)unname(quantile(good,c(.025,.975))) else c(NA_real_,NA_real_)}
one_eye <- function(z){z<-z[order(z$patient_id,z$eye_id),,drop=FALSE];z[!duplicated(z$patient_id),,drop=FALSE]}
retained <- d[!is.na(d$removed)&d$removed==0&is.finite(d$va6_logmar),,drop=FALSE]
eligible8 <- retained[is.finite(retained$ct8),,drop=FALSE]
eligible6 <- retained[is.finite(retained$ct6),,drop=FALSE]
common <- retained[is.finite(retained$ct6)&is.finite(retained$ct8),,drop=FALSE]
stopifnot(nrow(eligible8)>4, all(eligible8$ct8==eligible8$ct6+eligible8$d7+eligible8$d8))

run_correlation <- function(z,x,label,seed){
 g<-groups(z);set.seed(seed)
 boot<-replicate(B,{ii<-sample_rows(g);rho(z[[x]][ii],z$va6_logmar[ii])})
 cc<-ci(boot);one<-one_eye(z)
 list(result=data.frame(analysis=label,score=x,n_eyes=nrow(z),n_patients=length(g),
  rho=rho(z[[x]],z$va6_logmar),ci_low=cc[1],ci_high=cc[2],bootstrap_attempted=B,
  bootstrap_valid=sum(is.finite(boot)),seed=seed,p_nominal_eye_level=pvalue(z[[x]],z$va6_logmar),
  one_eye_n=nrow(one),rho_one_eye_per_patient=rho(one[[x]],one$va6_logmar),
  p_one_eye_per_patient=pvalue(one[[x]],one$va6_logmar),
  p_method=if(nrow(z)==length(g))"Spearman; independent complete-pair eyes" else "Nominal eye-level Spearman; bilateral dependence not adjusted in this p value"),boot=boot)
}
main8<-run_correlation(eligible8,"ct8","CT8 planned secondary; all eligible retained eyes",seed_ct8)
# Reuse the original CT6 seed so the full CT6 row exactly reproduces R01.
main6<-run_correlation(eligible6,"ct6","CT6 existing secondary; all eligible retained eyes",2026110401L)
full<-rbind(main6$result,main8$result)
write_csv(full,"continuous_full_cohort_correlations.csv")

# Paired comparisons use the same rows and the same sampled patients for both
# scores. Their difference is a descriptive association comparison, not a test
# of incremental prediction or model performance.
g<-groups(common);set.seed(seed_pair)
pairboot<-t(replicate(B,{ii<-sample_rows(g);a<-rho(common$ct6[ii],common$va6_logmar[ii]);b<-rho(common$ct8[ii],common$va6_logmar[ii]);c(ct6=a,ct8=b,delta_ct8_minus_ct6=b-a)}))
point<-c(ct6=rho(common$ct6,common$va6_logmar),ct8=rho(common$ct8,common$va6_logmar))
point<-c(point,delta_ct8_minus_ct6=unname(point["ct8"]-point["ct6"]))
one<-one_eye(common);onepoint<-c(ct6=rho(one$ct6,one$va6_logmar),ct8=rho(one$ct8,one$va6_logmar))
onepoint<-c(onepoint,delta_ct8_minus_ct6=unname(onepoint["ct8"]-onepoint["ct6"]))
paired<-do.call(rbind,lapply(names(point),function(v){cc<-ci(pairboot[,v]);data.frame(metric=v,
 n_eyes=nrow(common),n_patients=length(g),estimate=unname(point[v]),ci_low=cc[1],ci_high=cc[2],
 bootstrap_attempted=B,bootstrap_valid=sum(is.finite(pairboot[,v])),seed=seed_pair,
 one_eye_n=nrow(one),one_eye_estimate=unname(onepoint[v]),interpretation="Exploratory paired association comparison; not incremental prediction")}))
write_csv(paired,"ct6_ct8_paired_comparison.csv")

# Monotone low-vision codes do not affect rank order. A chart-only sensitivity
# addresses the influence of including qualitative low-vision observations.
chart8<-eligible8[eligible8$va6_type=="chart"&!is.na(eligible8$va6_type),,drop=FALSE]
chart<-if(nrow(chart8)>=5)run_correlation(chart8,"ct8","Sensitivity: chart-acuity outcomes only",seed_chart) else NULL
if(!is.null(chart))write_csv(chart$result,"ct8_chart_acuity_sensitivity.csv")

# This four-test score-family sensitivity includes CT8 beside the three CT6 tests.
# The five planned quantitative-imaging associations use a separate correction.
old<-read.csv(file.path(root,"results","secondary","prespecified_spearman.csv"))
old<-old[old$family=="CT6 secondary correlations",,drop=FALSE]
stopifnot(nrow(old)==3)
bh<-rbind(data.frame(test=paste(old$x,old$y,sep=" vs "),p_nominal_eye_level=old$p_nominal_eye_level,p_one_eye_per_patient=old$p_one_eye_per_patient),
 data.frame(test="ct8 vs va6_logmar",p_nominal_eye_level=main8$result$p_nominal_eye_level,p_one_eye_per_patient=main8$result$p_one_eye_per_patient))
bh$q_BH_supplementary_four_tests<-p.adjust(bh$p_nominal_eye_level,"BH")
bh$q_BH_supplementary_four_tests_one_eye<-p.adjust(bh$p_one_eye_per_patient,"BH")
write_csv(bh,"supplementary_four_test_BH_check.csv")

# Counts and distributions for the added domains and missing presenting VA.
sets<-list(all_eyes=d,retained_numeric_six_month_VA=retained,CT8_eligible=eligible8,
 CT8_eligible_initial_VA_available=eligible8[is.finite(eligible8$initial_logmar),,drop=FALSE],
 CT8_eligible_initial_VA_unavailable=eligible8[!is.finite(eligible8$initial_logmar),,drop=FALSE],
 retained_initial_VA_unavailable=retained[!is.finite(retained$initial_logmar),,drop=FALSE])
counts<-do.call(rbind,lapply(names(sets),function(n){z<-sets[[n]];data.frame(group=n,n_eyes=nrow(z),n_patients=length(unique(z$patient_id)),
 initial_VA_numeric=sum(is.finite(z$initial_logmar)),ots_numeric=sum(is.finite(z$ots_raw)),ct6_exact=sum(is.finite(z$ct6)),ct8_exact=sum(is.finite(z$ct8)),
 six_month_numeric_VA=sum(is.finite(z$va6_logmar)),low_vision_codes=sum(z$va6_type=="low_vision",na.rm=TRUE),poor_outcome=sum(z$poor6m==1,na.rm=TRUE))}))
write_csv(counts,"ct8_analysis_cohort_counts.csv")
domains<-do.call(rbind,lapply(names(sets),function(n)do.call(rbind,lapply(c("d7","d8"),function(v){x<-sets[[n]][[v]];data.frame(group=n,domain=v,n_eyes=length(x),present=sum(x==1,na.rm=TRUE),absent=sum(x==0,na.rm=TRUE),unknown=sum(!is.finite(x)))}))))
write_csv(domains,"d7_d8_counts.csv")
numeric_desc<-do.call(rbind,lapply(names(sets),function(n)do.call(rbind,lapply(c("ct6","ct8","va6_logmar","initial_logmar","ots_raw"),function(v){x<-sets[[n]][[v]];x<-x[is.finite(x)];q<-if(length(x))quantile(x,c(.25,.5,.75),names=FALSE) else rep(NA_real_,3);data.frame(group=n,variable=v,n_observed=length(x),mean=if(length(x))mean(x) else NA_real_,sd=if(length(x)>1)sd(x) else NA_real_,median=q[2],q1=q[1],q3=q[3],minimum=if(length(x))min(x) else NA_real_,maximum=if(length(x))max(x) else NA_real_)}))))
write_csv(numeric_desc,"subgroup_numeric_descriptives.csv")
miss<-d[!is.finite(d$ct8),c("eye_id","patient_id","removed","va6_logmar","initial_logmar","ct6","ct8_lower","ct8_upper","ct8_unresolved_domains",paste0("d",1:8)),drop=FALSE]
miss$eligible_outcome_for_continuous_analysis<-!is.na(miss$removed)&miss$removed==0&is.finite(miss$va6_logmar)
miss$unresolved_domain_names<-apply(miss[paste0("d",1:8)],1,function(x)paste(paste0("D",which(!is.finite(x))),collapse=";"))
write_csv(miss,"missing_ct8_logical_bounds.csv")
write_csv(eligible8[c("eye_id","patient_id","initial_logmar","ots_raw","va6_logmar","va6_type","ct6","ct8","d7","d8")],"ct8_continuous_analysis_rows.csv")
save_rds(list(ct8_full=main8$boot,ct6_full=main6$boot,paired_common=pairboot,ct8_chart_only=if(!is.null(chart))chart$boot else NULL),"ct8_continuous_bootstrap.rds")

draw<-function(){
 par(mfrow=c(1,2),mar=c(4.6,4.5,5.0,1),oma=c(1.5,0,0,0),bty="l",las=1,family="sans")
 for(i in 1:2){z<-if(i==1)eligible6 else eligible8;score<-c("ct6","ct8")[i];a<-full[i,]
  set.seed(2026110610L+i);plot(jitter(z[[score]],amount=.06),z$va6_logmar,pch=16,col="#1F5D7D99",xlim=c(-.25,if(i==1)6.25 else 8.25),ylim=c(-.1,max(retained$va6_logmar)+.12),xlab=toupper(score),ylab="Six-month BCVA (logMAR; higher is worse)",main="")
  mtext(paste(toupper(score),"and six-month vision"),side=3,line=3.1,cex=1.05,font=2)
  mtext(sprintf("rho %.3f; 95%% patient-bootstrap CI %.3f to %.3f",a$rho,a$ci_low,a$ci_high),side=3,line=1.55,cex=.75)
  mtext(sprintf("%d eyes / %d patients; no presenting-VA restriction",a$n_eyes,a$n_patients),side=3,line=.4,cex=.72)
 }
 mtext("Association analyses; assigned low-vision codes included, removed eyes excluded.",side=1,outer=TRUE,line=.2,cex=.75)
}
for(ext in c("pdf","png")){name<-paste0("continuous_ct8_01_full_cohort_correlations.",ext);tmp<-tempfile(tmpdir=figdir,fileext=paste0(".",ext));if(ext=="pdf")pdf(tmp,width=10.5,height=4.9,useDingbats=FALSE) else png(tmp,width=3150,height=1470,res=300,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"));draw();invisible(dev.off());stopifnot(file.rename(tmp,file.path(figdir,name)))}
notes<-c("Additional agreed secondary analysis: exact CT8 versus continuous numeric six-month BCVA among all eligible retained eyes. No baseline VA or OTS restriction; no numeric acuity assigned to an eye removed.",
 "Spearman rho with 2,000 patient-cluster percentile bootstrap CIs; whole patients and their eligible fellow eyes sampled together. CI withheld if fewer than 90% finite replicates. The ordinary two-sided Spearman p value is nominal at eye level if bilateral eyes enter; independent-eye sensitivity keeps the lowest eligible eye_id per patient.",
 "CT8 and six-month acuity form a secondary analysis. CT6 and quantitative-CT multiplicity families are reported separately. A supplementary family of four (CT6 versus VA, OTS, POTS; CT8 versus VA) is reported separately for multiplicity transparency.",
 "CT6 and CT8 are compared on identical complete rows with paired patient-bootstrap differences in rho. This exploratory difference is not incremental prediction, not an adjusted regression effect, and not a comparison of model AUC.",
 "Chart-only CT8 sensitivity excludes all assigned qualitative low-vision numerical values. Main rank analyses include them; these codes are conventional assignments rather than direct chart acuity measurements.",
 "Patients lacking numeric presenting VA are included whenever CT8 and follow-up numeric VA are available. Their subgroup is described without fitting a small subgroup regression or performing subgroup significance tests.",
 "D7/D8 counts and unresolved CT8 logical bounds are descriptive. Lower and upper bounds are possible scores, not imputations or confidence intervals. No main-analysis missing CT8 value is replaced by either bound.",
 paste("Bootstrap seeds:",seed_ct8,"CT8 full;",seed_pair,"paired comparison;",seed_chart,"chart-only; 2026110401 original CT6 full."),paste("R version:",R.version.string))
writeLines(notes,file.path(out,"METHODS_CT8_continuous.txt"))
findings<-c(sprintf("CT8 full retained-eye cohort: %d eyes / %d patients; rho %.4f, 95%% patient-bootstrap CI %.4f to %.4f; nominal eye-level p %.6g. One-eye sensitivity: %d patients, rho %.4f, p %.6g.",main8$result$n_eyes,main8$result$n_patients,main8$result$rho,main8$result$ci_low,main8$result$ci_high,main8$result$p_nominal_eye_level,main8$result$one_eye_n,main8$result$rho_one_eye_per_patient,main8$result$p_one_eye_per_patient),
 sprintf("CT6 full retained-eye cohort: %d eyes / %d patients; rho %.4f, 95%% patient-bootstrap CI %.4f to %.4f.",main6$result$n_eyes,main6$result$n_patients,main6$result$rho,main6$result$ci_low,main6$result$ci_high),
 sprintf("Exploratory same-cohort comparison (%d eyes / %d patients): CT8 minus CT6 rho %.4f, paired patient-bootstrap CI %.4f to %.4f. This is not evidence of incremental prediction.",nrow(common),length(g),paired$estimate[3],paired$ci_low[3],paired$ci_high[3]),
 sprintf("CT8-eligible eyes lacking numeric presenting VA: %d eyes / %d patients; descriptive subgroup only.",nrow(sets$CT8_eligible_initial_VA_unavailable),length(unique(sets$CT8_eligible_initial_VA_unavailable$patient_id))),
 sprintf("Unresolved CT8 totals: %d eyes overall; %d otherwise eligible numeric-VA retained eyes. See individual logical bounds; no imputation used.",nrow(miss),sum(miss$eligible_outcome_for_continuous_analysis)))
writeLines(findings,file.path(out,"FINDINGS_CT8_continuous.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat("CT8 CONTINUOUS SECONDARY ANALYSIS COMPLETE\n");print(full,row.names=FALSE);print(paired,row.names=FALSE);print(counts,row.names=FALSE)
