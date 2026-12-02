# Clinical descriptions and supplementary analyses.
# Earlier exploratory analyses occurred; this is not a preregistered protocol.
# Inputs are prepared by prepare_data.py; this script never edits source workbooks.
# Reproducibility: base R; 2,000 patient-cluster bootstrap replicates.
# Fixed patient-cluster bootstrap seeds.
options(stringsAsFactors = FALSE, digits = 10, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else getwd()
input <- file.path(root, "data", "analysis.csv")
outdir <- file.path(root, "results", "secondary")
figdir <- file.path(root, "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root,"logs"), recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(input))
d <- read.csv(input, na.strings = c("", "NA", "NaN"), check.names = FALSE,
              fileEncoding = "UTF-8", stringsAsFactors = FALSE)
required <- c("eye_id", "patient_id", "source_row", "age", "sex", "side", "ogi",
 "injury_type", "initial_logmar", "initial_va_type", "va6_logmar", "va6_type",
 "va6_category", "va12_logmar", "va12_type", "poor6m", "removed", "followup_months",
 "ots_raw", "ots_category", "pots_eligible", "pots_raw", "pots_category", "ct6", "ct8",
 paste0("d",1:8), "ct_axial_ratio", "ct_ac_difference_mm", "ct_vitreous_hu_difference")
stopifnot(all(required %in% names(d)), !anyDuplicated(d$eye_id), !anyNA(d$patient_id))
num <- function(x) suppressWarnings(as.numeric(x))
binary <- function(x) {
 if (is.logical(x)) return(as.integer(x))
 z <- tolower(trimws(as.character(x)))
 ans <- rep(NA_integer_, length(z))
 ans[z %in% c("1","true","evet","var","yes","present")] <- 1L
 ans[z %in% c("0","false","hayır","hayir","yok","no","absent")] <- 0L
 ans
}
quantitative_ct <- c("ct_axial_injured_mm","ct_axial_fellow_mm","ct_axial_ratio",
 "ct_ac_injured_mm","ct_ac_fellow_mm","ct_ac_difference_mm",
 "ct_vitreous_hu_injured","ct_vitreous_hu_fellow","ct_vitreous_hu_difference",
 "ct_proptosis_mm","ct_globe_position_difference_mm","ct_fracture_defect_mm")
numeric_cols <- intersect(c("age", "source_row", "initial_logmar", "va6_logmar",
 "va6_category", "va12_logmar", "followup_months", "ots_raw", "ots_category",
 "pots_raw", "pots_category", "ct6", "ct8", paste0("d",1:8),
 quantitative_ct), names(d))
for (v in numeric_cols) d[[v]] <- num(d[[v]])
for (v in c("ogi", "poor6m", "removed", "pots_eligible")) d[[v]] <- binary(d[[v]])
stopifnot(all(is.na(d$va6_logmar[d$removed==1 & !is.na(d$removed)])),
          all(is.na(d$va12_logmar[d$removed==1 & !is.na(d$removed)])))
d$patient_id <- as.character(d$patient_id)
d$eye_id <- as.character(d$eye_id)
B <- 2000L
write_table <- function(x, filename) {
 path <- file.path(outdir, filename); tmp <- tempfile(pattern=paste0(".",filename,"-"),tmpdir=outdir)
 write.csv(x, tmp, row.names=FALSE, na="", fileEncoding="UTF-8")
 stopifnot(file.rename(tmp,path))
}
save_rds_atomic <- function(x,path) {
 tmp <- tempfile(pattern=paste0(".",basename(path),"-"),tmpdir=dirname(path))
 saveRDS(x,tmp); readRDS(tmp); stopifnot(file.rename(tmp,path)); invisible(NULL)
}
number_summary <- function(x, name) {
 z <- x[is.finite(x)]
 q <- if(length(z)) quantile(z, c(.25,.5,.75), names=FALSE) else rep(NA_real_,3)
 data.frame(variable=name, n_total=length(x), n_observed=length(z), n_missing=sum(!is.finite(x)),
  mean=if(length(z)) mean(z) else NA_real_, sd=if(length(z)>1) sd(z) else NA_real_,
  median=q[2], q1=q[1], q3=q[3], minimum=if(length(z)) min(z) else NA_real_,
  maximum=if(length(z)) max(z) else NA_real_)
}
category_summary <- function(x, name) {
 z <- ifelse(is.na(x), "Missing", as.character(x))
 tt <- table(z, useNA="no")
 data.frame(variable=name, level=names(tt), n=as.integer(tt), denominator=length(x), percent=100*as.integer(tt)/length(x))
}

# All counts are eye-level unless explicitly labelled as patient counts.
cohort <- data.frame(metric=c("Eyes", "Patients", "Patients with two or more eyes", "Open globe eyes",
 "Closed globe eyes", "Six-month binary outcome observed", "Six-month poor outcome",
 "Six-month measured/coded numeric VA observed", "One-year numeric VA observed", "Eye removal",
 "OTS raw observed", "POTS raw observed", "CT6 observed", "CT8 observed"),
 value=c(nrow(d), length(unique(d$patient_id)),sum(table(d$patient_id)>1),sum(d$ogi==1,na.rm=TRUE),
 sum(d$ogi==0,na.rm=TRUE),sum(!is.na(d$poor6m)),sum(d$poor6m==1,na.rm=TRUE),
 sum(is.finite(d$va6_logmar)),sum(is.finite(d$va12_logmar)),sum(d$removed==1,na.rm=TRUE),
 sum(is.finite(d$ots_raw)),sum(is.finite(d$pots_raw)),sum(is.finite(d$ct6)),sum(is.finite(d$ct8))))
write_table(cohort,"cohort_counts.csv")
patient_first<-d[order(d$patient_id,d$eye_id),,drop=FALSE]
patient_first<-patient_first[!duplicated(patient_first$patient_id),,drop=FALSE]
write_table(number_summary(patient_first$age,"age"),"patient_age_descriptives.csv")
write_table(category_summary(patient_first$sex,"sex"),"patient_sex_descriptives.csv")
descriptive_numeric <- c("age","followup_months","initial_logmar","va6_logmar","va12_logmar",
 "ots_raw","pots_raw","ct6","ct8", quantitative_ct)
descriptive_numeric <- unique(intersect(descriptive_numeric,names(d)))
applicable_for <- function(v) {
 if(v=="pots_raw") d$pots_eligible==1 & !is.na(d$pots_eligible) else
  if(v %in% c("ct_axial_ratio","ct_ac_difference_mm","ct_vitreous_hu_difference","ct_globe_position_difference_mm")) !(d[[paste0(v,"_status")]] %in% c("bilateral_injury","aphakia","lens_dislocation","lens_deformity")) else
  if(v=="ct_fracture_defect_mm") !is.na(d$ct_orbital_fracture) & d$ct_orbital_fracture==1 else
  if(v=="va6_logmar") d$removed==0 & !is.na(d$removed) else
  if(v=="va12_logmar") d$removed==0&!is.na(d$removed) else rep(TRUE,nrow(d))
}
write_table(do.call(rbind,lapply(descriptive_numeric,function(v){
 eligible <- applicable_for(v)
 result <- number_summary(d[[v]][eligible],v)
 names(result)[names(result)=="n_total"] <- "n_applicable"
 cbind(result[1],n_total=nrow(d),result[-1],n_not_applicable=sum(!eligible))
})),"numeric_descriptives.csv")
descriptive_categorical <- c("sex","side","ogi","injury_type","zone","initial_va_type","va6_type",
 "va6_category","va12_type","poor6m","removed","ots_category","pots_eligible","pots_category","ct6","ct8")
descriptive_categorical <- intersect(descriptive_categorical,names(d))
write_table(do.call(rbind,lapply(descriptive_categorical,function(v)category_summary(d[[v]],v))),"categorical_descriptives.csv")
missing_vars <- unique(c("initial_logmar","va6_logmar","va12_logmar","poor6m","ots_raw","pots_raw",
 "ct6","ct8",paste0("d",1:8),"ct_axial_ratio","ct_ac_difference_mm","ct_vitreous_hu_difference","ct_globe_position_difference_mm","ct_fracture_defect_mm"))
missingness <- do.call(rbind,lapply(missing_vars,function(v){
 applicable <- applicable_for(v)
 data.frame(variable=v, n_applicable=sum(applicable), n_observed=sum(!is.na(d[[v]])&applicable),
 n_missing=sum(is.na(d[[v]])&applicable), n_not_applicable=sum(!applicable),
 missing_percent=100*sum(is.na(d[[v]])&applicable)/sum(applicable))
}))
write_table(missingness,"missingness.csv")
domains <- do.call(rbind,lapply(paste0("d",1:8),function(v){
 x <- d[[v]]; data.frame(domain=v,present=sum(x==1,na.rm=TRUE),absent=sum(x==0,na.rm=TRUE),
 unknown=sum(is.na(x)),evaluable=sum(!is.na(x)),percent_present=100*mean(x,na.rm=TRUE))
}))
write_table(domains,"ct_domain_descriptives.csv")
binary_breakdown <- do.call(rbind,lapply(c("All","Open globe","Closed globe","Eye retained","Eye removed"),function(g){
 idx <- switch(g,All=rep(TRUE,nrow(d)),"Open globe"=d$ogi==1,"Closed globe"=d$ogi==0,
 "Eye retained"=d$removed==0,"Eye removed"=d$removed==1)
 idx[is.na(idx)] <- FALSE; x<-d$poor6m[idx]
 data.frame(group=g,n_total=sum(idx),poor=sum(x==1,na.rm=TRUE),not_poor=sum(x==0,na.rm=TRUE),unknown=sum(is.na(x)),
 observed_denominator=sum(!is.na(x)),poor_percent=if(sum(!is.na(x)))100*mean(x,na.rm=TRUE) else NA_real_)
}))
write_table(binary_breakdown,"poor_outcome_breakdown.csv")

# Bootstrap whole patients, including all their eligible eyes whenever sampled.
cluster_indices <- function(dd) split(seq_len(nrow(dd)),dd$patient_id)
resample_rows <- function(groups) unlist(groups[sample.int(length(groups),length(groups),replace=TRUE)],use.names=FALSE)
cor_specs <- data.frame(family=rep("CT6 secondary correlations",3),x=rep("ct6",3),
 y=c("va6_logmar","ots_raw","pots_raw"),stringsAsFactors=FALSE)
correlation_results <- vector("list",nrow(cor_specs))
correlation_boot <- list()
for(i in seq_len(nrow(cor_specs))) {
 sp <- cor_specs[i,]; dd<-d[is.finite(d[[sp$x]]) & is.finite(d[[sp$y]]),,drop=FALSE]
 x<-dd[[sp$x]]; y<-dd[[sp$y]]; groups<-cluster_indices(dd)
 valid <- nrow(dd)>=5 && length(unique(x))>1 && length(unique(y))>1
 rho<-p_nominal<-lo<-hi<-p_independent<-rho_independent<-NA_real_; boots<-numeric(0)
 # The deterministic eye selection is defined before seeing association results.
 one <- dd[order(dd$patient_id,dd$eye_id),,drop=FALSE]
 one <- one[!duplicated(one$patient_id),,drop=FALSE]
 if(valid) {
  rho<-cor(x,y,method="spearman")
  p_nominal<-suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)$p.value)
  if(nrow(one)>=5 && length(unique(one[[sp$x]]))>1 && length(unique(one[[sp$y]]))>1) {
   rho_independent<-cor(one[[sp$x]],one[[sp$y]],method="spearman")
   p_independent<-suppressWarnings(cor.test(one[[sp$x]],one[[sp$y]],method="spearman",exact=FALSE)$p.value)
  }
  set.seed(2026110400+i)
  boots<-replicate(B,{ii<-resample_rows(groups); xx<-x[ii]; yy<-y[ii];
   if(length(unique(xx))<2 || length(unique(yy))<2) NA_real_ else cor(xx,yy,method="spearman")})
  good<-boots[is.finite(boots)]
  if(length(good)>=.9*B) {ci<-quantile(good,c(.025,.975),names=FALSE);lo<-ci[1];hi<-ci[2]}
 }
 # Nominal full-eye p/BH is explicitly labelled when a bilateral pair enters.
 # Deterministic one-eye p/BH is a separate sensitivity analysis.
 correlation_results[[i]]<-data.frame(family=sp$family,x=sp$x,y=sp$y,n_eyes=nrow(dd),n_patients=length(groups),
 rho=rho,ci_low=lo,ci_high=hi,bootstrap_requested=B,bootstrap_valid=sum(is.finite(boots)),
 p_nominal_eye_level=p_nominal,rho_one_eye_per_patient=rho_independent,
 p_one_eye_per_patient=p_independent,p_for_BH=p_nominal,
 p_method=if(nrow(dd)==length(groups))"Spearman; independent complete-pair eyes" else "Nominal eye-level Spearman; bilateral dependence not adjusted in this p value",
 stringsAsFactors=FALSE)
 correlation_boot[[paste(sp$x,sp$y,sep="__")]]<-boots
}
cors<-do.call(rbind,correlation_results)
cors$q_BH_within_family<-NA_real_
cors$q_BH_one_eye_sensitivity<-NA_real_
for(f in unique(cors$family)) {idx<-which(cors$family==f);cors$q_BH_within_family[idx]<-p.adjust(cors$p_for_BH[idx],method="BH",n=length(idx));cors$q_BH_one_eye_sensitivity[idx]<-p.adjust(cors$p_one_eye_per_patient[idx],method="BH",n=length(idx))}
quantdir <- file.path(root,"results","quantitative_CT")
rscript <- unname(Sys.which("Rscript"))
if (!nzchar(rscript)) rscript <- file.path(R.home("bin"), "Rscript")
code <- system2(rscript,c("--vanilla",shQuote(file.path(root,"R","quantitative_CT.R")),shQuote(root),shQuote(quantdir)))
if(code != 0L) stop("Quantitative CT module failed")
qct <- read.csv(file.path(quantdir,"quantitative_CT_family.csv"),stringsAsFactors=FALSE)
stopifnot(nrow(qct)==5, all(names(cors) %in% names(qct)))
cors <- rbind(cors, qct[,names(cors),drop=FALSE])
qboots <- readRDS(file.path(quantdir,"quantitative_CT_bootstraps.rds"))
for(x in qct$x) correlation_boot[[paste(x,"va6_logmar",sep="__")]] <- qboots[[x]]
write_table(cors,"prespecified_spearman.csv")
save_rds_atomic(correlation_boot,file.path(outdir,"spearman_cluster_bootstrap.rds"))

# Supplementary continuous-outcome model: exact same retained-eye complete cases.
lin <- d[is.finite(d$va6_logmar)&is.finite(d$initial_logmar)&is.finite(d$ct6)&d$removed==0&!is.na(d$removed),,drop=FALSE]
linear_ok <- nrow(lin)>=12 && length(unique(lin$ct6))>1 && length(unique(lin$initial_logmar))>1 && length(unique(lin$va6_logmar))>1
if(linear_ok) {
 m0<-lm(va6_logmar~initial_logmar,data=lin);m1<-lm(va6_logmar~initial_logmar+ct6,data=lin)
 g<-cluster_indices(lin);set.seed(2026110450)
 betaboot<-replicate(B,{bb<-lin[resample_rows(g),,drop=FALSE];
  if(length(unique(bb$ct6))<2 || length(unique(bb$initial_logmar))<2) NA_real_ else {
   fit<-tryCatch(lm(va6_logmar~initial_logmar+ct6,data=bb),error=function(e)NULL)
   if(is.null(fit)||fit$rank<3)NA_real_ else unname(coef(fit)["ct6"])
  }})
 bc<-if(sum(is.finite(betaboot))>=.9*B)quantile(betaboot[is.finite(betaboot)],c(.025,.975),names=FALSE) else c(NA_real_,NA_real_)
 modelstats<-do.call(rbind,lapply(list(initial_BCVA=m0,initial_BCVA_plus_CT6=m1),function(m){ss<-summary(m);data.frame(
  n_eyes=nobs(m),n_patients=length(g),r_squared=ss$r.squared,adjusted_r_squared=ss$adj.r.squared,
  apparent_RMSE=sqrt(mean(residuals(m)^2)),residual_SE=ss$sigma,AIC=AIC(m))}))
 modelstats$model<-rownames(modelstats);rownames(modelstats)<-NULL
 write_table(modelstats,"linear_model_comparison.csv")
 cf<-as.data.frame(coef(summary(m1)));cf$term<-rownames(cf);rownames(cf)<-NULL
 names(cf)[1:4]<-c("estimate","standard_error_OLS","t_OLS","p_OLS")
 ci<-confint(m1);cf$ci_low_OLS<-ci[,1];cf$ci_high_OLS<-ci[,2]
 cf$ci_low_patient_bootstrap<-ifelse(cf$term=="ct6",bc[1],NA_real_)
 cf$ci_high_patient_bootstrap<-ifelse(cf$term=="ct6",bc[2],NA_real_)
 write_table(cf,"linear_extended_coefficients.csv")
 r<-residuals(m1);fv<-fitted(m1);aux<-lm(I(r^2)~fv);bp<-length(r)*summary(aux)$r.squared
 diag<-data.frame(metric=c("Numeric complete-case eyes","Patients","Low-vision-coded outcome values",
 "Outcome at logMAR 0 floor","Outcome at logMAR 3 NLP code","Predictions below 0","Predictions above 3",
 "Shapiro-Wilk residual p","Auxiliary heteroscedasticity LM statistic","Auxiliary heteroscedasticity p",
 "Cook distance > 4/n","Maximum Cook distance","CT6 beta","CT6 beta bootstrap lower 95%",
 "CT6 beta bootstrap upper 95%","Valid beta bootstrap replicates","Apparent incremental R-squared"),
 value=c(nrow(lin),length(g),sum(lin$va6_type=="low_vision",na.rm=TRUE),sum(lin$va6_logmar==0),
 sum(lin$va6_logmar==3),sum(fv<0),sum(fv>3),if(length(unique(r))>2)shapiro.test(r)$p.value else NA_real_,
 bp,pchisq(bp,df=1,lower.tail=FALSE),sum(cooks.distance(m1)>4/nrow(lin)),max(cooks.distance(m1)),
 unname(coef(m1)["ct6"]),bc[1],bc[2],sum(is.finite(betaboot)),summary(m1)$r.squared-summary(m0)$r.squared))
 write_table(diag,"linear_diagnostics.csv")
 save_rds_atomic(list(base=m0,extended=m1,bootstrap_ct6_beta=betaboot),file.path(outdir,"linear_models.rds"))
}

# Annual complications: investigator-confirmed 10-14 month assessments; shorter
# follow-up entries do not establish annual status. Eye removal is separate.
annual_eligible <- is.finite(d$followup_months)&d$followup_months>=10 & d$removed==0 & !is.na(d$removed)
source(file.path(root, "R", "annual_outcome_labels.R"), local = TRUE)
annual_fields <- annual_outcome_dictionary$outcome
annual_table<-list();annual_levels<-list()
for(v in annual_fields) {
 recorded<-paste0(v,"_recorded");if(!recorded%in%names(d))next
 status_col<-paste0(v,"_year1_eligible_status")
 x<-if(status_col%in%names(d))d[[status_col]][annual_eligible] else d[[recorded]][annual_eligible]
 xb<-binary(x)
 description <- annual_outcome_dictionary[annual_outcome_dictionary$outcome == v, , drop = FALSE]
 annual_table[[v]]<-data.frame(description,eligible_retained_eyes=sum(annual_eligible),
  present=sum(xb==1,na.rm=TRUE),absent=sum(xb==0,na.rm=TRUE),unknown=sum(is.na(xb)),
  evaluable=sum(!is.na(xb)),percent_present=if(sum(!is.na(xb)))100*mean(xb,na.rm=TRUE) else NA_real_,
  excluded_FU_under_10=sum(is.finite(d$followup_months)&d$followup_months<10),
  excluded_eye_removal=sum(d$removed==1,na.rm=TRUE))
 annual_levels[[v]]<-category_summary(d[[recorded]][annual_eligible],v)
 annual_levels[[v]]$outcome_label <- description$outcome_label
 annual_levels[[v]]$outcome_type <- description$outcome_type
}
write_table(do.call(rbind,annual_table),"annual_complications.csv")
write_table(do.call(rbind,annual_levels),"annual_complication_recorded_levels.csv")
if("followup_rd_recorded"%in%names(d)) {
 rd_raw<-binary(d$followup_rd_recorded)
 event<-if("rd_event_year1_confirmed"%in%names(d))binary(d$rd_event_year1_confirmed)==1 else rep(FALSE,nrow(d));event[is.na(event)]<-FALSE
 rdgroup<-rep("Unknown RD event status despite at least 10 months total follow-up",nrow(d))
 rdgroup[is.finite(d$followup_months)&d$followup_months<10]<-"Unknown RD event status; follow-up under 10 months"
 rdgroup[!is.finite(d$followup_months)]<-"Unknown RD event status and follow-up"
 no<-!is.na(rd_raw)&rd_raw==0
 rdgroup[no & is.finite(d$followup_months)&d$followup_months<10]<-"No recorded RD; follow-up under 10 months"
 rdgroup[no & is.finite(d$followup_months)&d$followup_months>=10&d$followup_months<12]<-"No recorded RD; 10 to under 12 months (incomplete 12-month ascertainment)"
 rdgroup[no & is.finite(d$followup_months)&d$followup_months>=12]<-"Recorded no RD with at least 12 months total follow-up (candidate negative)"
 rdgroup[d$removed==1 & !is.na(d$removed)]<-"Eye removal (competing anatomical outcome; no confirmed prior RD event)"
 rdgroup[event]<-"RD event within 12 months confirmed"
 rd_counts<-table(rdgroup)
 write_table(data.frame(category=names(rd_counts),n=as.integer(rd_counts)),"rd_ascertainment_disposition.csv")
}

# Publication-style R figures. No patient identifiers appear in plots.
theme_par<-function(...)par(family="sans",las=1,bty="l",col.axis="#374151",col.lab="#111827",col.main="#111827",...)
plot_both<-function(name,width,height,draw){
 pdftmp<-file.path(figdir,paste0(".",name,".tmp.pdf"));pngtmp<-file.path(figdir,paste0(".",name,".tmp.png"))
 pdf(pdftmp,width=width,height=height,family="Helvetica",useDingbats=FALSE);draw();invisible(dev.off())
 stopifnot(file.rename(pdftmp,file.path(figdir,paste0(name,".pdf"))))
 png(pngtmp,width=width,height=height,units="in",res=300,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"));draw();invisible(dev.off())
 stopifnot(file.rename(pngtmp,file.path(figdir,paste0(name,".png"))))
}
plot_both("secondary_01_missingness",9.2,6.0,function(){
 vars<-c("initial_logmar","va6_logmar","va12_logmar","ots_raw","pots_raw","ct6","ct8","ct_axial_ratio","ct_ac_difference_mm","ct_vitreous_hu_difference","ct_globe_position_difference_mm","ct_fracture_defect_mm")
 z<-missingness[match(vars,missingness$variable),];labs<-c("Presenting BCVA","6-month BCVA (retained)","1-year BCVA (retained)","OTS","POTS (eligible only)","CT6","CT8","Axial-length ratio","AC depth difference","Vitreous HU difference","Globe position difference","Fracture defect (fractured eyes)")
 oo<-rev(seq_len(nrow(z)));theme_par(mar=c(4.1,12.2,3.0,2.5),cex=.95)
 xx<-barplot(z$missing_percent[oo],names.arg=labs[oo],horiz=TRUE,col="#B97732",border=NA,xlim=c(0,max(35,z$missing_percent+10)),xlab="Missing among applicable eyes (%)",main="Availability of agreed analysis variables")
 text(z$missing_percent[oo]+.8,xx,paste0(z$n_missing[oo],"/",z$n_applicable[oo]),pos=4,cex=.83,col="#374151")
})
plot_both("secondary_02_va_distributions",8.0,5.4,function(){
 theme_par(mar=c(4.2,4.6,3.2,1.2));vals<-list(d$initial_logmar,d$va6_logmar,d$va12_logmar)
 labs<-c("Presentation","Six months","One year");boxplot(vals,names=labs,col=c("#D5E4EE","#B6D2E2","#83B1C9"),border="#36596E",outline=FALSE,
  ylim=c(-.08,3.5),ylab="BCVA (logMAR; higher is worse)",main="Recorded visual acuity across assessments")
 set.seed(2026110470);types<-list(d$initial_va_type,d$va6_type,d$va12_type)
 for(i in 1:3){v<-vals[[i]];ok<-is.finite(v);low<-types[[i]][ok]=="low_vision";points(jitter(rep(i,sum(ok)),amount=.13),v[ok],pch=ifelse(low,17,16),col=ifelse(low,"#A6532A80","#1F5D7D80"),cex=.75);mtext(paste0("n = ",sum(ok)),side=1,at=i,line=2.1,cex=.8)}
 legend("topleft",legend=c("Chart acuity","Assigned low-vision code"),pch=c(16,17),col=c("#1F5D7D","#A6532A"),bty="n",cex=.8)
 mtext("Eye removal and unavailable acuity are excluded; visits need not contain the same eyes.",side=3,line=.1,cex=.7,col="#555555")
})
plot_both("secondary_03_ct6_correlations",11.5,4.1,function(){
 theme_par(mfrow=c(1,3),mar=c(4.4,4.2,3.1,1.0),cex=.9)
 for(i in 1:3){sp<-cor_specs[i,];cc<-cors[i,];ok<-is.finite(d[[sp$x]])&is.finite(d[[sp$y]]);x<-d[[sp$x]][ok];y<-d[[sp$y]][ok]
  set.seed(2026110480+i);yl<-c("Six-month BCVA (logMAR)","OTS raw score","POTS raw score")[i]
  plot(jitter(x,amount=.065),y,pch=16,col="#1F5D7DA0",xlab="CT6",ylab=yl,xlim=c(-.25,6.25),main=c("CT6 and six-month vision","CT6 and OTS","CT6 and POTS")[i])
  mtext(sprintf("rho = %.2f; 95%% CI %.2f to %.2f; n = %d",cc$rho,cc$ci_low,cc$ci_high,cc$n_eyes),side=3,line=.1,cex=.72)
 }
})
plot_both("secondary_04_quantitative_ct_va",12,7.6,function(){
 theme_par(mfrow=c(2,3),mar=c(4.0,3.9,3.0,1.0),cex=.9)
 labels<-c("Axial-length ratio","Anterior-chamber difference (mm)","Vitreous HU difference",
           "Globe position difference (mm)","Largest fracture defect (mm)")
 for(i in seq_len(nrow(qct))){
  cc<-qct[i,]; key<-cc$x
  ok<-is.finite(d[[key]]) & is.finite(d$va6_logmar) & d$removed==0
  if(key=="ct_fracture_defect_mm") ok<-ok & !is.na(d$ct_orbital_fracture) & d$ct_orbital_fracture==1
  if(!sum(ok)) {
   plot.new();title(labels[i]);text(.5,.55,"No eligible complete pairs",cex=.9)
   next
  }
  plot(d[[key]][ok],d$va6_logmar[ok],pch=16,col="#1F5D7DA0",xlab=labels[i],
       ylab="Six-month BCVA (logMAR)",main=labels[i])
  mtext(sprintf("rho = %.2f; BH q = %.3f; n = %d",cc$rho,cc$q_BH_within_family,sum(ok)),side=3,line=.05,cex=.75)
 }
})
if(linear_ok)plot_both("secondary_05_linear_diagnostics",11.3,4.0,function(){
 theme_par(mfrow=c(1,3),mar=c(4.4,4.3,3.0,1.0),cex=.9)
 plot(fitted(m1),residuals(m1),pch=16,col="#1F5D7D99",xlab="Fitted six-month logMAR",ylab="Residual",main="Residuals and fitted values");abline(h=0,lty=2,col="#888888")
 qqnorm(residuals(m1),pch=16,col="#1F5D7D99",main="Residual normal Q-Q plot");qqline(residuals(m1),col="#B97732")
 plot(fitted(m1),lin$va6_logmar,pch=16,col="#1F5D7D99",xlab="Fitted six-month logMAR",ylab="Observed / coded six-month logMAR",main="Observed and fitted vision");abline(0,1,lty=2,col="#888888")
})
notes <- c(
 "The five-measure quantitative CT family comprises axial ratio, anterior-chamber depth difference, vitreous HU difference, signed globe position difference, and largest orbital-wall fracture defect among confirmed fractures. For inter-eye measures, bilateral injuries are excluded from the fellow-eye comparison. Aphakic eyes are excluded from the applicable denominator for anterior-chamber depth difference. Source column AI is the signed injured-minus-fellow globe position difference; positive values denote proptosis. BH adjusts the five estimable tests. The CT6 score association family uses three separate tests.",
 "All full-eye Spearman CIs use 2,000 patient-cluster bootstrap replicates. P values and their family BH adjustments use ordinary nominal eye-level Spearman tests; bilateral dependence is not adjusted in those p values and is explicitly labelled. Independent-eye p values and BH adjustments, selecting the lowest eligible eye_id per patient before examining association results, are reported separately as sensitivity analyses. Bilateral-pair presence is indicated by each row’s eye and patient counts.",
 "The missingness table distinguishes unavailable values from non-applicability: POTS uses eligible penetrating eyes; numeric follow-up VA uses retained eyes. One-year VA unavailable because of short follow-up remains missing rather than structurally inapplicable; only eye removal is structurally excluded from follow-up numeric VA. Numeric descriptives display the cohort size, the applicable denominator, observed measurements and the distinct counts for applicable missing and not applicable. Underlying raw CT readings remain descriptive.",
 "Continuous acuity analyses include assigned low-vision numerical codes. These are conventional numerical assignments, not direct chart measurements; eye-removal outcomes are excluded from numerical VA.",
 "Supplementary OLS models use exactly the same retained-eye complete cases. R-squared and RMSE are apparent, not internally validated predictive performance. CT6 coefficient CI uses 2,000 patient-cluster bootstrap replicates. Residual and bound/floor diagnostics are provided.",
 "Investigator-coded functional outcome at the 10–14-month examination: injured-eye BCVA at least two lines worse than the fellow eye, using medical records. The original yes/no/unknown records are retained without recalculation.",
 "First-year functional and anatomical status use the investigator-confirmed 10-14 month assessment definition, restricting to retained eyes with at least 10 months total follow-up. Findings entered in shorter-follow-up eyes do not establish annual status; unknown findings are excluded from each evaluable denominator.",
 "RD events are described separately from status complications: confirmed event within 12 months, recorded no RD with at least 12 months total follow-up (candidate negative requiring adequate ascertainment), incomplete ascertainment and competing eye removal. Total follow-up alone does not establish the exact event-free assessment time. No RD regression or naive 12-month event rate is estimated.",
 paste("R version:", R.version.string), paste("Input file:",basename(input)),
 "Fixed seeds: clinical-score correlation bootstrap 2026110401 through 2026110403; quantitative seeds in R/quantitative_CT.R; linear bootstrap 2026110450; visual jitter 2026110470 and 2026110481 through 2026110483.")
writeLines(notes,file.path(outdir,"METHODS_secondary.txt"),useBytes=TRUE)
finding_lines<-c(sprintf("Cohort: %d eyes from %d patients.",nrow(d),length(unique(d$patient_id))),
 sprintf("Poor six-month outcome: %d / %d observed outcomes; %d missing.",sum(d$poor6m==1,na.rm=TRUE),sum(!is.na(d$poor6m)),sum(is.na(d$poor6m))),
 sprintf("Annual retained-eye assessment cohort: %d; %d eyes have follow-up under 10 months; %d eye removal(s).",sum(annual_eligible),sum(d$followup_months<10,na.rm=TRUE),sum(d$removed==1,na.rm=TRUE)),
 apply(cors,1,function(z)sprintf("%s vs %s: %s eyes / %s patients; rho %.3f, cluster bootstrap 95%% CI %.3f to %.3f; nominal eye-level p %.4g, family BH q %.4g. One-eye sensitivity rho %.3f, p %.4g, BH q %.4g.",z["x"],z["y"],z["n_eyes"],z["n_patients"],as.numeric(z["rho"]),as.numeric(z["ci_low"]),as.numeric(z["ci_high"]),as.numeric(z["p_for_BH"]),as.numeric(z["q_BH_within_family"]),as.numeric(z["rho_one_eye_per_patient"]),as.numeric(z["p_one_eye_per_patient"]),as.numeric(z["q_BH_one_eye_sensitivity"]))))
if(linear_ok)finding_lines<-c(finding_lines,sprintf("Supplementary linear model (same %d eyes / %d patients): base R2 %.3f, extended R2 %.3f; CT6 beta %.3f logMAR per point, patient-bootstrap 95%% CI %.3f to %.3f.",nrow(lin),length(g),summary(m0)$r.squared,summary(m1)$r.squared,coef(m1)["ct6"],bc[1],bc[2]),
 sprintf("Linear diagnostics: %d / %d outcomes at logMAR 0; %d low-vision-coded outcomes; Shapiro residual p %.4g; %d fitted values below 0.",sum(lin$va6_logmar==0),nrow(lin),sum(lin$va6_type=="low_vision",na.rm=TRUE),shapiro.test(residuals(m1))$p.value,sum(fitted(m1)<0)))
if(exists("rdgroup"))finding_lines<-c(finding_lines,paste("RD disposition:",paste(names(table(rdgroup)),as.integer(table(rdgroup)),sep=" = ",collapse="; ")))
writeLines(finding_lines,file.path(outdir,"FINDINGS_secondary.txt"),useBytes=TRUE)
writeLines(capture.output(sessionInfo()),file.path(outdir,"sessionInfo.txt"))
cat("SECONDARY ANALYSIS COMPLETE\n")
print(cohort,row.names=FALSE)
print(cors[,c("family","x","y","n_eyes","n_patients","rho","ci_low","ci_high","p_for_BH","q_BH_within_family")],row.names=FALSE)
if(linear_ok){print(modelstats,row.names=FALSE);print(diag,row.names=FALSE)}
