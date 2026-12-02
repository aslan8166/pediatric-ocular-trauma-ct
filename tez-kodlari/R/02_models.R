# Binary clinical outcome models for the final paired and supplementary analyses.
# Fixed seeds are used for paired patient bootstrap resampling.
# Internal validation of model performance.
# The key secondary analysis compares OTS with OTS + CT6 for the composite endpoint.
# Run from project root: Rscript R/02_models.R [project_root]
# Re-render figures from saved fits: Rscript R/02_models.R [project_root] --figures-only
# Input is deidentified, eye-level data from prepare_data.py. No source edits.
# This script uses Firth coefficients/profile penalized-likelihood inference,
# FLIC probabilities, and paired patient-bootstrap optimism correction.
suppressPackageStartupMessages(library(logistf))
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1]) else normalizePath(getwd())
figures_only <- "--figures-only" %in% args
out <- file.path(root, "results", "models")
fig <- file.path(root, "figures")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create(fig, recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(root,"logs"), recursive=TRUE, showWarnings=FALSE)
log_path <- file.path(root,"logs",if(figures_only) "02_model_figures.log" else "02_models.log")
log_pending <- paste0(log_path,".inprogress")
sink(log_pending, split=TRUE)
options(stringsAsFactors=FALSE, warn=1)
seed <- 2026110402L
B <- as.integer(Sys.getenv("SELIN_BOOTSTRAP_MODELS", "2000"))
stopifnot(is.finite(B), B > 0)
set.seed(seed)
dat <- read.csv(file.path(root,"data","analysis.csv"), na.strings=c("","NA"),
                check.names=FALSE)
required <- c("eye_id","patient_id","poor6m","initial_logmar","ots_raw", "pots_raw", "ct6","ct8")
stopifnot(all(required %in% names(dat)), !anyDuplicated(dat$eye_id),
          !anyNA(dat$patient_id), all(dat$poor6m %in% c(0,1)))
dat$ots_worse10 <- (100-dat$ots_raw)/10
dat$pots_worse10 <- (100-dat$pots_raw)/10
writeLines(capture.output(sessionInfo()), file.path(out,"session_info.txt"))
control <- logistf.control(maxit=300, maxhs=0, maxstep=5,
                            lconv=1e-7,gconv=1e-7,xconv=1e-7)
plcontrol <- logistpl.control(maxit=500, maxhs=0)

capture_conditions <- function(expr) {
  warns <- character()
  result <- tryCatch(withCallingHandlers(expr, warning=function(w) {
    warns <<- c(warns,conditionMessage(w)); invokeRestart("muffleWarning")
  }), error=function(e)e)
  list(value=result, warnings=unique(warns))
}
save_rds_atomic <- function(x,path) {
  pending <- paste0(path,".pending")
  saveRDS(x,pending,compress="xz")
  stopifnot(is.list(readRDS(pending)),file.rename(pending,path))
}
auc_rank <- function(y,p) {
  n1 <- sum(y==1); n0 <- sum(y==0)
  if(!n1 || !n0 || any(!is.finite(p))) return(NA_real_)
  # Preserve exact score ties against floating-point matrix roundoff.
  p <- round(p,12)
  (sum(rank(p,ties.method="average")[y==1])-n1*(n1+1)/2)/(n1*n0)
}
stopifnot(auc_rank(c(0,1),c(.2,.8))==1,
          auc_rank(c(0,1),c(.5,.5))==.5,
          auc_rank(c(0,1),c(.8,.2))==0)

# Solve the FLIC intercept score while retaining the Firth slopes.
# Original fits are checked against logistf::flic below.
flic_coefficients <- function(fit, d) {
  X <- model.matrix(fit$formula,d)
  beta <- coef(fit)
  eta <- if(ncol(X)>1) as.vector(X[,-1,drop=FALSE] %*% beta[-1]) else rep(0,nrow(d))
  lo <- -100-max(abs(eta)); hi <- 100+max(abs(eta))
  beta[1] <- uniroot(function(a) sum(plogis(a+eta))-sum(d$poor6m),
                     interval=c(lo,hi),tol=1e-11)$root
  stopifnot(abs(mean(plogis(as.vector(X %*% beta)))-mean(d$poor6m))<1e-8)
  beta
}
fit_one <- function(formula,d,profile=FALSE) {
  if(length(unique(d$poor6m))<2) return(list(ok=FALSE,reason="single_outcome"))
  X <- model.matrix(formula,d)
  if(qr(X)$rank<ncol(X)) return(list(ok=FALSE,reason="rank_deficient_or_no_variation"))
  obj <- capture_conditions(logistf(formula=formula,data=d,pl=profile,
                                    control=control,plcontrol=plcontrol,model=TRUE))
  f <- obj$value
  if(inherits(f,"error")) return(list(ok=FALSE,reason=paste0("fit_error: ",conditionMessage(f))))
  if(any(!is.finite(coef(f))) || any(!is.finite(f$var)))
    return(list(ok=FALSE,reason="nonfinite_fit"))
  # Strict numerical-convergence check, with a small floating-point allowance.
  if(any(!is.finite(f$conv)) || any(abs(f$conv)>5e-7) ||
     any(grepl("maximum number|nonconverg|not converg|convergence.*not",obj$warnings,ignore.case=TRUE)))
    return(list(ok=FALSE,reason="firth_nonconvergence",warnings=obj$warnings,conv=f$conv))
  if(profile && (any(!is.finite(f$ci.lower)) || any(!is.finite(f$ci.upper)) ||
                 !length(f$pl.conv) || any(!is.finite(f$pl.conv)) || max(abs(f$pl.conv))>1e-4))
    return(list(ok=FALSE,reason="profile_nonconvergence",warnings=obj$warnings))
  bc <- capture_conditions(flic_coefficients(f,d))
  if(inherits(bc$value,"error")) return(list(ok=FALSE,reason="flic_intercept_failure"))
  list(ok=TRUE,fit=f,beta_flic=bc$value,formula=formula,warnings=obj$warnings)
}
predict_fit <- function(obj,d) plogis(as.vector(model.matrix(obj$formula,d) %*% obj$beta_flic))
calibration <- function(y,p) {
  lp <- qlogis(pmin(pmax(p,1e-12),1-1e-12))
  a <- capture_conditions(glm(y~1,offset=lp,family=binomial()))
  good <- function(o) !inherits(o$value,"error") && isTRUE(o$value$converged) &&
    all(is.finite(coef(o$value))) && !length(o$warnings)
  citl <- if(good(a)) unname(coef(a$value)[1]) else NA_real_
  slope <- NA_real_
  if(length(unique(lp))>1 && sd(lp)>1e-10) {
    b <- capture_conditions(glm(y~lp,family=binomial()))
    if(good(b)) slope <- unname(coef(b$value)[2])
  }
  c(citl=citl,slope=slope)
}
metrics <- function(y,p) c(auc=auc_rank(y,p),brier=mean((y-p)^2),calibration(y,p))
qsummary <- function(x) {
  x <- x[is.finite(x)]
  if(!length(x)) return(rep(NA_real_,5))
  unname(quantile(x,c(.025,.25,.5,.75,.975),type=7))
}
effects_all <- list(); performance_all <- list(); tests_all <- list()
delta_all <- list(); diagnostics_all <- list(); predictions_all <- list()
bootstrap_stability_all <- list(); objects <- list(); counter <- 0L

jobs <- list(
 ct6_unadjusted=list(vars="ct6",models=list(CT6=poor6m~ct6)),
 initial_ct6=list(vars=c("initial_logmar","ct6"),models=list(Clinical=poor6m~initial_logmar,
                  Clinical_CT6=poor6m~initial_logmar+ct6)),
 ots_ct6=list(vars=c("ots_worse10","ct6"),models=list(Clinical=poor6m~ots_worse10,
                  Clinical_CT6=poor6m~ots_worse10+ct6)),
 pots_ct6=list(vars=c("pots_worse10","ct6"),models=list(Clinical=poor6m~pots_worse10,
                  Clinical_CT6=poor6m~pots_worse10+ct6)),
 ct8_common_unadjusted=list(vars=c("ct6","ct8"),models=list(CT6=poor6m~ct6,CT8=poor6m~ct8)),
 initial_ct8_common=list(vars=c("initial_logmar","ct6","ct8"),models=list(Clinical=poor6m~initial_logmar,
                  Clinical_CT6=poor6m~initial_logmar+ct6,Clinical_CT8=poor6m~initial_logmar+ct8)),
 ots_ct8_common=list(vars=c("ots_worse10","ct6","ct8"),models=list(Clinical=poor6m~ots_worse10,
                  Clinical_CT6=poor6m~ots_worse10+ct6,Clinical_CT8=poor6m~ots_worse10+ct8)),
 pots_ct8_common=list(vars=c("pots_worse10","ct6","ct8"),models=list(Clinical=poor6m~pots_worse10,
                  Clinical_CT6=poor6m~pots_worse10+ct6,Clinical_CT8=poor6m~pots_worse10+ct8))
)

if(figures_only) {
  objects <- setNames(lapply(names(jobs),function(j)
    readRDS(file.path(out,paste0(j,"_models_bootstrap.rds")))),names(jobs))
  effects_all <- list(read.csv(file.path(out,"model_effects.csv")))
} else for(jobname in names(jobs)) {
  counter <- counter+1L; set.seed(seed+counter)
  j <- jobs[[jobname]]
  d <- dat[complete.cases(dat[,c("poor6m",j$vars),drop=FALSE]),,drop=FALSE]
  cat("\nJOB",jobname,"eyes",nrow(d),"patients",length(unique(d$patient_id)),
      "events",sum(d$poor6m),"\n")
  original <- lapply(j$models,fit_one,d=d,profile=TRUE)
  if(!all(vapply(original,function(o)isTRUE(o$ok),logical(1)))) {
    save_rds_atomic(original,file.path(out,paste0(jobname,"_failed_original.rds")))
    stop("Original model failed: ",jobname)
  }
  app <- matrix(NA_real_,nrow=length(original),ncol=4,
                dimnames=list(names(original),c("auc","brier","citl","slope")))
  for(m in names(original)) {
    o <- original[[m]]; f <- o$fit
    # Independent validation of intercept correction using documented package API.
    package_flic <- logistf::flic(f)
    stopifnot(max(abs(coef(package_flic)-o$beta_flic))<1e-5)
    p <- predict_fit(o,d); app[m,] <- metrics(d$poor6m,p)
    effects_all[[length(effects_all)+1L]] <- data.frame(job=jobname,model=m,n=nrow(d),
      events=sum(d$poor6m),term=names(coef(f)),beta_firth=unname(coef(f)),
      beta_flic=unname(o$beta_flic),or=exp(unname(coef(f))),
      ci_lower=exp(unname(f$ci.lower)),ci_upper=exp(unname(f$ci.upper)),
      p_profile=unname(f$prob),ci_method="95% profile penalized likelihood",
      stringsAsFactors=FALSE)
    predictions_all[[length(predictions_all)+1L]] <- data.frame(job=jobname,model=m,
      eye_id=d$eye_id,patient_id=d$patient_id,poor6m=d$poor6m,risk_flic=p)
    for(term in intersect(c("ct6","ct8"),names(coef(f)))) {
      ti <- which(names(coef(f))==term)
      test <- logistftest(f,test=ti,values=0,control=control)
      # The coefficient test must match the same-null profile test in the full fit.
      stopifnot(abs(unname(test$prob)-unname(f$prob[ti]))<1e-5)
      lr_chisq <- 2*unname(test$loglik["full"]-test$loglik["null"])
      stopifnot(is.finite(lr_chisq),lr_chisq>=-1e-8,
                abs(pchisq(lr_chisq,1,lower.tail=FALSE)-test$prob)<1e-7)
      tests_all[[length(tests_all)+1L]] <- data.frame(job=jobname,model=m,
        tested_term=term,df=1,p_penalized_lr=unname(test$prob),
        chisq_penalized_lr=lr_chisq,
        method="logistftest coefficient fixed at zero within full-model penalty")
    }
    cat(m,"ORs",paste(round(exp(coef(f)[-1]),3),collapse=", "),
        "AUC",round(app[m,"auc"],3),"Brier",round(app[m,"brier"],4),"\n")
  }
  # Save original estimates before the bootstrap for early review/checkpointing.
  write.csv(do.call(rbind,effects_all),file.path(out,"model_effects.csv"),row.names=FALSE)
  write.csv(do.call(rbind,tests_all),file.path(out,"ct_coefficient_tests.csv"),row.names=FALSE)
  write.csv(do.call(rbind,predictions_all),file.path(out,"fitted_probabilities.csv"),row.names=FALSE)
  nm <- names(original); k <- length(nm)
  train <- testm <- array(NA_real_,dim=c(B,k,4),
                  dimnames=list(NULL,nm,colnames(app)))
  betas <- lapply(original,function(o)matrix(NA_real_,B,length(o$beta_flic),
                    dimnames=list(NULL,names(o$beta_flic))))
  statuses <- data.frame(replicate=seq_len(B),status="not_attempted",warning_count=0L)
  ids <- unique(d$patient_id)
  ix_by_id <- split(seq_len(nrow(d)),factor(d$patient_id,levels=ids))
  for(b in seq_len(B)) {
    draw <- sample(seq_along(ids),length(ids),replace=TRUE)
    ix <- unlist(ix_by_id[draw],use.names=FALSE)
    db <- d[ix,,drop=FALSE]
    if(length(unique(db$poor6m))<2) {statuses$status[b]<-"single_outcome";next}
    fits <- lapply(j$models,fit_one,d=db,profile=FALSE)
    oks <- vapply(fits,function(o)isTRUE(o$ok),logical(1))
    if(!all(oks)) {
      statuses$status[b] <- paste(paste(names(fits)[!oks],vapply(fits[!oks],function(o)o$reason,""),sep=":"),collapse="; ")
      next
    }
    statuses$status[b] <- "valid_paired_models"
    statuses$warning_count[b] <- sum(vapply(fits,function(o)length(o$warnings),integer(1)))
    for(m in nm) {
      train[b,m,] <- metrics(db$poor6m,predict_fit(fits[[m]],db))
      testm[b,m,] <- metrics(d$poor6m,predict_fit(fits[[m]],d))
      betas[[m]][b,] <- fits[[m]]$beta_flic
    }
    if(b%%250==0) cat(jobname,"bootstrap",b,"/",B,"valid",sum(statuses$status=="valid_paired_models"),"\n")
  }
  valid <- statuses$status=="valid_paired_models"
  for(m in nm) {
    op_auc <- train[,m,"auc"]-testm[,m,"auc"]
    op_brier <- testm[,m,"brier"]-train[,m,"brier"]
    op_slope <- train[,m,"slope"]-testm[,m,"slope"]
    op_citl <- train[,m,"citl"]-testm[,m,"citl"]
    avg <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
    performance_all[[length(performance_all)+1L]] <- data.frame(job=jobname,model=m,
      eyes=nrow(d),patients=length(ids),events=sum(d$poor6m),attempted=B,valid_paired=sum(valid),
      auc_apparent=app[m,"auc"],auc_mean_optimism=avg(op_auc),auc_corrected=app[m,"auc"]-avg(op_auc),
      brier_apparent=app[m,"brier"],brier_mean_optimism=avg(op_brier),brier_corrected=app[m,"brier"]+avg(op_brier),
      citl_apparent=app[m,"citl"],citl_corrected=app[m,"citl"]-avg(op_citl),
      slope_apparent=app[m,"slope"],slope_corrected=app[m,"slope"]-avg(op_slope),
      valid_calibration_intercepts=sum(is.finite(op_citl)),valid_calibration_slopes=sum(is.finite(op_slope)),
      optimism_mcse_auc=sd(op_auc,na.rm=TRUE)/sqrt(sum(is.finite(op_auc))),
      optimism_mcse_brier=sd(op_brier,na.rm=TRUE)/sqrt(sum(is.finite(op_brier))))
    for(metric in c("auc","brier","citl","slope")) {
      qq <- qsummary(testm[,m,metric])
      bootstrap_stability_all[[length(bootstrap_stability_all)+1L]] <- data.frame(job=jobname,model=m,
        quantity=paste0("bootstrap_refit_on_original_",metric),n_valid=sum(is.finite(testm[,m,metric])),
        q025=qq[1],q25=qq[2],median=qq[3],q75=qq[4],q975=qq[5],
        interpretation="Refit stability distribution; NOT a confidence interval for optimism-corrected performance")
    }
  }
  if(k>1) for(pair in combn(nm,2,simplify=FALSE)) {
    a <- pair[1]; z <- pair[2]
    da_app <- app[z,"auc"]-app[a,"auc"]
    db_app <- app[z,"brier"]-app[a,"brier"]
    da_op <- (train[,z,"auc"]-train[,a,"auc"])-(testm[,z,"auc"]-testm[,a,"auc"])
    db_op <- (testm[,z,"brier"]-testm[,a,"brier"])-(train[,z,"brier"]-train[,a,"brier"])
    delta_all[[length(delta_all)+1L]] <- data.frame(job=jobname,model_a=a,model_b=z,
      contrast="model_b minus model_a",n=nrow(d),events=sum(d$poor6m),valid=sum(is.finite(da_op)),
      delta_auc_apparent=da_app,delta_auc_corrected=da_app-mean(da_op,na.rm=TRUE),
      delta_brier_apparent=db_app,delta_brier_corrected=db_app+mean(db_op,na.rm=TRUE),
      interpretation="Positive delta AUC / negative delta Brier favors model_b; corrected estimates exploratory")
  }
  diagnostics_all[[jobname]] <- as.data.frame(table(statuses$status),stringsAsFactors=FALSE)
  names(diagnostics_all[[jobname]]) <- c("status","count")
  diagnostics_all[[jobname]]$job <- jobname
  write.csv(statuses,file.path(out,paste0(jobname,"_bootstrap_status.csv")),row.names=FALSE)
  objects[[jobname]] <- list(data=d,original=original,apparent=app,train=train,test=testm,
                             coefficients=betas,status=statuses,seed=seed+counter)
  save_rds_atomic(objects[[jobname]],file.path(out,paste0(jobname,"_models_bootstrap.rds")))
  write.csv(do.call(rbind,performance_all),file.path(out,"model_performance.csv"),row.names=FALSE)
  if(length(delta_all))write.csv(do.call(rbind,delta_all),file.path(out,"paired_performance_changes.csv"),row.names=FALSE)
  write.csv(do.call(rbind,diagnostics_all),file.path(out,"bootstrap_diagnostics.csv"),row.names=FALSE)
  write.csv(do.call(rbind,bootstrap_stability_all),file.path(out,"bootstrap_stability.csv"),row.names=FALSE)
}

# Figures are produced in R and show observed/development data explicitly.
roc_points <- function(y,p) {
  p <- round(p,12)
  th <- c(Inf,sort(unique(p),decreasing=TRUE),-Inf)
  data.frame(fpr=vapply(th,function(t)mean(p[y==0]>=t),numeric(1)),
             tpr=vapply(th,function(t)mean(p[y==1]>=t),numeric(1)))
}
make_roc <- function(job, clinical_label, key_secondary=FALSE) {
  o <- objects[[job]]; d <- o$data
  par(mar=c(4.5,4.5,3.5,1)); plot(0:1,0:1,type="n",xlab="False positive rate",
    ylab="True positive rate",main=paste(if(key_secondary) "Key secondary" else "Secondary", "comparison: apparent ROC"),xaxs="i",yaxs="i")
  abline(0,1,col="grey75",lty=2)
  colors <- c("#667085","#176B87")
  for(i in seq_along(o$original)) {
    r <- roc_points(d$poor6m,predict_fit(o$original[[i]],d));lines(r$fpr,r$tpr,col=colors[i],lwd=2,type="l")
  }
  legend("bottomright",c(sprintf("%s (AUC %.3f)",clinical_label,o$apparent[1,"auc"]),
      sprintf("%s + CT6 (AUC %.3f)",clinical_label,o$apparent[2,"auc"])),col=colors,lwd=2,bty="n",cex=.85)
  mtext(sprintf("Same %d eyes; %d events. Development curves, not external validation.",nrow(d),sum(d$poor6m)),side=3,line=.3,cex=.75)
}
save_figure <- function(name,fun,width=8,height=6) {
  png_pending <- file.path(fig,paste0(name,".pending.png"))
  pdf_pending <- file.path(fig,paste0(name,".pending.pdf"))
  png(png_pending,width=width,height=height,units="in",res=180)
  fun();dev.off()
  pdf(pdf_pending,width=width,height=height,useDingbats=FALSE)
  fun();dev.off()
  stopifnot(file.rename(png_pending,file.path(fig,paste0(name,".png"))),
            file.rename(pdf_pending,file.path(fig,paste0(name,".pdf"))))
}
save_figure("secondary_ots_apparent_roc",function() make_roc("ots_ct6","OTS",key_secondary=TRUE))
save_figure("secondary_initialVA_apparent_roc",function() make_roc("initial_ct6","Initial logMAR"))
eff <- do.call(rbind,effects_all)
forest <- eff[eff$job %in% c("ct6_unadjusted","initial_ct6","ots_ct6","pots_ct6") & eff$term=="ct6",]
forest <- forest[match(c("ots_ct6","ct6_unadjusted","initial_ct6","pots_ct6"),forest$job),]
make_forest <- function() {
  lab <- c("OTS adjusted (key secondary)","CT6 alone","Initial logMAR adjusted","POTS adjusted")
  yy <- rev(seq_len(nrow(forest))); bounds <- range(c(forest$ci_lower,forest$ci_upper,1),finite=TRUE)
  par(mar=c(4.5,11,3.5,2));plot(forest$or,yy,log="x",xlim=bounds*c(.8,1.2),ylim=c(.5,4.5),
    yaxt="n",pch=19,col="#176B87",xlab="Odds ratio per one-point CT6 increase (95% profile CI)",ylab="",
    main="CT6 association with six-month poor outcome")
  axis(2,at=yy,labels=paste0(lab,"\nn=",forest$n,", events=",forest$events),las=1,cex.axis=.78)
  segments(forest$ci_lower,yy,forest$ci_upper,yy,col="#176B87",lwd=2);abline(v=1,col="grey50",lty=2)
  mtext("Firth models; different available-case cohorts. Estimates are exploratory.",side=3,line=.3,cex=.73)
}
save_figure("ct6_effect_forest",make_forest,width=9,height=5.5)
cttab <- do.call(rbind,lapply(sort(unique(na.omit(dat$ct6))),function(v) {
  z <- dat$poor6m[!is.na(dat$ct6)&dat$ct6==v];data.frame(ct6=v,n=length(z),poor=sum(z),nonpoor=sum(z==0))
}))
write.csv(cttab,file.path(out,"ct6_outcome_counts.csv"),row.names=FALSE)
make_ct_plot <- function() {
  m <- rbind(cttab$nonpoor,cttab$poor); colnames(m) <- cttab$ct6
  par(mar=c(4.5,4.5,3.5,1));bp<-barplot(m,beside=FALSE,col=c("#A9BCC5","#B84949"),
    xlab="Observed exact CT6 score",ylab="Number of eyes",main="Observed outcomes by CT6 score",ylim=c(0,max(cttab$n)*1.15))
  text(bp,cttab$n+.6,labels=paste0(cttab$poor,"/",cttab$n," poor"),cex=.85)
  legend("topright",c("No poor outcome","Poor outcome"),fill=c("#A9BCC5","#B84949"),bty="n",cex=.8)
  mtext(sprintf("%d eyes with exact CT6; %d unresolved scores, including %d poor outcomes.",
    sum(!is.na(dat$ct6)),sum(is.na(dat$ct6)),sum(is.na(dat$ct6)&dat$poor6m==1)),side=3,line=.3,cex=.72)
}
save_figure("ct6_outcome_counts",make_ct_plot)
writeLines(c("Key secondary comparison: OTS versus OTS + ct6 (OTS coded per 10-point decrease); same complete-case eyes.",
 "The outcome for these models is poor six-month vision or eye removal.",
 "Initial-VA/POTS models, unadjusted CT6 and CT8/common-cohort comparisons are secondary/exploratory.",
 "OTS/POTS effects are per 10-point decrease; CT effects per one-point increase.",
 "Profile penalized-likelihood intervals are not exact intervals; Firth is not a cure for sparse information.",
 "CT-coefficient PLR tests constrain the coefficient within the full model, preserving its Jeffreys penalty.",
 "FLIC mean predictions equal the observed training proportion by construction, not proof of calibration.",
 "Bootstrap patients within each analysis cohort; all eligible eyes of a selected patient are sampled together.",
 "All paired model comparisons share bootstrap draws and valid-fit subsets.",
 "AUC/ROC predictions are rounded to 12 decimal places to preserve exact score ties against floating-point roundoff.",
 "Correct AUC by subtracting mean(training-test); correct Brier by adding mean(test-training).",
 "Corrected performance estimates are exploratory; no confidence intervals derived from optimism percentiles.",
 "Corrected metrics are not truncated to admissible ranges; out-of-range estimates signal instability.",
 "Stability quantiles summarize refit variation, not a confidence interval for corrected performance.",
 "Calibration estimates can be unstable/undefined in sparse/separated bootstrap samples; valid counts are reported.",
 "No imputation, cutpoint optimization, variable selection or train/test split in this script.",
 paste("Attempted bootstrap replicates per cohort:",B),paste("Base RNG seed:",seed)),file.path(out,"model_method_notes.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
cat("\nCOMPLETED",format(Sys.time()),"\n")
sink()
stopifnot(file.rename(log_pending,log_path))
