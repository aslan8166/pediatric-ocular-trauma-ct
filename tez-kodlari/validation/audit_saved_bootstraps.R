# Independent audit of saved model objects; does not rerun the bootstrap.
# Reconstructs patient-cluster draws for selected independent Python refits.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[1] else getwd())
out <- file.path(root,"results","validation")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
modeldir <- file.path(root,"results","models")
dat <- read.csv(file.path(root,"data","analysis.csv"), na.strings=c("","NA"))
dat$ots_worse10 <- (100-dat$ots_raw)/10
dat$pots_worse10 <- (100-dat$pots_raw)/10
performance <- read.csv(file.path(modeldir,"model_performance.csv"))
paired_file <- file.path(modeldir,"paired_performance_changes.csv")
paired <- if(file.exists(paired_file)) read.csv(paired_file) else NULL
required <- list(ct6_unadjusted="ct6", initial_ct6=c("initial_logmar","ct6"),
  ots_ct6=c("ots_worse10","ct6"), pots_ct6=c("pots_worse10","ct6"),
  ct8_common_unadjusted=c("ct6","ct8"), initial_ct8_common=c("initial_logmar","ct6","ct8"),
  ots_ct8_common=c("ots_worse10","ct6","ct8"), pots_ct8_common=c("pots_worse10","ct6","ct8"))
checks <- list(); selected_samples <- list(); summary <- list(); metric_inputs <- list()
add <- function(job,model,quantity,computed,reported,tolerance=1e-9) {
  ok <- (is.na(computed)&&is.na(reported)) ||
    (is.finite(computed)&&is.finite(reported)&&abs(computed-reported)<=tolerance)
  checks[[length(checks)+1L]] <<- data.frame(job=job,model=model,quantity=quantity,
    computed=computed,reported=reported,absolute_difference=abs(computed-reported),
    tolerance=tolerance,passed=ok)
}
finite_mean <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
files <- list.files(modeldir, pattern="_models_bootstrap[.]rds$", full.names=TRUE)
for (file in files) {
  job <- sub("_models_bootstrap[.]rds$","",basename(file))
  obj <- readRDS(file); d <- obj$data; n <- nrow(d); y <- d$poor6m
  expected <- dat[complete.cases(dat[,c("poor6m",required[[job]]),drop=FALSE]),,drop=FALSE]
  add(job,"all","same_complete_case_cohort",as.numeric(identical(as.character(d$eye_id),as.character(expected$eye_id))),1,0)
  add(job,"all","eye_outcome_matches_source",as.numeric(identical(y,expected$poor6m)),1,0)
  valid <- obj$status$status=="valid_paired_models"
  B <- nrow(obj$status)
  model_names <- names(obj$original)
  for (m in model_names) {
    fit <- obj$original[[m]]
    X <- model.matrix(fit$formula,d)
    p <- plogis(drop(X %*% fit$beta_flic))
    ra <- as.numeric(pROC::auc(pROC::roc(y,round(p,12),levels=c(0,1),direction="<",quiet=TRUE)))
    rb <- mean((y-p)^2)
    add(job,m,"stored_apparent_auc_vs_pROC",ra,obj$apparent[m,"auc"])
    add(job,m,"stored_apparent_brier",rb,obj$apparent[m,"brier"])
    add(job,m,"FLIC_mean_risk_equals_event_fraction",mean(p),mean(y),1e-8)
    r <- performance[performance$job==job & performance$model==m,,drop=FALSE]
    stopifnot(nrow(r)==1)
    add(job,m,"reported_apparent_auc_vs_pROC",ra,r$auc_apparent)
    add(job,m,"reported_apparent_brier",rb,r$brier_apparent)
    add(job,m,"reported_eyes",n,r$eyes,0)
    add(job,m,"reported_patients",length(unique(d$patient_id)),r$patients,0)
    add(job,m,"reported_events",sum(y),r$events,0)
    add(job,m,"reported_attempted_bootstraps",B,r$attempted,0)
    add(job,m,"reported_valid_paired",sum(valid),r$valid_paired,0)
    finite_rows <- is.finite(obj$train[,m,"auc"]) & is.finite(obj$test[,m,"auc"]) &
      is.finite(obj$train[,m,"brier"]) & is.finite(obj$test[,m,"brier"]) &
      apply(obj$coefficients[[m]],1,function(x)all(is.finite(x)))
    add(job,m,"valid_status_equals_all_finite_fit_arrays",as.numeric(identical(valid,finite_rows)),1,0)
    optimism <- list(auc=obj$train[,m,"auc"]-obj$test[,m,"auc"],
      brier=obj$test[,m,"brier"]-obj$train[,m,"brier"],
      citl=obj$train[,m,"citl"]-obj$test[,m,"citl"],
      slope=obj$train[,m,"slope"]-obj$test[,m,"slope"])
    for (metric in names(optimism)) {
      op <- optimism[[metric]]
      corrected <- obj$apparent[m,metric] + (if(metric=="brier") 1 else -1)*finite_mean(op)
      add(job,m,paste0(metric,"_optimism_correction"),corrected,r[[paste0(metric,"_corrected")]])
      if(metric %in% c("auc","brier")) {
        add(job,m,paste0(metric,"_mean_optimism"),finite_mean(op),r[[paste0(metric,"_mean_optimism")]])
        add(job,m,paste0(metric,"_optimism_MCSE"),sd(op,na.rm=TRUE)/sqrt(sum(is.finite(op))),r[[paste0("optimism_mcse_",metric)]])
      }
    }
    add(job,m,"valid_calibration_intercepts",sum(is.finite(optimism$citl)),r$valid_calibration_intercepts,0)
    add(job,m,"valid_calibration_slopes",sum(is.finite(optimism$slope)),r$valid_calibration_slopes,0)
  }
  if(!is.null(paired)) {
    rr <- paired[paired$job==job,,drop=FALSE]
    if(nrow(rr)) for(i in seq_len(nrow(rr))) {
      a<-rr$model_a[i]; z<-rr$model_b[i]
      da_op <- (obj$train[,z,"auc"]-obj$train[,a,"auc"])-(obj$test[,z,"auc"]-obj$test[,a,"auc"])
      db_op <- (obj$test[,z,"brier"]-obj$test[,a,"brier"])-(obj$train[,z,"brier"]-obj$train[,a,"brier"])
      da <- obj$apparent[z,"auc"]-obj$apparent[a,"auc"]
      db <- obj$apparent[z,"brier"]-obj$apparent[a,"brier"]
      label<-paste(z,"minus",a)
      add(job,label,"paired_valid_count",sum(is.finite(da_op)),rr$valid[i],0)
      add(job,label,"paired_auc_apparent",da,rr$delta_auc_apparent[i])
      add(job,label,"paired_auc_corrected",da-finite_mean(da_op),rr$delta_auc_corrected[i])
      add(job,label,"paired_brier_apparent",db,rr$delta_brier_apparent[i])
      add(job,label,"paired_brier_corrected",db+finite_mean(db_op),rr$delta_brier_corrected[i])
    }
  }
  # Reconstruct random draws using the saved seed and the published algorithm.
  # All rows of each sampled patient must receive the same multiplicity.
  set.seed(obj$seed)
  ids <- unique(d$patient_id)
  byid <- split(seq_len(n),factor(d$patient_id,levels=ids))
  chosen <- unique(c(which(valid)[1],tail(which(valid),1)))
  cluster_violations <- 0L
  draw_weights <- matrix(0L,nrow=B,ncol=n)
  for (b in seq_len(B)) {
    selected <- sample(seq_along(ids),length(ids),replace=TRUE)
    ix <- unlist(byid[selected],use.names=FALSE)
    row_count <- tabulate(ix,nbins=n)
    draw_weights[b,] <- row_count
    if(any(vapply(byid,function(z)length(unique(row_count[z]))>1,logical(1)))) cluster_violations<-cluster_violations+1L
    if(job %in% names(required)[1:4] && b %in% chosen) {
      db <- d[ix,,drop=FALSE]
      for (m in model_names) selected_samples[[length(selected_samples)+1L]] <- list(
        job=job, model=m, replicate=b, X=unname(model.matrix(obj$original[[m]]$formula,db)),
        y=unname(db$poor6m), stored_beta_flic=unname(obj$coefficients[[m]][b,]))
    }
  }
  if(job %in% names(required)[1:4]) {
    mm <- lapply(model_names,function(m) list(model=m,
      X=unname(model.matrix(obj$original[[m]]$formula,d)),
      beta_flic=unname(obj$coefficients[[m]]),
      train_auc=unname(obj$train[,m,"auc"]),test_auc=unname(obj$test[,m,"auc"]),
      train_brier=unname(obj$train[,m,"brier"]),test_brier=unname(obj$test[,m,"brier"])))
    metric_inputs[[length(metric_inputs)+1L]] <- list(job=job,y=unname(y),
      weights=unname(draw_weights),valid=unname(valid),models=mm)
  }
  add(job,"all","replayed_patient_cluster_violations",cluster_violations,0,0)
  summary[[length(summary)+1L]] <- data.frame(job=job,eyes=n,patients=length(ids),
    bilateral_patients=sum(lengths(byid)>1),events=sum(y),attempted=B,valid_paired=sum(valid),
    selected_replicates=paste(chosen,collapse=","),cluster_violations=cluster_violations)
}
checks <- do.call(rbind,checks)
write.csv(checks,file.path(out,"saved_bootstrap_checks.csv"),row.names=FALSE)
write.csv(do.call(rbind,summary),file.path(out,"saved_bootstrap_audit_summary.csv"),row.names=FALSE)
jsonlite::write_json(selected_samples,file.path(out,"selected_bootstrap_samples.json"),
  digits=NA,auto_unbox=TRUE,matrix="rowmajor",pretty=FALSE)
jsonlite::write_json(metric_inputs,file.path(out,"bootstrap_metric_inputs.json"),
  digits=NA,auto_unbox=TRUE,matrix="rowmajor",pretty=FALSE,na="null")
cat("Audited",length(files),"completed model jobs;",nrow(checks),"checks; failures:",sum(!checks$passed),"\n")
if(any(!checks$passed)) print(checks[!checks$passed,])
stopifnot(all(checks$passed))
