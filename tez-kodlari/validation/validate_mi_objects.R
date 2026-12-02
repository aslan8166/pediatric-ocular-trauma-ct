# Audit all saved MI completed datasets without rerunning imputation or fitting.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[1] else getwd())
out <- file.path(root,"results","validation")
dat <- read.csv(file.path(root,"data","analysis.csv"),na.strings=c("","NA"))
dat$ots_worse10 <- (100-dat$ots_raw)/10
specs <- list(outcome_age_ogi=list(data=dat,pred=c("poor6m","age","ogi")),
  outcome_ogi=list(data=dat,pred=c("poor6m","ogi")),
  outcome_initialVA_ogi=list(data=dat[!is.na(dat$initial_logmar),],pred=c("poor6m","initial_logmar","ogi")),
  outcome_OTS_ogi=list(data=dat[!is.na(dat$ots_worse10),],pred=c("poor6m","ots_worse10","ogi")))
checks <- list()
add <- function(spec,quantity,value,expected,tol=1e-10) {
  checks[[length(checks)+1L]] <<- data.frame(specification=spec,quantity=quantity,
    computed=value,expected=expected,absolute_difference=abs(value-expected),
    tolerance=tol,passed=is.finite(value)&&abs(value-expected)<=tol)
}
domains <- paste0("d",1:6)
pooled <- read.csv(file.path(root,"results","mi_exploratory_pooled_effects.csv"))
for(spec in names(specs)) {
  x <- readRDS(file.path(root,"results",paste0("mi_diagnostic_",spec,".rds")))
  d <- specs[[spec]]$data; rownames(d)<-NULL
  pred <- specs[[spec]]$pred
  add(spec,"imputations",x$m,50,0)
  add(spec,"iterations",x$iteration,30,0)
  add(spec,"cohort_size",nrow(x$data),nrow(d),0)
  add(spec,"observed_predictor_values_preserved",as.numeric(isTRUE(all.equal(
    as.matrix(x$data[,pred,drop=FALSE]),as.matrix(d[,pred,drop=FALSE]),check.attributes=FALSE))),1,0)
  add(spec,"clinical_predictors_not_imputed",sum(x$method[pred]!=""),0,0)
  unresolved <- domains[vapply(d[,domains,drop=FALSE],anyNA,logical(1))]
  expected_predictor_matrix <- matrix(0,nrow=ncol(x$data),ncol=ncol(x$data),dimnames=list(names(x$data),names(x$data)))
  expected_predictor_matrix[unresolved,pred]<-1
  add(spec,"imputation_predictor_matrix_matches_plan",as.numeric(all(x$predictorMatrix==expected_predictor_matrix)),1,0)
  violations <- 0L
  for(k in seq_len(x$m)) {
    c <- mice::complete(x,k)
    for(v in domains) {
      c[[v]] <- as.integer(as.character(c[[v]]))
      known <- !is.na(d[[v]])
      violations <- violations+sum(c[[v]][known]!=d[[v]][known])+sum(!c[[v]] %in% 0:1)
    }
    ct <- rowSums(c[,domains])
    violations <- violations+sum(ct<d$ct6_lower | ct>d$ct6_upper)
    violations <- violations+sum(as.matrix(c[,pred,drop=FALSE])!=as.matrix(d[,pred,drop=FALSE]))
  }
  add(spec,"completed_dataset_constraint_violations",violations,0,0)
  r <- pooled[pooled$specification==spec,,drop=FALSE]
  for(i in seq_len(nrow(r))) {
    z<-r[i,]; label<-paste0(z$term,"_")
    add(spec,paste0(label,"pooled_n"),z$n,nrow(d),0)
    add(spec,paste0(label,"pooled_events"),z$events,sum(d$poor6m),0)
    add(spec,paste0(label,"Rubin_total_variance"),z$se^2,z$within_variance+(1+1/z$imputations)*z$between_variance)
    add(spec,paste0(label,"pooled_OR"),exp(z$beta),z$or)
    add(spec,paste0(label,"pooled_CI_lower"),exp(z$beta-qt(.975,z$df)*z$se),z$ci_lower)
    add(spec,paste0(label,"pooled_CI_upper"),exp(z$beta+qt(.975,z$df)*z$se),z$ci_upper)
    add(spec,paste0(label,"pooled_p"),2*pt(-abs(z$beta/z$se),z$df),z$p_wald)
  }
}
checks<-do.call(rbind,checks)
write.csv(checks,file.path(out,"mi_object_validation_checks.csv"),row.names=FALSE)
cat("MI saved-object checks:",nrow(checks),"; failures:",sum(!checks$passed),"\n")
if(any(!checks$passed)) print(checks[!checks$passed,])
stopifnot(all(checks$passed))
