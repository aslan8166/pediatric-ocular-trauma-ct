#!/usr/bin/env Rscript
# Recalculate only the four late functional/anatomical aggregate tables.
options(stringsAsFactors=FALSE,digits=15)
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[1]else'.')
d<-read.csv(file.path(root,'data','analysis.csv'),na.strings=c('','NA'),fileEncoding='UTF-8')
source(file.path(root,'R','annual_outcome_labels.R'),local=TRUE)
a<-d[is.finite(d$va12_logmar),]
stopifnot(all(a$removed==0),all(a$followup_months>=10),!anyDuplicated(a$patient_id),all(is.finite(d$va12_logmar)==(d$annual_retained_eye_eligible==1)))
save<-function(x,n)write.csv(x,file.path(root,n),row.names=FALSE,na='',fileEncoding='UTF-8')
wilson<-function(n,N){if(N==0)return(c(NA_real_,NA_real_));z<-qnorm(.975);p<-n/N;c((p+z*z/(2*N)-z*sqrt(p*(1-p)/N+z*z/(4*N*N)))/(1+z*z/N),(p+z*z/(2*N)+z*sqrt(p*(1-p)/N+z*z/(4*N*N)))/(1+z*z/N))*100}
annual<-do.call(rbind,lapply(annual_outcome_dictionary$outcome,function(v){desc<-annual_outcome_dictionary[annual_outcome_dictionary$outcome==v,,drop=FALSE];x<-a[[paste0(v,'_year1_eligible_status')]];data.frame(desc,eligible_retained_eyes=nrow(a),present=sum(x==1,na.rm=TRUE),absent=sum(x==0,na.rm=TRUE),unknown=sum(is.na(x)),evaluable=sum(!is.na(x)),percent_present=100*mean(x,na.rm=TRUE),excluded_FU_under_10=sum(d$followup_months<10,na.rm=TRUE),excluded_eye_removal=sum(d$removed==1,na.rm=TRUE))}))
save(annual,'results/secondary/annual_complications.csv')
lev<-do.call(rbind,lapply(annual_outcome_dictionary$outcome,function(v){x<-a[[paste0(v,'_recorded')]];tt<-table(ifelse(is.na(x),'Missing',as.character(x)));desc<-annual_outcome_dictionary[annual_outcome_dictionary$outcome==v,,drop=FALSE];data.frame(variable=v,level=names(tt),n=as.integer(tt),denominator=nrow(a),percent=100*as.integer(tt)/nrow(a),outcome_label=desc$outcome_label,outcome_type=desc$outcome_type)}))
save(lev,'results/secondary/annual_complication_recorded_levels.csv')
og<-a[a$ogi==1,]
ogt<-do.call(rbind,lapply(annual_outcome_dictionary$outcome,function(v){desc<-annual_outcome_dictionary[annual_outcome_dictionary$outcome==v,,drop=FALSE];x<-og[[paste0(v,'_year1_eligible_status')]];p<-sum(x==1,na.rm=TRUE);n<-sum(!is.na(x));ci<-wilson(p,n);data.frame(desc,eligible_retained_eyes=nrow(og),present=p,absent=n-p,unknown=nrow(og)-n,evaluable=n,percent=100*p/n,ci95_low_percent=ci[1],ci95_high_percent=ci[2])}))
save(ogt,'results/open_globe_annual/annual_anatomical_status.csv')
gt<-do.call(rbind,lapply(c(1,0),function(g){aa<-a[a$ogi==g,];x<-do.call(rbind,lapply(annual_outcome_dictionary$outcome,function(v){desc<-annual_outcome_dictionary[annual_outcome_dictionary$outcome==v,,drop=FALSE];z<-aa[[paste0(v,'_year1_eligible_status')]];p<-sum(z==1,na.rm=TRUE);n<-sum(!is.na(z));data.frame(group=if(g==1)'OGI'else'CGI',variable=v,finding=desc$outcome_label,outcome_type=desc$outcome_type,total_injury_group=sum(d$ogi==g),annual_eligible=nrow(aa),present=p,absent=n-p,unknown=nrow(aa)-n,assessable=n,percent_among_assessable=100*p/n)}));x$rank_across_listed_outcomes<-rank(-x$percent_among_assessable,ties.method='min');x[order(x$rank_across_listed_outcomes,x$finding),]}))
save(gt,'results/globe_findings/annual_anatomical_findings.csv')
capture.output(sessionInfo(),file=file.path(root,'supplementary/late_interocular_va/results/current_tables_sessionInfo.txt'))
cat('Updated four late-assessment tables; unrelated results were not recomputed.\n')
