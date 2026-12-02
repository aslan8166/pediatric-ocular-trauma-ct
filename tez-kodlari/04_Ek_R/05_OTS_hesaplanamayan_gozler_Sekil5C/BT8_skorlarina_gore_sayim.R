# Tezdeki Şekil 5C. Girdi: ana analiz CSV; ikinci argüman: çıktı klasörü.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L)
d <- read.csv(args[1], na.strings = c("", "NA"))
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unavailable <- d[is.na(d$ots_raw),c('eye_id','patient_id','ots_raw','ct6','ct8','va6_logmar','va6_type','poor6m','removed')]
a <- unavailable[is.finite(unavailable$ct8),]
stopifnot(nrow(unavailable)==15L,nrow(a)==13L,all(is.finite(a$va6_logmar)),all(a$removed==0),sum(a$poor6m)==3L)
summary <- do.call(rbind,lapply(sort(unique(a$ct8)),function(score){
 z <- a[a$ct8==score,]
 data.frame(BT8=score,n=nrow(z),key_secondary=sum(z$poor6m),fraction=paste0(sum(z$poor6m),'/',nrow(z)),Goz_ID=paste(z$eye_id,collapse=', '))
}))
stopifnot(identical(summary$fraction,c('0/3','0/6','2/2','1/2')))
write.csv(a,file.path(out,'Sekil_05C_BT8_gozler.csv'),row.names=FALSE,na='')
write.csv(summary,file.path(out,'Sekil_05C_BT8_kesirler.csv'),row.names=FALSE,na='')
write.csv(unavailable,file.path(out,'Sekil_05C_OTS_hesaplanamayan_tum_gozler.csv'),row.names=FALSE,na='')
writeLines(capture.output(sessionInfo()),file.path(out,'Sekil_05C_R_oturumu.txt'))
print(summary)
