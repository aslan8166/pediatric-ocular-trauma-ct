#!/usr/bin/env Rscript
# Targeted late assessment reanalysis; original workbooks remain unmodified.
# Raw investigator yes/no values are used without deriving them from BCVA.
options(stringsAsFactors=FALSE, digits=15)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3) stop('Supply latest extracted CSV, previous analysis.csv, output directory')
d <- read.csv(args[1], na.strings=c('', 'NA'), fileEncoding='UTF-8',check.names=FALSE)
old <- read.csv(args[2], na.strings=c('', 'NA'), fileEncoding='UTF-8',check.names=FALSE)
out <- args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
savecsv <- function(x,n) write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE,na='',fileEncoding='UTF-8')
ids <- function(x) paste(sort(x),collapse='; ')
bin <- function(x){a<-tolower(trimws(x));z<-rep(NA_integer_,length(a));z[a%in%c('evet','var')]<-1L;z[a%in%c('hayır','hayir','yok')]<-0L;z}
stopifnot(nrow(d)==59,!anyDuplicated(d$eye_id),all(d$eye_id%in%old$eye_id))
d$low <- bin(d$az_gorme_raw)
stopifnot(identical(d$low,as.integer(d$az_gorme)))
d$lens <- bin(d$lens_raw);d$cornea<-bin(d$cornea_raw);d$retina<-bin(d$retina_raw)
d$any_structure <- ifelse(d$lens==1|d$cornea==1|d$retina==1,1L,ifelse(d$lens==0&d$cornea==0&d$retina==0,0L,NA_integer_))
d$group <- ifelse(d$ogi==1,'Açık glob','Kapalı glob')
d$age_band <- ifelse(d$age<=6,'≤6 yaş',ifelse(d$age<=10,'7–10 yaş','11–15 yaş'))
d$va_band <- ifelse(!is.finite(d$va12_logmar),NA,ifelse(d$va12_logmar>=1,'≤0,1',ifelse(d$va12_logmar<=.30,'≥0,5','>0,1–<0,5')))
# Dataset stores rounded logMAR. Validate category against source decimal when available.
valid_decimal <- is.finite(d$va12_decimal)&is.finite(d$va12_logmar)
decimal_band<-ifelse(d$va12_decimal<=.1,'≤0,1',ifelse(d$va12_decimal>=.5,'≥0,5','>0,1–<0,5'))
stopifnot(all(d$va_band[valid_decimal]==decimal_band[valid_decimal]))
a <- d[is.finite(d$va12_logmar),]
stopifnot(all(a$removed==0),all(a$followup_months>=10),!anyNA(a$low))
wilson<-function(n,N){if(N==0)return(c(NA_real_,NA_real_));z<-qnorm(.975);p<-n/N;c((p+z*z/(2*N)-z*sqrt(p*(1-p)/N+z*z/(4*N*N)))/(1+z*z/N),(p+z*z/(2*N)+z*sqrt(p*(1-p)/N+z*z/(4*N*N)))/(1+z*z/N))*100}
cells<-list();k<-0
cell<-function(section,group,x,field='low',levels=c(1,0)) {
 known<-!is.na(x[[field]]);N<-sum(known)
 for(val in levels){s<-known & x[[field]]==val;s[is.na(s)]<-FALSE;n<-sum(s);ci<-wilson(n,N);k<<-k+1
 cells[[k]]<<-data.frame(section=section,group=group,response=if(val==1)'Evet' else 'Hayır',n=n,N=N,percent=if(N)100*n/N else NA_real_,ci_low=ci[1],ci_high=ci[2],eye_ids=ids(x$eye_id[s]),denominator_ids=ids(x$eye_id[known]),unknown_ids=ids(x$eye_id[!known]))}
}
raw_counts<-do.call(rbind,lapply(list('Tüm kaynak'=d,'Geç dönem analiz kümesi'=a),function(x) data.frame(category=c('Evet','Hayır','Boş'),n=c(sum(x$low==1,na.rm=TRUE),sum(x$low==0,na.rm=TRUE),sum(is.na(x$low))),N=nrow(x),eye_ids=c(ids(x$eye_id[which(x$low==1)]),ids(x$eye_id[which(x$low==0)]),ids(x$eye_id[is.na(x$low)])))))
raw_counts$population<-rep(c('Tüm kaynak','Geç dönem analiz kümesi'),each=3);savecsv(raw_counts,'01_raw_counts')
for(g in c('Tüm gözler','Açık glob','Kapalı glob')) cell('1 Genel dağılım',g,if(g=='Tüm gözler')a else a[a$group==g,])
for(g in c('≤6 yaş','7–10 yaş','11–15 yaş')) cell('2 Yaşa göre dağılım',g,a[a$age_band==g,])
pos<-a[a$low==1,]
for(f in c('lens','cornea','retina','any_structure')) cell('3 Az görme olanlarda yapısal bulgular',c(lens='Afaki veya psödofaki',cornea='Kornea skarı veya lökom',retina='Retinada atrofi veya skar',any_structure='Üç bulgudan en az biri')[f],pos,f)
young<-a[a$age<=6,]
for(v in 1:0) cell('4 Altı yaş ve altında lens durumu',if(v==1)'Afaki veya psödofaki evet' else 'Afaki veya psödofaki hayır',young[which(young$lens==v),])
for(g in c('Açık glob','Kapalı glob')) for(b in c('≤0,1','>0,1–<0,5','≥0,5')) cell('5 Görme grubu ile az görme',paste(g,b,sep=' | '),a[a$group==g & a$va_band==b,])
tab<-do.call(rbind,cells);savecsv(tab,'02_all_cells_with_ids');savecsv(a,'03_eligible_eyes');savecsv(d,'04_all_source_eyes')
# Independent binomial Wilson implementation check against R stats.
for(i in which(tab$N>0)) stopifnot(max(abs(wilson(tab$n[i],tab$N[i])-100*suppressWarnings(prop.test(tab$n[i],tab$N[i],correct=FALSE)$conf.int)))<1e-8)
oi<-match(a$eye_id,old$eye_id);a$old_low<-old$interocular_va_difference_recorded[oi]
changed<-a[a$old_low!=a$low,c('eye_id','age','group','va12_logmar','va_band','old_low','low')];savecsv(changed,'05_changed_responses')
stopifnot(all(a$va12_logmar==old$va12_logmar[oi]))
comparison<-do.call(rbind,lapply(c('Tüm gözler','Açık glob','Kapalı glob'),function(g){x<-if(g=='Tüm gözler')a else a[a$group==g,];data.frame(group=g,N=nrow(x),old_n=sum(x$old_low),new_n=sum(x$low),old_percent=mean(x$old_low)*100,new_percent=mean(x$low)*100,changed_ids=ids(x$eye_id[x$old_low!=x$low]))}));savecsv(comparison,'06_change_summary')
writeLines(c('Kaynak: Selin_Clinical_CT_Merged_2026-11-04(20261112-164738).xlsx','Kaynak sütun: 03_Skor_Sonuc!AP AMBLİYOPİ','Rapor etiketi: Karşı göze göre az görme (≥2 sıra)','Analiz kümesi: geç dönem 10–14 ay logMAR sütunu dolu gözler.','Kodlanmış evet/hayır aynen kullanıldı. Görme farkı yeniden hesaplanmadı.','Geç dönem muayenesinde yaralı gözün EİDGK\'si tıbbi kayıtlardaki karşı göz görmesine göre en az iki sıra düşükse karşı göze göre az görme kaydedildi.','Kapama tedavisi ve tedaviye uyum kayıtlardan belirlenemediğinden ambliyopinin görme kaybına katkısı ayrıca değerlendirilemedi.','Hücre yüzdeleri satırda durumu bilinen gözler üzerinden hesaplandı. Sıfır paydada yüzde ve GA verilmedi.','Herhangi bir yapısal bulgu: en az bir evet varsa evet; üçü de hayırsa hayır; aksi halde bilinmiyor.','Bu modül model veya çıkarımsal grup karşılaştırması çalıştırmaz.'),file.path(out,'methods.txt'),useBytes=TRUE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(tab[tab$response=='Evet',c('section','group','n','N','percent','ci_low','ci_high')],row.names=FALSE)
