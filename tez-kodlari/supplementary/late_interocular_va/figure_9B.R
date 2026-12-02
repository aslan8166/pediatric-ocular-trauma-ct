#!/usr/bin/env Rscript
# Independent R rendering of all eight rows and Wilson 95% intervals.
# Authoritative supplied-layout Figure 9/9B: revise_actual_figure9.py.
# _R outputs never overwrite the supplied-layout vector panels.
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=3)stop('Supply annual findings CSV, late cells CSV, figure directory')
d<-read.csv(args[1],stringsAsFactors=FALSE,fileEncoding='UTF-8')
late<-read.csv(args[2],stringsAsFactors=FALSE,fileEncoding='UTF-8')
out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
wilson<-function(n,N){z<-qnorm(.975);p<-n/N;c((p+z*z/(2*N)-z*sqrt(p*(1-p)/N+z*z/(4*N*N)))/(1+z*z/N),(p+z*z/(2*N)+z*sqrt(p*(1-p)/N+z*z/(4*N*N)))/(1+z*z/N))*100}
vars<-c('corneal_scar','interocular_va_difference','iris_defect_synechiae','aphakia_pseudophakia','late_decimal_le_0_1','retinal_scar','erm','phthisis')
labs<-c('Korneal skar veya lökom','Karşı göze göre az görme (≥2 sıra)','İris defekti veya sineşi','Afaki veya psödofaki','Ondalık görme 0,1 veya altı','Retinal skar veya atrofi','Epiretinal membran','Fitizis bulbi')
dat<-do.call(rbind,lapply(seq_along(vars),function(i){do.call(rbind,lapply(c('OGI','CGI'),function(g){
 tr<-if(g=='OGI')'Açık glob'else'Kapalı glob'
 general<-late[late$section=='1 Genel dağılım'&late$group==tr&late$response=='Evet',]
 stopifnot(nrow(general)==1)
 if(vars[i]=='late_decimal_le_0_1'){
  x<-late[late$section=='5 Görme grubu ile az görme'&late$group==paste(tr,'≤0,1',sep=' | ')&late$response=='Evet',]
  stopifnot(nrow(x)==1);n<-x$N;N<-general$N
 }else if(vars[i]=='interocular_va_difference'){n<-general$n;N<-general$N
 }else{x<-d[d$group==g&d$variable==vars[i],];stopifnot(nrow(x)==1);n<-x$present;N<-x$assessable}
 ci<-wilson(n,N)
 data.frame(group=g,variable=vars[i],finding_TR=labs[i],present=n,assessable=N,percent_among_assessable=100*n/N,ci95_low_percent=ci[1],ci95_high_percent=ci[2])
}))}))
stopifnot(nrow(dat)==16)
cols<-c(OGI='#7A5195',CGI='#4B9A90')
draw<-function(){
 par(family='DejaVu Sans',mar=c(4.3,16.5,4.6,8.6),xpd=NA,fg='#1F2328',col.axis='#1F2328',col.lab='#1F2328',mgp=c(2.2,.6,0))
 plot(0,0,type='n',xlim=c(0,100),ylim=c(.45,8.55),xaxs='i',yaxs='i',axes=FALSE,xlab='',ylab='')
 for(x in seq(0,100,25))segments(x,.65,x,8.35,col='#E6E9ED')
 axis(1,at=seq(0,100,25),labels=paste0('%',seq(0,100,25)),tck=-.015)
 mtext('Durumu bilinen gözler içinde yüzde',1,line=2.2,cex=.85)
 for(i in seq_along(vars)){
  y<-9-i;text(-4,y,labs[i],adj=1,cex=.80,font=if(i==2)2 else 1)
  for(g in names(cols)){
   z<-dat[dat$group==g&dat$variable==vars[i],];yy<-y+if(g=='OGI').13 else -.13
   segments(z$ci95_low_percent,yy,z$ci95_high_percent,yy,lwd=1.8,col=cols[g])
   points(z$percent_among_assessable,yy,pch=16,cex=1,col=cols[g])
   text(if(g=='OGI')107 else 120,y,sprintf('%d/%d',z$present,z$assessable),adj=.5,cex=.8,col=cols[g],font=if(i==2)2 else 1)
  }
 }
 text(c(107,120),8.65,c('Açık','Kapalı'),cex=.8,col=cols)
 mtext('Şekil 9B  Geç dönem bulguları',3,line=2.9,adj=0,cex=1.05,font=2)
 mtext('Travma sonrası 10–14. ay · Noktalar yüzde, çizgiler Wilson %95 GA',3,line=1.7,adj=0,cex=.79)
 mtext('Her bulgunun paydası durumu bilinen gözlerdir. Afaki ve psödofaki lens durumudur.',1,line=3.35,cex=.65,adj=0)
}
png(file.path(out,'Selin_Sekil_9B_Gec_Donem_R.png'),width=12.8,height=7.6,units='in',res=180,type='cairo',bg='white');draw();dev.off()
cairo_pdf(file.path(out,'Selin_Sekil_9B_Gec_Donem_R.pdf'),width=12.8,height=7.6,family='DejaVu Sans');draw();dev.off()
write.csv(dat,file.path(out,'Selin_Sekil_9B_veri.csv'),row.names=FALSE,fileEncoding='UTF-8')
