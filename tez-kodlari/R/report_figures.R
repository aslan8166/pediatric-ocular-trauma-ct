# Generate report figures from the final deidentified dataset and binary-model output.
# Rscript report_figures.R analysis.csv fitted_probabilities.csv output_directory
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply analysis.csv, fitted_probabilities.csv, and an output directory.")
d <- read.csv(args[1], na.strings = c("", "NA"))
pred <- subset(read.csv(args[2]), job == "ots_ct6")
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
a <- subset(d, removed == 0 & is.finite(va6_logmar) & is.finite(ots_raw) & is.finite(ct6))
a$ots10 <- (100 - a$ots_raw) / 10
stopifnot(nrow(a) == 42, !anyDuplicated(a$patient_id))
pred_models <- c("Clinical", "Clinical_CT6")
stopifnot(all(table(pred$model) == 42))
counts <- with(d[!is.na(d$ct6), ], table(poor6m, ct6))
stopifnot(sum(counts) == 55)
formulas <- list(va6_logmar ~ ots10, va6_logmar ~ ots10 + ct6)
held_out <- lapply(formulas, function(f) {
  vapply(seq_len(nrow(a)), function(i) unname(predict(lm(f, a[-i, ]), a[i, ])), numeric(1))
})
colours <- c("#263E4A","#11726C","#C15F38","#CCD7D7")
draw <- function(name, fun, width=8, height=6){
  fn <- file.path(out, paste0(name,".png"))
  png(fn, width=width, height=height, units="in", res=180, type="cairo", bg="white")
  par(family="DejaVu Sans", fg=colours[1], col.axis=colours[1], col.lab=colours[1], col.main=colours[1])
  fun()
  invisible(dev.off())
}
for(lang in c("EN","TR")) {
  tr <- lang == "TR"
  word <- function(en, tur) if (tr) tur else en
  draw(paste0("continuous_primary_",lang), function(){
    par(mfrow=c(1,2),mar=c(4.2,4.0,2.4,.6),oma=c(2.0,0,.5,0),mgp=c(2.25,.65,0))
    for (i in 1:2) {
      x <- a$va6_logmar
      y <- held_out[[i]]
      low <- a$va6_type == "low_vision"
      plot(x,y,type="n",main=c("OTS","OTS + CT6")[i],xlim=c(-.26,3.18),ylim=c(-.26,3.18),xaxs="i",yaxs="i",
           xlab=word("Observed six-month BCVA (logMAR)","Ölçülen altıncı ay görmesi (logMAR)"),
           ylab=if (i==1) word("Predicted BCVA (logMAR)","Öngörülen görme (logMAR)") else "", cex.lab=.86,bty="l")
      abline(a=0,b=1,col="#A5AEAE",lty=2)
      points(x[!low],y[!low],pch=21,col=adjustcolor(colours[2],.8),bg=adjustcolor(colours[2],.28),cex=.85)
      points(x[low],y[low],pch=24,col=colours[3],bg=colours[3],cex=1.05)
    }
    par(xpd=NA)
    mtext(word("●  Chart acuity       ▲  CF, LP, NLP       – –  Perfect prediction","●  Eşel ile ölçüm       ▲  PS, IH, IHY       – –  Hatasız tahmin"), side=1, outer=TRUE,line=.55,cex=.79,col=colours[1])
  },8,4.4)
  draw(paste0("composite_counts_",lang),function(){
    par(mar=c(4.3,4.7,3.5,1),mgp=c(2.5,.65,0))
    bp <- barplot(counts, col=c("#BDCFD0",colours[3]),border=NA,ylim=c(0,max(colSums(counts))*1.28),
                  xlab=word("CT6 score","CT6 puanı"),ylab=word("Number of eyes","Göz sayısı"),
                  main=word("Six-month outcomes by CT6 score","CT6 puanına göre altıncı ay sonuçları"))
    text(bp,colSums(counts)+.65,labels=paste0(counts["1",],"/",colSums(counts)),cex=.9)
    legend("topright",word(c("Composite absent","Composite present"),c("Birleşik sonuç yok","Birleşik sonuç var")),
           fill=c("#BDCFD0",colours[3]),border=NA,bty="n",cex=.8)
    mtext(word("Labels give poor outcomes / eyes at each score","Her sütunda kötü sonuç görülen göz sayısı / toplam göz sayısı verilmiştir"),3,line=.35,cex=.75)
  })
  draw(paste0("composite_roc_",lang),function(){
    par(mar=c(4.6,4.7,3.7,1),mgp=c(2.5,.65,0))
    plot(0:1,0:1,type="n",xaxs="i",yaxs="i",bty="l",xlab=word("False positive rate","Yanlış pozitif oranı"),
         ylab=word("True positive rate","Doğru pozitif oranı"),
         main=word("Six-month composite: apparent ROC","Altıncı ay bileşik sonucu için ROC eğrileri"))
    abline(0,1,lty=2,col="#A5AEAE")
    labs <- character(2)
    for(i in 1:2) {
      z <- subset(pred,model==pred_models[i])
      score <- round(z$risk_flic,12)
      cut <- c(Inf, sort(unique(score),decreasing=TRUE))
      fp <- sapply(cut,function(v) mean(score[z$poor6m==0]>=v))
      tp <- sapply(cut,function(v) mean(score[z$poor6m==1]>=v))
      auc <- sum(diff(fp)*(head(tp,-1)+tail(tp,-1))/2)
      lines(fp,tp,col=colours[i],lwd=2.4,lty=c(2,1)[i])
      labs[i] <- paste0(c("OTS","OTS + CT6")[i]," (AUC ",formatC(auc,digits=3,format="f",decimal.mark=if(tr) "," else "."),")")
    }
    legend("bottomright",labs,col=colours[1:2],lty=c(2,1),lwd=2.4,bty="n")
    mtext(word("Development sample: 42 eyes, 7 events","Modelin kurulduğu örneklem: 42 göz, 7 olay"),3,line=.4,cex=.8)
  })
}
