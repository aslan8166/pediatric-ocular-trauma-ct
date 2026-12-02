# Rscript consensus_vitreous_hemorrhage.R {MERGED.xlsx|analysis.csv} OUTPUT_DIRECTORY
# All outputs are aggregate. No unprocessed source values or identifiers are exported.
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the merged workbook or analysis.csv and an output directory.")
source_file <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
if (!requireNamespace("logistf", quietly = TRUE)) stop("Install the R package logistf")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save_result <- function(df, name) write.csv(df, file.path(out, name), row.names = FALSE, na = "")

read_workbook <- function(workbook) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install the R package readxl")
  read_columns <- function(sheet, cols) {
    # An explicit range/column selection avoids loading unrelated clinical data.
    headers <- names(readxl::read_excel(workbook,sheet=sheet,n_max=0,.name_repair="minimal"))
    stopifnot(all(cols %in% headers))
    types <- ifelse(headers %in% cols,"text","skip")
    dat <- as.data.frame(readxl::read_excel(workbook,sheet=sheet,col_types=types,
                                           .name_repair="minimal"))
    dat[!is.na(dat$Goz_ID) & grepl("^E[0-9]+$",dat$Goz_ID),cols,drop=FALSE]
  }
  ct <- read_columns("02_CT_Okuma",c("Goz_ID","Calisma_ID","Vitreus_Hemorajisi_Derece"))
  sc <- read_columns("03_Skor_Sonuc",c("Goz_ID","6. ay BCVA logMAR (4–8 ay)",
                                       "Evisserasyon_Enukleasyon",
                                       "6. ay BCVA ≤0,1 veya göz çıkarılması"))
  stopifnot(!anyDuplicated(ct$Goz_ID),!anyDuplicated(sc$Goz_ID),
            setequal(ct$Goz_ID,sc$Goz_ID),!anyNA(ct$Calisma_ID))
  ct <- ct[order(ct$Goz_ID),]
  sc <- sc[match(ct$Goz_ID,sc$Goz_ID),]
  labels <- c("0 Yok"=0L,"I Minimal"=1L,"II Kısmi"=2L,"III Tam"=3L,"Belirsiz"=NA_integer_)
  bool <- c("Evet"=1L,"Hayır"=0L)
  stopifnot(all(vapply(list(sc[[3]],sc[[4]]),function(v) all(v %in% names(bool)),logical(1))),
            all(ct[[3]] %in% names(labels)))
  data.frame(eye=ct$Goz_ID, child=sprintf("P%03d",match(ct$Calisma_ID,unique(ct$Calisma_ID))),
                  grade=unname(labels[ct[[3]]]), va=as.numeric(sc[[2]]),
                  removed=unname(bool[sc[[3]]]), poor=unname(bool[sc[[4]]]))
}

read_export <- function(path) {
  x <- read.csv(path, na.strings = c("", "NA"))
  columns <- c("eye_id", "patient_id", "ct_vh_grade", "va6_logmar", "removed", "poor6m")
  stopifnot(all(columns %in% colnames(x)), !anyNA(x$eye_id), !anyDuplicated(x$eye_id),
            !anyNA(x$patient_id), all(na.omit(x$ct_vh_grade) %in% 0:3),
            all(x$removed %in% 0:1), all(x$poor6m %in% 0:1))
  data.frame(eye = x$eye_id, child = x$patient_id, grade = as.integer(x$ct_vh_grade),
             va = x$va6_logmar, removed = as.integer(x$removed), poor = as.integer(x$poor6m))
}

d <- switch(tolower(tools::file_ext(source_file)), xlsx = read_workbook(source_file),
            csv = read_export(source_file), stop("Expected .xlsx or .csv input"))
d <- d[order(d$eye), ]
stopifnot(nrow(d)==59L, length(unique(d$child))==58L,
          all(table(d$child) <= 2L),
          all(is.na(d$va[d$removed==1L])),
          identical(d$poor,as.integer(d$removed==1L | d$va>=1)))
one_eye <- function(x, pick_last=FALSE) {
 x <- x[order(x$child,x$eye),]
 x[!duplicated(x$child,fromLast=pick_last),]
}
describe_grade <- function(code) {
 z <- if(is.na(code))d[is.na(d$grade),] else d[which(d$grade==code),]
 v <- z$va[is.finite(z$va)]
 q <- if(length(v))quantile(v,c(.25,.5,.75),names=FALSE) else rep(NA_real_,3)
 data.frame(grade=if(is.na(code))"Uncertain" else as.character(code), eyes=nrow(z),
            percent_of_all_eyes=100*nrow(z)/nrow(d),
            children=length(unique(z$child)), numeric_VA=length(v), VA_median=q[2],
            VA_q1=if(length(v)>1L) q[1] else NA_real_,
            VA_q3=if(length(v)>1L) q[3] else NA_real_, removed=sum(z$removed),
            composite_events=sum(z$poor), composite_denominator=nrow(z),
            composite_percent=100*mean(z$poor))
}
save_result(do.call(rbind,lapply(c(0:3,NA_integer_),describe_grade)),"grade_distribution.csv")
graded <- d[!is.na(d$grade),]
acuity <- graded[is.finite(graded$va) & graded$removed==0L,]
rho_boot <- function(z,seed,reps=2000L) {
 groups <- split(seq_len(nrow(z)),z$child)
 set.seed(seed)
 draw_rho <- function(iteration) {
   selected <- sample.int(length(groups),length(groups),replace=TRUE)
   s <- z[unlist(groups[selected],use.names=FALSE),]
   if(length(unique(s$grade))>1L && length(unique(s$va))>1L)
     cor(s$grade,s$va,method="spearman") else NA_real_
 }
 v <- vapply(seq_len(reps),draw_rho,numeric(1))
 finite <- v[is.finite(v)]
 if(length(finite)<.9*reps)stop("Insufficient informative bootstrap samples")
 ci <- quantile(finite,c(.025,.975),names=FALSE)
 data.frame(eyes=nrow(z),children=length(groups),rho=cor(z$grade,z$va,method="spearman"),
            ci_low=ci[1],ci_high=ci[2],
            p_nominal=cor.test(z$grade,z$va,method="spearman",exact=FALSE)$p.value,
            attempts=reps,valid=length(finite))
}
stopifnot(nrow(graded)==58L,length(unique(graded$child))==57L,
          nrow(acuity)==57L,length(unique(acuity$child))==56L)
continuous_all <- rho_boot(acuity,2026110809L)
continuous_one <- one_eye(acuity)
continuous_all$one_eye_n <- nrow(continuous_one)
continuous_all$one_eye_rho <- cor(continuous_one$grade,continuous_one$va,method="spearman")
save_result(continuous_all,"continuous_VA.csv")
# Compare severity among the confirmed VH-positive eyes with recorded numeric VA.
# Exactly one of the nine observations has grade II; grade labels can be permuted exactly.
positive <- acuity[acuity$grade>0,]
stopifnot(!anyDuplicated(positive$child), nrow(positive)==9L,
          sum(positive$grade==1)==8L,sum(positive$grade==2)==1L)
positive_rho <- cor(positive$grade,positive$va,method="spearman")
null_rhos <- vapply(seq_len(nrow(positive)),function(i) {
  lab <- rep(1L,nrow(positive));lab[i] <- 2L
  cor(lab,positive$va,method="spearman")
},numeric(1))
save_result(data.frame(eyes=nrow(positive),children=nrow(positive),grade_I=8L,grade_II=1L,
                       grade_III=0L,rho=positive_rho,allocations=length(null_rhos),
                       exact_p=mean(abs(null_rhos)>=abs(positive_rho)-1e-12)),
            "hemorrhage_positive_continuous.csv")
fit_binary <- function(z,cohort) {
 fit <- logistf::logistf(poor~grade,data=z,pl=TRUE)
 data.frame(cohort=cohort,eyes=nrow(z),children=length(unique(z$child)),events=sum(z$poor),
            non_events=sum(z$poor==0L),OR_per_grade=exp(unname(coef(fit)['grade'])),
            profile_ci_low=exp(unname(fit$ci.lower['grade'])),
            profile_ci_high=exp(unname(fit$ci.upper['grade'])),
            penalized_profile_likelihood_p=unname(fit$prob['grade']))
}
sets <- list(all_graded_eyes=graded,lowest_eligible_eye_ID=one_eye(graded),
             highest_eligible_eye_ID=one_eye(graded,TRUE))
save_result(do.call(rbind,Map(fit_binary,sets,names(sets))),"binary_firth.csv")

# An exact score test conditional on the number of poor outcomes and each grade margin,
# used only on independent children. The event score sum is sum(event count * grade).
exact_trend <- function(z,cohort) {
 stopifnot(!anyDuplicated(z$child))
 n <- tabulate(z$grade+1L,nbins=4L)
 N <- sum(n); K <- sum(z$poor)
 obs <- sum(z$grade*z$poor)
 expected_num <- K*sum((0L:3L)*n)
 allocations <- expand.grid(lapply(n[2:4],function(k) 0L:k),KEEP.OUT.ATTRS=FALSE)
 cells <- cbind(K-rowSums(allocations),allocations)
 cells <- as.matrix(cells[cells[,1]>=0 & cells[,1]<=n[1],,drop=FALSE])
 probs <- exp(apply(cells,1L,function(k)sum(lchoose(n,k))-lchoose(N,K)))
 scores <- as.numeric(cells%*%(0L:3L))
 stopifnot(abs(sum(probs)-1)<1e-9)
 extreme <- abs(N*scores-expected_num)>=abs(N*obs-expected_num)
 data.frame(cohort=cohort,eyes=N,children=N,events=K,event_grade_score_sum=obs,
            null_expected_sum=expected_num/N,exact_two_sided_p=sum(probs[extreme]))
}
save_result(do.call(rbind,Map(exact_trend,sets[-1L],names(sets)[-1L])),
            "independent_eye_exact_trend.csv")
writeLines(c(paste("Source:", basename(source_file)), paste("Input MD5:", unname(tools::md5sum(source_file))), capture.output(sessionInfo())), file.path(out, "R_session.txt"))
