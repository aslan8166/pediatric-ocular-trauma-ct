# Tablo 12: sayılar arşivlenmiş R çıktılarından tam doğrulukta alınır.
# Kullanım: Rscript tablo12.R Selin_R/results/models cikti_klasoru
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
performance <- read.csv(file.path(args[1], "model_performance.csv"))
pairs <- read.csv(file.path(args[1], "paired_performance_changes.csv"))
plan <- data.frame(
  model_TR = c("Yalnız OTS", "OTS + BT6", "Yalnız başvuru GK", "Başvuru GK + BT6",
               "Yalnız POTS", "POTS + BT6", "Yalnız BT6", "Yalnız BT8",
               "OTS + BT8", "Başvuru GK + BT8", "POTS + BT8"),
  job = c("ots_ct6", "ots_ct6", "initial_ct6", "initial_ct6", "pots_ct6", "pots_ct6",
          "ct8_common_unadjusted", "ct8_common_unadjusted",
          "ots_ct8_common", "initial_ct8_common", "pots_ct8_common"),
  model = c("Clinical", "Clinical_CT6", "Clinical", "Clinical_CT6", "Clinical",
            "Clinical_CT6", "CT6", "CT8", rep("Clinical_CT8", 3))
)
key <- function(df) paste(df$job, df$model, sep = "/")
idx <- match(key(plan), key(performance))
stopifnot(!anyNA(idx), !anyDuplicated(key(performance)))
metrics <- c("eyes","events","auc_apparent","auc_corrected","brier_apparent",
             "brier_corrected","attempted","valid_paired")
out <- cbind(plan, performance[idx, metrics])
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
write.csv(out, file.path(args[2], "Tablo_12.csv"), row.names = FALSE, fileEncoding = "UTF-8")
same_runs <- subset(pairs, job %in% c("ots_ct8_common","initial_ct8_common","pots_ct8_common"))
stopifnot(nrow(same_runs) == 9L)
write.csv(same_runs, file.path(args[2], "ayni_yeniden_orneklemelerde_farklar.csv"), row.names = FALSE)
