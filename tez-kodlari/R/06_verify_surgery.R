# Verify the eye-level clinical export against the independently produced surgical ledger.
# Usage from project root: Rscript --vanilla R/06_verify_surgery.R .
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if (length(args)) args[1] else getwd())
read_table <- function(path) read.csv(file.path(root, path), stringsAsFactors=FALSE)
clinical <- read_table("data/analysis.csv")
ledger <- read_table("results/surgery/all_eye_reconciliation.csv")
stopifnot(nrow(clinical) == 59L, nrow(ledger) == 59L, !anyDuplicated(clinical$eye_id),
          !anyDuplicated(ledger$Goz_ID), setequal(clinical$eye_id, ledger$Goz_ID))
aligned <- ledger[match(clinical$eye_id, ledger$Goz_ID), ]
stopifnot(all(clinical$surgery_count == aligned$recorded_total),
          all(clinical$surgery_count == aligned$occupied_entries),
          sum(clinical$surgery_count) == 82L, sum(aligned$initial_entries) == 44L,
          sum(aligned$followup_entries) == 38L, sum(clinical$surgery_count > 0L) == 47L,
          all(aligned$difference_total_minus_entries == 0))
describe <- function(field) {
  values <- clinical[[field]]
  known <- values[is.finite(values)]
  data.frame(variable=field, eligible_eyes=nrow(clinical), observed=length(known),
             missing=sum(!is.finite(values)), mean=mean(known), sd=sd(known),
             median=median(known), q1=as.numeric(quantile(known,.25)),
             q3=as.numeric(quantile(known,.75)), min=min(known), max=max(known))
}
summaries <- do.call(rbind, lapply(c("presentation_hours","surgery_hours","surgery_count"),describe))
write.csv(summaries,file.path(root,"results/surgery/clinical_export_descriptives.csv"),row.names=FALSE)
cat("All 59 eye-level surgical totals agree. All 82 sessions reconcile.\n")
