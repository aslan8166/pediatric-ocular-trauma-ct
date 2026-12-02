# Usage: Rscript surgery.R <clinical-workbook.xlsx> <surgery-codebook.xlsx> <output-dir>
# The endpoint and timing clarifications are those supplied by the investigators.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, all(file.exists(args[1:2])))
suppressPackageStartupMessages(library(readxl))
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
save_table <- function(name, object) {
  write.csv(object, file.path(args[3], paste0(name, ".csv")), row.names = FALSE, na = "",
            fileEncoding = "UTF-8")
}
read_selected <- function(sheet, fields) {
  header <- names(read_excel(args[1], sheet = sheet, n_max = 0, .name_repair = "minimal"))
  positions <- match(names(fields), header)
  stopifnot(!anyNA(positions), all(diff(positions) > 0))
  types <- rep("skip", length(header))
  types[positions] <- "text"
  x <- as.data.frame(read_excel(args[1], sheet=sheet, col_types=types, .name_repair="minimal"))
  names(x) <- unname(fields)
  x <- x[grepl("^E[0-9]{3}$", x$Goz_ID), , drop=FALSE]
  stopifnot(nrow(x) > 0, !anyDuplicated(x$Goz_ID))
  x
}
clin <- read_selected("01_Veri_Girisi", c(Goz_ID="Goz_ID",Globe_Tipi="globe",
   "travma sonrası acilden alınan operasyon tipi"="index_text",
   "travma sonrası ilk cerrahi tipi no"="index_code"))
# Discover every named follow-up description/code pair in the supplied workbook.
score_headers <- names(read_excel(args[1],sheet="03_Skor_Sonuc",n_max=0,.name_repair="minimal"))
text_headers <- grep("^Ek ameliyat tipi *\\([0-9]+\\)$",score_headers,ignore.case=TRUE,value=TRUE)
code_headers <- grep("^ek aml *\\([0-9]+\\)$",score_headers,ignore.case=TRUE,value=TRUE)
slot_num <- function(x) as.integer(sub(".*\\(([0-9]+)\\)$","\\1",x))
slots <- sort(slot_num(text_headers))
stopifnot(length(slots)>0L, !anyDuplicated(slots), !anyDuplicated(slot_num(code_headers)),
          identical(slots,seq_len(max(slots))),identical(slots,sort(slot_num(code_headers))))
slot_fields <- unlist(lapply(slots,function(k) setNames(c(paste0("t",k),paste0("c",k)),
  c(text_headers[slot_num(text_headers)==k],code_headers[slot_num(code_headers)==k]))),use.names=TRUE)
follow <- read_selected("03_Skor_Sonuc", c(Goz_ID="Goz_ID","6. ay BCVA logMAR (4–8 ay)"="logmar6",
   Evisserasyon_Enukleasyon="removed","6. ay BCVA ≤0,1 veya göz çıkarılması"="poor",
   Cerrahi_Gereksinimi="any_surgery",Cerrahi_Islem_Sayisi="recorded_total",
   slot_fields))
stopifnot(setequal(clin$Goz_ID,follow$Goz_ID))
d <- merge(clin, follow, by="Goz_ID",sort=TRUE)
yesno <- function(x){ stopifnot(all(x %in% c("Evet","Hayır"))); x == "Evet" }
d$poor <- yesno(d$poor)
d$removed <- yesno(d$removed)
d$any_surgery <- yesno(d$any_surgery)
d$recorded_total <- as.integer(d$recorded_total)
d$workbook_total <- d$recorded_total
stopifnot(all(d$recorded_total >= 0), all(d$any_surgery == (d$recorded_total>0)),
          all(d$poor == (d$removed | as.numeric(d$logmar6)>=1)))
d$globe <- c("Açık glob (OGI)"="Open","Kapalı glob (CGI)"="Closed")[d$globe]
stopifnot(!anyNA(d$globe))

# Read labels and inclusions from the supplied dictionary; its final row is a note.
cb <- as.data.frame(read_excel(args[2],sheet="Surgical codes",col_types="text"))
stopifnot(identical(names(cb), c("Code","Procedure","Includes")))
cb <- cb[grepl("^[0-9]+$",cb$Code),]
stopifnot(!anyDuplicated(cb$Code), !anyNA(cb$Procedure), nrow(cb)>0)
labels <- setNames(cb$Procedure,cb$Code)
canonical <- function(x) {
  codes <- gsub("[[:space:]]","",x)
  if (is.na(codes) || codes=="") return(NA_character_)
  stopifnot(grepl("^[0-9]+([+][0-9]+)*$",codes))
  elements <- strsplit(codes,"+",fixed=TRUE)[[1]]
  stopifnot(all(elements %in% cb$Code), !anyDuplicated(elements))
  paste(sort(as.integer(elements)),collapse="+")
}
label_combination <- function(code) {
  if (is.na(code)) return(NA_character_)
  paste(unname(labels[strsplit(code,"+",fixed=TRUE)[[1]]]),collapse=" + ")
}
entry_rows <- function(slot, text, code) {
  text <- trimws(text); text[!is.na(text) & text==""] <- NA_character_
  # The exported ledger needs the procedure wording, not calendar dates.
  text <- trimws(gsub("\\(?[0-9]{1,2}[./-][0-9]{1,2}[./-][0-9]{2,4}\\)?","",text))
  source_code <- code
  code <- vapply(code,canonical,"",USE.NAMES=FALSE)
  keep <- !is.na(text)|!is.na(code)
  data.frame(Goz_ID=d$Goz_ID[keep],slot=rep.int(slot,sum(keep)),source_text=text[keep],source_code=source_code[keep],
             code=code[keep],code_source=rep.int("Workbook",sum(keep)),
             procedure=vapply(code[keep],label_combination,"",USE.NAMES=FALSE),stringsAsFactors=FALSE)
}
index <- entry_rows(0L,d$index_text,d$index_code)
fu <- do.call(rbind,lapply(slots,function(k) entry_rows(k,d[[paste0("t",k)]],d[[paste0("c",k)]])))
stopifnot(!anyNA(index$code), !anyNA(index$source_text), !anyNA(fu$source_text),
          !anyDuplicated(index$Goz_ID), !anyDuplicated(fu[c("Goz_ID","slot")]),
          all(c(index$Goz_ID,fu$Goz_ID) %in% d$Goz_ID[d$any_surgery]))
fu <- fu[order(fu$Goz_ID,fu$slot),]
workbook_fu <- fu
# Investigation-specific decisions are read from the restricted review records.
# Keep them separately from the destination of this run.
review_dir <- file.path(dirname(args[1]), "surgery_review")
read_review <- function(name) {
  path <- file.path(review_dir, paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing restricted review input: ", path)
  read.csv(path, colClasses = "character", na.strings = c("", "NA"),
           fileEncoding = "UTF-8", check.names = FALSE)
}
key <- function(eye, slot) paste(eye, as.integer(slot), sep = ":")
decision <- read_review("coding_adjudication")
jj <- match(key(decision$Goz_ID, decision$slot), key(fu$Goz_ID, fu$slot))
stopifnot(!anyNA(jj), !anyDuplicated(jj), all(decision$code %in% cb$Code),
          identical(fu$source_text[jj], decision$source_text),
          identical(fu$source_code[jj], decision$source_code))
fu$code[jj] <- decision$code
fu$procedure[jj] <- vapply(decision$code, label_combination, character(1), USE.NAMES = FALSE)
fu$code_source[jj] <- decision$code_source
adjudication <- fu[jj,c("Goz_ID","slot","source_text","source_code","code","procedure","code_source")]
adjudication$confirmed_detail <- decision$confirmed_detail

review <- read_review("confirmed_operations")
confirmed <- setNames(as.integer(review$confirmed_total), review$Goz_ID)
ii <- match(names(confirmed), d$Goz_ID)
stopifnot(!anyNA(ii), !anyDuplicated(ii), all(d$any_surgery[ii]),
          all(d$workbook_total[ii] == confirmed))
operation_adjudications <- data.frame(
  Goz_ID = names(confirmed), workbook_total = d$workbook_total[ii], confirmed_total = unname(confirmed),
  workbook_followup_entries = vapply(names(confirmed), function(id) sum(workbook_fu$Goz_ID == id), integer(1)),
  analyzed_followup_entries = vapply(names(confirmed), function(id) sum(fu$Goz_ID == id), integer(1)),
  confirmed_detail = review$confirmed_detail, confirmation_source = review$confirmation_source)
stopifnot(all(operation_adjudications$analyzed_followup_entries == unname(confirmed)))
source_key <- key(workbook_fu$Goz_ID, workbook_fu$slot)
analysis_key <- key(fu$Goz_ID, fu$slot)
source_log <- workbook_fu[c("Goz_ID","slot","source_text","source_code")]
source_log$retained <- source_key %in% analysis_key
source_log$analysis_code <- fu$code[match(source_key, analysis_key)]
notes <- read_review("followup_source_to_analysis")
note_key <- key(notes$Goz_ID, notes$slot)
stopifnot(!anyDuplicated(note_key), setequal(note_key, source_key))
source_log$decision <- notes$decision[match(source_key, note_key)]
stopifnot(identical(source_log$analysis_code, notes$analysis_code[match(source_key, note_key)]))

case_review <- read_review("confirmations")
stopifnot(!anyDuplicated(case_review$Goz_ID), all(case_review$Goz_ID %in% d$Goz_ID),
          all(names(confirmed) %in% case_review$Goz_ID))
elective <- setNames(case_review$timing_note[match(names(confirmed), case_review$Goz_ID)],
                     names(confirmed))
initial_ids <- index$Goz_ID
followup_ids <- unique(fu$Goz_ID)
d$index <- d$Goz_ID %in% initial_ids
d$further <- d$Goz_ID %in% followup_ids
d$elective <- d$Goz_ID %in% names(elective)
stopifnot(all(d$further[d$elective]),all(d$globe[d$elective]=="Closed"),
          !any(d$index[d$elective]),setequal(d$Goz_ID[d$any_surgery & !d$index],names(elective)))
d$pathway <- ifelse(d$index,"Emergency index procedure",
                    ifelse(d$elective,"Elective follow-up only","No surgery"))
d$coverage <- ifelse(d$index & d$further,"Index and follow-up entries",
                  ifelse(d$index,"Index entry only",ifelse(d$elective,"Elective follow-up only","No surgery")))
pathway_table <- function(g) do.call(rbind,lapply(unique(g),function(kind){
  i <- which(g==kind)
  data.frame(pathway=kind,eyes=length(i),pct_cohort=100*length(i)/nrow(d),
             open=sum(d$globe[i]=="Open"),closed=sum(d$globe[i]=="Closed"),poor_eyes=sum(d$poor[i]))
}))
poor_ids <- d$Goz_ID[d$poor]
# Entry percentages use coded entries. Eye percentages use eyes with at least one
# occupied slot in the relevant stage (even if the only entry is unclassified).
count_codes <- function(entries,components=FALSE) {
  typed <- entries[!is.na(entries$code),,drop=FALSE]
  levels <- if (components) cb$Code else unique(typed$code)
  tokens <- strsplit(typed$code,"+",fixed=TRUE)
  out <- do.call(rbind,lapply(levels,function(k) {
    ix <- if(components) vapply(tokens,function(x) k %in% x,logical(1)) else typed$code==k
    eyes <- unique(typed$Goz_ID[ix])
    data.frame(code=k,procedure=label_combination(k),entries=sum(ix),
       pct_entries=100*sum(ix)/nrow(typed),eyes=length(eyes),
       pct_eyes=100*length(eyes)/length(unique(entries$Goz_ID)),poor_eyes=sum(eyes %in% poor_ids))
  }))
  if (!components) out <- out[order(-out$entries,out$code),]
  out
}
source_count <- function(ids) as.integer(table(factor(ids,levels=d$Goz_ID)))
ledger <- data.frame(Goz_ID=d$Goz_ID, recorded_total=d$recorded_total,workbook_total=d$workbook_total,
                     initial_entries=as.integer(d$index),followup_entries=source_count(fu$Goz_ID),
                     coded_followup=source_count(fu$Goz_ID[!is.na(fu$code)]))
ledger$occupied_entries <- ledger$initial_entries+ledger$followup_entries
ledger$difference_total_minus_entries <- ledger$recorded_total-ledger$occupied_entries
mismatch <- ledger[ledger$difference_total_minus_entries != 0,]
by_slot <- do.call(rbind,lapply(slots,function(k) {
  s <- fu[fu$slot==k,]
  data.frame(slot=k,occupied=nrow(s),coded=sum(!is.na(s$code)),uncoded=sum(is.na(s$code)),eyes=length(unique(s$Goz_ID)))
}))
slot_mix <- function(components=FALSE) do.call(rbind,lapply(slots,function(k) {
  cbind(slot=k,count_codes(fu[fu$slot==k,],components))
}))
initial_combos <- count_codes(index)
initial_components <- count_codes(index,TRUE)
fu_combos <- count_codes(fu)
fu_components <- count_codes(fu,TRUE)
# Frequencies here use the operation count recorded in this workbook.
opcounts <- as.data.frame(table(d$recorded_total))
names(opcounts) <- c("recorded_total","eyes")
opcounts$recorded_total <- as.integer(as.character(opcounts$recorded_total))
opcounts$pct_cohort <- 100*opcounts$eyes/nrow(d)
opcounts$pct_operated <- ifelse(opcounts$recorded_total==0,NA,100*opcounts$eyes/sum(d$any_surgery))

ids <- case_review$Goz_ID
patient_confirmation <- data.frame(Goz_ID=ids,globe=d$globe[match(ids,d$Goz_ID)],
   index_code=index$code[match(ids,index$Goz_ID)],index_text=index$source_text[match(ids,index$Goz_ID)],
   first_followup_code=fu$code[match(ids,fu$Goz_ID)],timing_note=case_review$timing_note)
patient_confirmation$confirmed_total <- d$recorded_total[match(ids,d$Goz_ID)]
patient_confirmation$followup_entries <- ledger$followup_entries[match(ids,ledger$Goz_ID)]
first <- strsplit(index$code,"+",fixed=TRUE)
code_count <- function(x) sum(lengths(strsplit(x[!is.na(x)],"+",fixed=TRUE)))
summary <- c(total_eyes=nrow(d), operated_eyes=sum(d$any_surgery), no_surgery=sum(!d$any_surgery),
   emergency_index=nrow(index), elective_only=sum(d$elective), followup_eyes=length(followup_ids),
   eyes_index_and_followup=sum(d$index & d$further),
   eyes_with_index_only_entry=sum(d$index & !d$further), eyes_total_suggests_extra_after_index_no_followup=sum(d$index & !d$further & d$recorded_total>1),
   index_single=sum(lengths(first)==1),index_double=sum(lengths(first)==2),index_triple=sum(lengths(first)==3),
   index_component_occurrences=code_count(index$code),followup_occupied=nrow(fu),followup_coded=sum(!is.na(fu$code)),
   followup_uncoded=sum(is.na(fu$code)),followup_codes_from_workbook=sum(!is.na(fu$source_code)),
   followup_codes_from_clarification=sum(fu$code_source!="Workbook"),followup_component_occurrences=code_count(fu$code),
   sum_recorded_surgery_count=sum(d$recorded_total),sum_occupied_slots=sum(ledger$occupied_entries),
   mismatched_eyes=nrow(mismatch),total_exceeds_slots=sum(mismatch$difference_total_minus_entries>0),
   total_lower_than_slots=sum(mismatch$difference_total_minus_entries<0),
   recorded_count_median_operated=median(d$recorded_total[d$any_surgery]),
   recorded_count_min_operated=min(d$recorded_total[d$any_surgery]),
   recorded_count_max_operated=max(d$recorded_total[d$any_surgery]),
   poor_eyes_all=sum(d$poor),followup_poor_eyes=sum(followup_ids %in% poor_ids),
   workbook_followup_entries=nrow(workbook_fu),excluded_duplicate_entries=sum(!source_log$retained))
# Data consistency checks (all input counts derived anew).
stopifnot(sum(initial_combos$entries)==nrow(index),
          sum(initial_components$entries)==code_count(index$code),
          sum(fu_combos$entries)==sum(!is.na(fu$code)),
          sum(fu_components$entries)==code_count(fu$code),
          sum(by_slot$occupied)==nrow(fu),sum(by_slot$coded)==sum(!is.na(fu$code)),
          all(ledger$difference_total_minus_entries[ii]==0),
          all(ledger$occupied_entries >= ledger$coded_followup))
all_entries <- rbind(index,fu)
# Conditional operation order: source column order is the only available
# ordering. Restrict to operated eyes with a reconciled total and contiguous
# follow-up slots. Start at operation 1 even if it occurred electively.
eligible <- ledger$Goz_ID[ledger$recorded_total>0 & ledger$difference_total_minus_entries==0]
contiguous <- vapply(eligible,function(id) {
  slots <- fu$slot[fu$Goz_ID==id]
  identical(sort(as.integer(slots)),seq_len(length(slots)))
},logical(1))
eligible <- eligible[contiguous]
ordered <- all_entries[all_entries$Goz_ID %in% eligible,]
ordered <- ordered[order(ordered$Goz_ID,ordered$slot),]
ordered$operation_number <- as.integer(ave(ordered$slot,ordered$Goz_ID,FUN=seq_along))
compare_orders <- seq_len(max(ordered$operation_number))
ordinal_totals <- do.call(rbind,lapply(compare_orders,function(k) {
  s <- ordered[ordered$operation_number==k,]
  data.frame(operation_number=k,eligible_operated_eyes=length(eligible),
             eyes_reported_at_least_k_full_cohort=sum(d$recorded_total>=k),
             eyes_with_kth_entry=nrow(s),coded=sum(!is.na(s$code)),uncoded=sum(is.na(s$code)))
}))
ordinal_mix <- do.call(rbind,lapply(compare_orders,function(k) {
  s <- ordered[ordered$operation_number==k,]
  group <- ifelse(is.na(s$code),"Unclassified",s$code)
  do.call(rbind,lapply(unique(group),function(g) {
    z <- s[group==g,]
    data.frame(operation_number=k,code=g,
               procedure=if (g=="Unclassified") "Unclassified text entry" else label_combination(g),
               eyes=nrow(z),denominator=nrow(s),pct_all_kth_entries=100*nrow(z)/nrow(s))
  }))
}))
stopifnot(nrow(ordered)==sum(ledger$recorded_total[match(eligible,ledger$Goz_ID)]),
          all(aggregate(eyes~operation_number,ordinal_mix,sum)$eyes==ordinal_totals$eyes_with_kth_entry))
outputs <- list(initial_combinations=initial_combos,initial_components=initial_components,
                initial_entries=index,followup_entries=fu,followup_combinations=fu_combos,
                followup_components=fu_components,followup_by_slot=by_slot,
                followup_by_slot_combinations=slot_mix(),followup_by_slot_components=slot_mix(TRUE),
                pathways=pathway_table(d$pathway),coverage=pathway_table(d$coverage),
                confirmations=patient_confirmation,reconciliation=mismatch,all_eye_reconciliation=ledger,
                recorded_total_distribution=opcounts,all_stage_components=count_codes(all_entries,TRUE),
                source_codebook=cb,coding_adjudication=adjudication,
                confirmed_operations=operation_adjudications,followup_source_to_analysis=source_log,
                reconciled_operation_order_coverage=ordinal_totals,reconciled_operation_order_types=ordinal_mix,
                reconciled_operation_order_entries=ordered,
                summary=data.frame(measure=names(summary),value=unname(summary)),
                source_manifest=data.frame(role=c("clinical workbook","procedure codebook"),
                  filename=basename(args[1:2]),md5=unname(tools::md5sum(args[1:2]))))
for (nm in names(outputs)) save_table(nm,outputs[[nm]])
# Do not retain a superseded hypothetical table on reruns to this directory.
obsolete <- file.path(args[3],"ppv_sensitivity.csv")
if (file.exists(obsolete)) stopifnot(file.remove(obsolete))
writeLines(capture.output(sessionInfo()),file.path(args[3],"R_session.txt"))
print(summary); print(by_slot); print(fu_components[fu_components$entries>0,])
