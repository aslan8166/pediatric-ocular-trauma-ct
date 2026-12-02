# Rscript --vanilla dogrula.R
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
root <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

run_check <- function(folder, script) {
  old_dir <- setwd(file.path(root, folder))
  on.exit(setwd(old_dir), add = TRUE)
  cat(sprintf("\n[%s/%s]\n", folder, script))
  code <- system2(exe, c("--vanilla", shQuote(script)))
  if (code != 0L) stop(sprintf("Kontrol başarısız oldu (%s/%s).", folder, script))
}

run_check("veri", "goz_analizi.R")
run_check("model", "check_primary.R")
run_check("aggregate", "verify.R")
run_check("okuyucu", "dogrula.R")
cat("\nTüm açık tez kontrolleri tamamlandı.\n", R.version.string, "\n")
