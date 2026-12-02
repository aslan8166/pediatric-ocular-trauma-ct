# Kullanım: Rscript ekleri_calistir.R /yol/Selin_R yeni_ek_ciktilar
# Ana paket klasöründe data/analysis.csv ve results/models/ bulunmalıdır.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Ana Selin_R klasörünü ve yeni çıktı klasörünü belirtin.")
ana <- normalizePath(args[1], mustWork = TRUE)
csv <- file.path(ana, "data", "analysis.csv")
models <- file.path(ana, "results", "models")
run_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
ekler <- dirname(normalizePath(run_file, mustWork = TRUE))
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
if (length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Yeniden üretim için boş bir çıktı klasörü seçin.")
}
run <- function(folder, script, input, csv_name = NULL) {
  dest <- file.path(out, folder)
  dir.create(dest)
  output_arg <- if (is.null(csv_name)) dest else file.path(dest, csv_name)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    args = shQuote(c(file.path(ekler, folder, script), input, output_arg)))
  if (status != 0L) stop("Betik tamamlanamadı: ", script)
}
run("01_Basvuru_GK_BT6", "initial_va_bt6_extension.R", csv)
run("02_OTS_erken_logMAR", "OTS_Erken_Donem_Korelasyonu.R", csv,
    "OTS_Erken_Donem_Korelasyonu.csv")
run("03_BT6_gruplarinda_POTS", "ortanca_POTS.R", csv)
run("04_Tablo12_ve_eslestirilmis_BT8", "tablo12.R", models)
run("05_OTS_hesaplanamayan_gozler_Sekil5C", "BT8_skorlarina_gore_sayim.R", csv)
