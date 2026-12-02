# Toplu hücre sayılarından özgün tezin nokta tahminlerini doğrular.
betik <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
kendi_dosyasi <- if (sys.nframe() > 0L) sys.frame(1)$ofile else NULL
dizin <- if (!is.null(kendi_dosyasi)) dirname(kendi_dosyasi) else if (!is.na(betik)) dirname(betik) else "."
source(file.path(dizin, "uyum.R"), encoding = "UTF-8")
veri <- read.csv(file.path(dizin, "hucre_sayilari.csv"), stringsAsFactors = FALSE)
arsiv <- read.csv(file.path(dizin, "arsiv_nokta_tahminleri.csv"), stringsAsFactors = FALSE)
yeniden <- hesapla_uyum(veri)
anahtar <- c("variable", "metric")
kontrol <- merge(yeniden, arsiv, by = anahtar, all = TRUE, suffixes = c(".r", ".arsiv"))
stopifnot(nrow(veri) == 19L * 3L^2L + 4L^2L, length(unique(veri$variable)) == 20L,
          nrow(yeniden) == 59L, nrow(arsiv) == 59L, nrow(kontrol) == 59L,
          !anyDuplicated(yeniden[anahtar]), !anyDuplicated(arsiv[anahtar]),
          all(kontrol$paired_eyes.r == kontrol$paired_eyes.arsiv),
          all(kontrol$paired_eyes.r + kontrol$excluded_eyes == 59L),
          identical(is.na(kontrol$estimate.r), is.na(kontrol$estimate.arsiv)))
sapma <- max(abs(kontrol$estimate.r - kontrol$estimate.arsiv), na.rm = TRUE)
stopifnot(sapma < 1e-12)
cat(sprintf(paste0("%d değişkende %d nokta tahmini kontrol edildi. ",
                   "%d'inde iki hesap da tanımsız. En büyük mutlak fark %.3g.\n"),
            length(unique(veri$variable)), nrow(kontrol),
            sum(is.na(kontrol$estimate.r)), sapma))
