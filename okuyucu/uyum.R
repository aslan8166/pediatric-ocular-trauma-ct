# İki bağımsız BT okuyucusunun toplu hücre sayılarından uyum tahminleri.
# Girdi her değişken için tam kare bir çapraz tablo içerir.
hesapla_uyum <- function(veri) {
  gereken <- c("variable", "analysis", "radiologist", "ophthalmologist", "count")
  if (!all(gereken %in% names(veri)) || !nrow(veri) ||
      anyNA(veri[gereken]) || !is.numeric(veri$count) ||
      any(!is.finite(veri$count) | veri$count < 0 | veri$count != floor(veri$count))) {
    stop("Beklenen sütunları ve negatif olmayan tamsayı hücre sayılarını kontrol edin.")
  }

  bir_tablo <- function(variable) {
    v <- veri[veri$variable == variable, , drop = FALSE]
    analiz <- unique(v$analysis)
    if (length(analiz) != 1L || !(analiz %in% c("ordinal_grade", "main_three_category"))) {
      stop("Analiz türü tanınmadı: ", variable)
    }
    sirali <- analiz == "ordinal_grade"
    duzeyler <- if (sirali) as.character(0:3) else c("absent", "present", "uncertain")
    k <- length(duzeyler)
    i <- match(v$radiologist, duzeyler)
    j <- match(v$ophthalmologist, duzeyler)
    if (nrow(v) != k^2 || anyNA(c(i, j)) || anyDuplicated(data.frame(i, j))) {
      stop("Eksik, yinelenen veya geçersiz okuyucu kategori çifti: ", variable)
    }
    tablo <- matrix(0, k, k, dimnames = list(duzeyler, duzeyler))
    tablo[cbind(i, j)] <- v$count
    n <- sum(tablo)
    if (!n) stop("Geçerli okuyucu çifti yok: ", variable)
    gozlenen <- tablo / n
    satir <- rowSums(gozlenen)
    sutun <- colSums(gozlenen)
    beklenen <- outer(satir, sutun)
    tam <- sum(diag(gozlenen))
    sans_duzelt <- function(gozlenen, sans) {
      if (abs(1 - sans) < 1e-12) return(NA_real_)
      (gozlenen - sans) / (1 - sans)
    }

    if (sirali) {
      agirlik <- 1 - abs(outer(seq_len(k), seq_len(k), "-")) / (k - 1)
      katsayilar <- c(agreement = tam, weighted_kappa = sans_duzelt(
        sum(agirlik * gozlenen), sum(agirlik * beklenen)))
    } else {
      ortalama <- (satir + sutun) / 2
      sans_ac1 <- sum(ortalama * (1 - ortalama)) / (k - 1)
      katsayilar <- c(agreement = tam, kappa = sans_duzelt(tam, sum(diag(beklenen))),
                       ac1 = sans_duzelt(tam, sans_ac1))
    }
    data.frame(variable = variable, paired_eyes = n, metric = names(katsayilar),
               estimate = unname(katsayilar), stringsAsFactors = FALSE)
  }
  sonuc <- do.call(rbind, lapply(unique(veri$variable), bir_tablo))
  rownames(sonuc) <- NULL
  sonuc
}

if (sys.nframe() == 0L) {
  betik <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  kaynak <- file.path(dirname(betik), "hucre_sayilari.csv")
  sonuc <- hesapla_uyum(read.csv(kaynak, stringsAsFactors = FALSE))
  tablo <- reshape(sonuc, idvar = c("variable", "paired_eyes"), timevar = "metric",
                   direction = "wide")
  names(tablo) <- sub("^estimate[.]", "", names(tablo))
  names(tablo)[names(tablo) == "agreement"] <- "tam_uyum_yuzde"
  tablo$tam_uyum_yuzde <- 100 * tablo$tam_uyum_yuzde
  options(width = max(getOption("width"), 125L))
  print(tablo, digits = 6, row.names = FALSE)
}
