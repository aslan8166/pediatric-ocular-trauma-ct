# Tezde kullanılan R kodları

25 Kasım 2026 tarihli nihai analiz paketindeki 37 R betiğinin 29'u özgün dosyayla bayt düzeyinde aynıdır. Sekizinde olguya özgü kontroller veya cerrahi sınıflandırma girdileri düzenlenmiştir. Her betiğin özgün arşiv yolu, SHA-256 özeti ve yayımlanan sürümün durumu [kaynak dizininde](kaynak_dizini.csv) yer alır. [Değişken sözlüğü](degisken_sozlugu.csv) 281 çalışma değişkenini tanımlar.

## Birincil analizi çalıştırma

Açık göz düzeyi veri seti ve onunla çalışan R betiği ana paketin [veri klasöründedir](../veri/). Bu klasördeki özgün `R/00_primary_continuous.R` ise dosya bütünlüğü denetimiyle arşivdeki *analysis.csv* dosyasının birebir aynısını kabul eder. Bu giriş dosyasına yetkili erişimi olanlar, çalışma dizinini `tez-kodlari` olarak seçerek temel R ile çalıştırabilir.

```sh
Rscript --vanilla R/00_primary_continuous.R data/analysis.csv results/primary_continuous
```

Betik, 4–8. ayda sayısal görmesi, OTS ve BT6 puanı bulunan ve gözü korunmuş 42 çocukta iki doğrusal modeli karşılaştırır. Çıktılar katsayıları, her seferinde bir çocuk dışarıda bırakılarak hesaplanan tahmin hatalarını, BT6 katsayısının bootstrap güven aralığını ve yalnız eşel ile ölçülmüş görmeleri içeren duyarlılık analizini kapsar.

## Diğer betikler

| Konu | Betik veya klasör | Başlıca ek girdi |
| --- | --- | --- |
| Birleşik kötü görsel sonuç için Firth modelleri | `R/02_models.R` | Özgün analiz tablosu |
| BT6/BT8 ilişkileri, duyarlılık ve görme bantları | `R/01_descriptive_secondary.R`, `R/04_sensitivity.R`, `R/05_CT8_continuous.R`, `R/07_acuity_bands.R` | Özgün analiz tablosu ve bağımlı adımların çıktıları |
| BT okuyucuları arası uyum | `R/03_agreement.R`, `R/03b_agreement_validation.R` | Bağımsız okuyucu değerlendirmeleri |
| Nicel BT ölçümleri, açık glob ve ilk yıl sonuçları | `R/quantitative_CT.R`, `R/open_globe_year_one.R`, `R/findings_by_globe.R` | İlgili ayrıntılı ölçümler ve klinik kayıt alanları |
| Cerrahi ve kayıt doğrulama | `R/surgery.R`, `R/06_verify_surgery.R` | Cerrahi Excel dosyaları ve araştırmacı karar kayıtları |
| Ek analizler, şekiller ve model kontrolleri | `supplementary/`, `04_Ek_R/`, `05_Tez_Sekilleri/`, `validation/` | Betik başındaki kullanım satırlarında belirtilen girdiler |

Tam iş akışını çalıştırmak için, arşivde yer alan `data/` girdilerinin ve `supplementary/late_interocular_va/inputs/` klasörünün yetkili bir kopyası gerekir. Cerrahi çalıştırması için özgün paketin `results/surgery/` dizinindeki `coding_adjudication.csv`, `confirmed_operations.csv`, `followup_source_to_analysis.csv` ve `confirmations.csv` karar dosyalarını çalışma kopyasının `data/surgery_review/` klasörüne yerleştirin. Tam iş akışının bazı çıktıları olgu düzeyindedir. Bu komutları erişim kontrollü bir çalışma dizininde kullanın.

```r
install.packages(c("logistf", "mice", "irrCAC", "irr", "readxl", "pROC", "jsonlite"))
```

```sh
Rscript --vanilla R/run_all.R .
Rscript --vanilla 04_Ek_R/ekleri_calistir.R . ek_ciktilar
```

Arşivlenen ana analizlerin R sürümü 4.3.3, bazı tamamlayıcı analizlerin sürümü 4.5.0'dır. Kayıtlı doğrudan bağımlılıklar logistf 1.26.1, mice 3.16.0, irrCAC 1.4, irr 0.85 ve readxl 1.4.3'tür. pROC ve jsonlite doğrulama adımlarında kullanılmıştır. Bu iki paketin sürümleri arşivde belirtilmemiştir.

## Paylaşım için uyarlamalar ve doğrulama

- Nicel BT, vitreus hemorajisi, görme ve cerrahi doğrulama betiklerinde belirli gözleri koduyla seçen kontroller çıkarılmış veya veriden türetilen kontrollerle değiştirilmiştir. Eş gözün referans olamayacağı bilateral yaralanmalar aynı çocuk anahtarını paylaşan gözlerden belirlenir. Eksik BT6 için sınırlar girdideki alt ve üst sınır alanlarından okunur.
- Cerrahi betiği, araştırmacının olguya özgü kodlama ve zamanlama kararlarını ayrı girdi dosyalarından okur. Göz ve işlem sırası eşleşmelerini kontrol eder. Sınıflandırmayı ve cerrahi sonuçları çalışma dosyasından hesaplar.
- 37 betiğin tamamı R 4.5.0 ile sözdizimi kontrolünden geçmiştir. Cerrahi betiği ve kayıt doğrulama betiğinin ürettiği 26 CSV, yetkili çalışma kopyasında nihai arşivle hücre hücre karşılaştırılmıştır. Tüm değerler eşleşmiştir.
- Betimsel ikincil analiz ve nicel BT ölçüm modülü de özgün girdiyle çalıştırılmıştır. Oluşan 20 CSV tablo arşiv değerleriyle karşılaştırılmıştır. Metin alanları aynıdır. Sayısal karşılaştırmada mutlak ve göreli tolerans `1e-10` kullanılmıştır.
