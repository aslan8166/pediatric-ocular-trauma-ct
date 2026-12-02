# Birincil sonuç · 4–8 aylık görme keskinliği

Bu klasör 25 Kasım 2026 tarihli tez analizindeki iki doğrusal modeli inceler. OTS her iki modelde de 10 puanlık kötüleşme birimindedir. İkinci modelde BT6 eklenir. Sonuç en iyi düzeltilmiş görme keskinliğidir (logMAR). Yüksek logMAR daha kötü görmeyi gösterir. Gerçek analizde gözü korunmuş, 4–8 ay görmesi, OTS ve BT6 değeri bulunan 42 çocuğun 42 gözü aynı iki modele girdi.

## Gerçek göz verisiyle doğrulama

Açık [göz düzeyindeki veri ve R betiği](../veri/README.md) birincil sonuçları 59 gözün dört analiz alanından yeniden hesaplar. Bu klasördeki tek satırlık toplu veri, aynı değerleri ikinci bir hesaplama yoluyla denetlemeye yarar.

## Toplu veriden doğrulama

Terminalde bu klasöre geçip aşağıdaki komutu çalıştırın. R dışında paket gerekmez.

```sh
Rscript --vanilla check_primary.R
```

| Model | Göz | R² | Çocuk düzeyinde CV MAE (logMAR) | Çocuk düzeyinde CV RMSE (logMAR) |
|---|---:|---:|---:|---:|
| OTS | 42 | 0,6311 | 0,3181 | 0,4691 |
| OTS + BT6 | 42 | 0,7118 | 0,3047 | 0,4270 |

Betik katsayıları ve R²'yi `primary_aggregates.csv` içindeki çapraz çarpımlardan çözer. Düzeltilmiş BT6 katsayısı +0,29196 logMAR/puan olarak elde edilir. MAE ve RMSE, özgün çocuk-dışarıda çapraz doğrulamasında hesaplanan göz hatalarının toplu değerlerinden yeniden elde edilir. Her çapraz doğrulama katının göz düzeyindeki girdilerden yeniden uydurulması ve 10.000 örneklemli çocuk düzeyi bootstrap için kardeş klasördeki [R betiği](../veri/goz_analizi.R) kullanılabilir. Yayımlanan satır sırasının güven aralığına etkisi [veri sözlüğünde](../veri/README.md) açıklanmıştır.

Yetkili araştırmacı, özgün `analysis.csv` ile bu özeti sıfırdan üretebilir. Çıktı yolu yeni bir dosyayı göstermelidir. Betik her çocuğu sırayla dışarıda bırakır ve iki modeli kalan gözler üzerinde yeniden uydurur.

```sh
Rscript --vanilla build_primary_aggregates.R /veri/analysis.csv yeniden_ozet.csv
```

Kaynak arşivde referans dosyaları `03_Ana_R/Selin_R/results/primary_continuous/coefficients.csv` ve `model_performance.csv` konumundadır. Girdi `03_Ana_R/Selin_R/data/analysis.csv`, özgün betik `03_Ana_R/Selin_R/R/00_primary_continuous.R` dosyasıdır.

## Göz düzeyinde sentetik uygulama

```sh
Rscript --vanilla primary_demo.R
```

`synthetic_eyes.csv` dosyasındaki 52 göz, 48 kurgusal çocuğa aittir. Bu veriyi üreten `generate_synthetic.R` yalnızca sabit tohum ve rastgele sayı üretimi kullanır. Örnek dosyayı yeniden üretmek için bu klasörde `Rscript --vanilla generate_synthetic.R` çalıştırılabilir. Bu komut aynı adlı sentetik CSV'yi yazar.

Örnek analiz eksik girdileri ve çıkarılmış gözü ayırır. Tam eşleşen 47 göz için iki modeli yeniden uydurur ve her çocuğun gözlerini birlikte dışarıda bırakarak hata ölçülerini hesaplar. Eşel alt grubunda aynı analizi tekrarlar. Her grupta 10.000 çocuk düzeyi çekilişinden BT6 katsayısının yüzdelik güven aralığını üretir. Yapay örneklemdeki sayılar tez bulgusu olarak yorumlanamaz.

## Veri sözlüğü

| Toplu dosya alanı | Tanım |
|---|---|
| `n` | Eşleşen göz sayısı |
| `sum_w`, `sum_c`, `sum_y` | Sırasıyla w = (100 − ham OTS)/10, c = BT6, y = 4–8 ay logMAR değerlerinin toplamları |
| `sum_ww`, `sum_cc`, `sum_yy` | İlgili değişkenin kareleri toplamı |
| `sum_wc`, `sum_wy`, `sum_cy` | İlgili değişken çiftinin göz bazında çarpımları toplamı |
| `ots_cv_sae`, `ots_ct6_cv_sae` | İlgili modelde çocuğun tüm gözleri eğitim kümesinden çıkarılarak elde edilen mutlak tahmin hatalarının toplamı |
| `ots_cv_sse`, `ots_ct6_cv_sse` | Aynı tahmin hatalarının kareleri toplamı |

| Sentetik dosya alanı | Tanım |
|---|---|
| `patient_id`, `eye_id` | Kurgusal çocuk ve göz anahtarları. Aynı çocuğun iki gözü aynı çocuk anahtarını taşır |
| `removed` | Göz korunmuş (0) veya alınmış (1) |
| `ots_raw` | Ham Oküler Travma Skoru. Boş hücre eksik ölçüm |
| `ct6` | Tezde BT6 adıyla verilen altı alanlı BT bulgu yükü (0–6) |
| `va6_logmar` | 4–8 ayda en iyi düzeltilmiş görme keskinliği, logMAR |
| `va6_type` | Eşel (`chart`) veya sayısallaştırılmış eşel dışı görme (`low_vision`). Boş hücre eksik ölçüm |
