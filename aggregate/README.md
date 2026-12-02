# Tezdeki toplu göz sayılarıyla yeniden hesaplama

`Rscript --vanilla aggregate/analyze.R` komutunu paket kökünden çalıştırın. R konsolunda `aggregate` klasörüne geçip `source("analyze.R", encoding = "UTF-8")` komutunu da kullanabilirsiniz. Standart R kurulumu yeterlidir. Konsola basılan sonuçların yuvarlanmamış değerleri `analytic_results` içinde bulunur.

## BT6 ve temel ikincil sonuç

`bt6_risk_counts.csv` dosyasında her satır bir BT6 puan grubudur. `bt6_group` alanında 0–1 puan “0-1”, ≥2 puan “2+” olarak kodlanır. `events` ve `nonevents` alanları temel ikincil sonucun geliştiği ve gelişmediği göz sayılarını verir. Payda bu iki alanın toplamıdır.

Temel ikincil sonuç, travmadan 4–8 ay sonra en iyi düzeltilmiş görme keskinliğinin (EİDGK) ondalık olarak ≤0,1 olması veya ilk altı ayda enükleasyon/evisserasyon yapılmasıdır. Bu tablo BT6 puanı hesaplanabilen 55 gözü içerir. Tam kohort 59 gözdür. Tezde bu iki BT6 grubu tanımlayıcı olarak sunulmuştur. Betik ayrıca yüzdeleri, iki yönlü %95 Wilson güven aralıklarını ve keşif amaçlı iki yönlü Fisher kesin testini hesaplar. Bu göz düzeyindeki yöntemler aynı çocuğa ait iki göz arasındaki olası bağımlılığı hesaba katmaz.

## Erken dönem görme dağılımı

`va_band_counts.csv` dosyasında her satır bir grup ve EİDGK düzeyine karşılık gelir.

| Alan | Anlamı |
|---|---|
| `group` | `all_retained` korunmuş 58 göz, `matched_ots_bt6` OTS ve BT6 birlikte değerlendirilebilen 42 korunmuş göz, `open_retained` 27 korunmuş açık glob, `closed_retained` 31 korunmuş kapalı glob. |
| `band` | `low` ondalık EİDGK ≤0,1 (eşel dışı parmak sayma veya daha kötü görme dahil), `middle` >0,1 ve <0,5, `high` ≥0,5. |
| `eyes` | İlgili düzeydeki göz sayısı. |
| `total` | Aynı grupta görme sonucu bulunan korunmuş göz sayısı. Üç düzeyin her birinde aynı grup paydası kullanılır. |

Alt gruplar birbiriyle örtüşür. Açık ve kapalı glob gruplarının toplamı korunan tüm gözleri verir. OTS ve BT6 birlikte değerlendirilebilen grup da bu 58 gözün içindedir. Alınan bir açık glob gözü görme dağılımı dışında kalır ve tam kohortta temel ikincil sonuç için olay olarak sayılır. Tezin birincil analizi, 42 korunmuş gözde sürekli 4–8 aylık logMAR için OTS ile OTS + BT6 modellerinin karşılaştırılmasıdır.

## Kaynak ve doğrulama

Veriler, 25 Kasım 2026 tarihli `Selin_Tez_Final_R_Tam_Paket.zip` arşivindeki `03_Ana_R/Selin_R/results/models/ct6_outcome_counts.csv` ve `03_Ana_R/Selin_R/results/acuity_bands/six_month_bcva_bands.csv` toplu tablolarından alınmıştır. İlk dosyadaki puan düzeyleri iki grupta toplanmıştır. İkinci dosyada grup ve düzey adları yukarıdaki sözlükteki karşılıklarına çevrilmiştir. Arşivdeki 12 görme dağılımının yüzdeleri ve %95 güven sınırlarıyla sayısal eşleşme kontrol edilmiştir.

İndirilen verileri denetlemek için `aggregate` klasöründe `Rscript --vanilla verify.R` çalıştırın. Sayımlar düzenlenirse `analyze.R` sonuçları yeni sayımlarla üretir. `verify.R` özgün tez değerleriyle farkları hata olarak bildirir.
