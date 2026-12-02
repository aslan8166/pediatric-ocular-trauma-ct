# Gerçek tez verisi ve yeniden analiz

`goz_analizi.csv` dosyasında 58 çocuğun 59 gözü yer alır. Her satır bir gözdür. Kayıtlar rastgele sıralanmıştır. Dosya yalnızca birincil model ve belirtilen ikincil sonuçlar için kullanılan dört sayısal alanı içerir. Aynı çocuğun gözlerini bağlayacak bir kimlik alanı yayımlanmamıştır.

| Alan | Anlam | Değeri bulunan göz |
|---|---|---:|
| `ots_raw` | Başvuru sırasındaki ham Oküler Travma Skoru. Yüksek değer daha iyi prognozu gösterir. | 44 |
| `bt6` | Başlangıç BT'sinde altı alanda hesaplanan bulgu yükü. Teorik aralık 0–6. | 55 |
| `erken_logmar` | Travma sonrası 4–8 ayda en iyi düzeltilmiş görme keskinliği, logMAR. Yüksek değer daha kötü görmeyi gösterir. | 58 |
| `temel_ikincil` | Erken görme keskinliği ondalık ≤0,1 veya gözün alınması durumunda 1, diğer durumlarda 0. | 59 |

Boş alan ölçümün eksik olduğunu, sayısal 0 ise gözlenen sıfırı gösterir. Bir gözün alınması nedeniyle 4–8 ay logMAR değeri boştur. Bu göz ikili sonuçta olay olarak sayılır.

## Tek komutla çalıştırma

Bu klasörden R'nin standart kurulumunda çalıştırın.

```sh
Rscript --vanilla goz_analizi.R
```

Betik önce sayısal OTS, BT6 ve logMAR verisi eşleşen 42 gözde OTS ile OTS + BT6 doğrusal modellerini yeniden uydurur. Her iki modelde OTS, 10 puanlık kötüleşme başına kullanılır. Özgün kayıtta bu 42 gözün her biri farklı bir çocuğa aittir. Bu nedenle her seferinde bir gözü ayırmak, bu analizde bir çocuğu ayırmakla aynı katları oluşturur. Bu eşdeğerlik tüm kohort için geçerli değildir.

| Göz düzeyinden yeniden hesaplanan ölçü | Sonuç |
|---|---:|
| Düzeltilmiş BT6 katsayısı, logMAR/puan | +0,291958 |
| Çocuk dışarıda çapraz doğrulama MAE, OTS → OTS + BT6 | 0,318069 → 0,304668 |
| Çocuk dışarıda çapraz doğrulama RMSE, OTS → OTS + BT6 | 0,469115 → 0,426978 |
| BT6 ile 4–8 ay logMAR arasındaki Spearman ρ, 55 göz | 0,588996 |
| Temel ikincil sonuç, BT6 0–1 | 3/45 (%6,7) |
| Temel ikincil sonuç, BT6 ≥2 | 7/10 (%70,0) |

Betik regresyon katsayısı için sabit tohumla 10.000 çocuk düzeyinde bootstrap çekilişi yapar. Kamuya sunulan sıralamada %95 yüzdelik güven aralığı −0,0087 ile 0,4811, tez arşivindeki sıralamada −0,0132 ile 0,4769'dur. Sıra değişikliği sabit tohumun seçtiği göz bileşimlerini değiştirir. Nokta tahminleri, her çocuğun bir kez dışarıda bırakıldığı çapraz doğrulama ve ikili sonuç sayımları değişmez. Spearman analizine iki gözüyle katkı veren bir çocuk bulunduğu için bu dosyayla göz düzeyinde yalnızca korelasyon katsayısı yeniden hesaplanır.

Kaynak sürüm 25 Kasım 2026 tarihli nihai R arşividir. CSV'deki dört sütunun 59 satırlık değerleri kaynak veriyle, birincil analiz ve Spearman katsayısı kayıtlı R sonuçlarıyla doğrulanmıştır. Betik çalıştığında bu karşılaştırmaları örneklem, nokta tahminleri ve olay sayıları için tekrar yapar.
