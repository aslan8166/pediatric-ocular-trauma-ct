# BT okuyucuları arasındaki uyum

Radyoloğun ve göz hastalıkları uzmanının aynı gözü birbirinden bağımsız değerlendirdiği 20 değişken için nokta tahminleri hesaplanır. Veri birimi her bulguda iki okuyucunun verdiği belirli bir yanıt çifti için toplam göz sayısıdır. Bir gözü farklı bulgular arasında izlemeye yarayan anahtar bulunmaz.

Paketin ana klasöründe çalıştırın.

```sh
Rscript --vanilla okuyucu/uyum.R
Rscript --vanilla okuyucu/dogrula.R
```

İlk komut her bulgu için eşleşen göz sayısını, yüzde tam uyumu ve ilgili uyum katsayılarını gösterir. İkincisi özgün tez arşivindeki değerleri denetler. Her iki komut için standart R kurulumu yeterlidir. R konsolunda `source("okuyucu/uyum.R", encoding = "UTF-8")` ile işlevi yükleyip `hesapla_uyum(read.csv("okuyucu/hucre_sayilari.csv"))` çağrısıyla uzun biçimli sonuç tablosunu alabilirsiniz.

| Dosya | İçerik |
|---|---|
| `hucre_sayilari.csv` | 187 hücre. `variable` bulgu kodu, `analysis` değerlendirme türü, `radiologist` radyolog kategorisi, `ophthalmologist` göz hastalıkları uzmanının kategorisi, `count` bu iki yanıtı taşıyan göz sayısıdır. Sıfır gözlü kategori çiftleri de tabloda yer alır. |
| `arsiv_nokta_tahminleri.csv` | Kaynak arşivden alınan 59 referans satırı. `bulgu` alanı Türkçe addır. `paired_eyes` iki okuyucu için uygun göz sayısını, `excluded_eyes` toplam 59 gözden dışlananları gösterir. `estimate` alanında `agreement` ölçüsü 0–1 oranıdır. |
| `uyum.R` | Çapraz tablo hücrelerinden sonuçları yeniden hesaplar. |
| `dogrula.R` | Değişkenleri, hücre sayılarını, eşleşen ve dışlanan göz sayılarının tutarlılığını ve bütün referans tahminlerini doğrular. |

### Kategoriler ve ölçüler

**19 nominal bulgu.** Her birinde 3 × 3 tablo kullanılır. Sabit kategoriler `absent` (yok), `present` (var) ve `uncertain` (okuyucunun açıkça belirsiz/değerlendirilemedi olarak işaretlediği bulgu) şeklindedir. Bir okuyucunun yanıt alanı boşsa o bulgu için çift dışlanır. Açıkça belirtilen belirsizlik, ana analizde üçüncü kategori olarak yer alır. Bulguya göre 56–59 göz çifti uygundur. Tam uyum, iki yanıtın aynı olduğu hücrelerin toplamının eşleşen göz sayısına bölümüdür. Cohen κ için tesadüfi uyum, okuyucuların kategori oranlarının çarpımlarının toplamıdır. Gwet AC1 hesabında her kategori için iki okuyucunun oranlarının ortalaması π alınır. Beklenen tesadüfi uyum, π × (1 − π) değerleri toplamının 2'ye bölümüdür. Her iki katsayı da (gözlenen uyum − tesadüfi uyum) / (1 − tesadüfi uyum) ile hesaplanır.

**Vitreus içi hemoraji derecesi.** Yirminci değişken sıralıdır. Her iki okuyucunun 0, 1, 2 veya 3 olarak derece verdiği 52 göz alınmıştır. Derecesi eksik, belirsiz veya yalnızca “pozitif” olarak belirtilen değerlendirmeler dışlanmıştır. Tam uyum %100 ve doğrusal ağırlıklı Cohen κ = 1,00 bulunur. Ağırlık, dereceler arasındaki mutlak farkın üçe bölümünün birden çıkarılmasıyla elde edilir. Bu değişkende Gwet AC1 hesaplanmamıştır.

### Arşiv karşılaştırması

Kaynak, `Selin_Tez_Final_R_Tam_Paket.zip` içinde `03_Ana_R/Selin_R/results/agreement/` altındaki `agreement_contingency_tables.csv`, `agreement_estimates.csv` ve yöntem notudur. Kaynak analiz R 4.3.3 ile yürütülmüştür. Bağımsız hesap R 4.5.0 ile yürütülmüş ve 58 tanımlı tahminde en büyük mutlak fark 1,89 × 10⁻¹⁵ bulunmuştur. Kalan katsayı optik kanal tutulumuna ait Cohen κ’dır. İki okuyucu bütün uygun gözlere “yok” verdiği için hem gözlenen hem tesadüfi uyum 1’dir ve κ’nın paydası sıfırdır. İki hesap da bunu tanımsız olarak kaydeder. Bu bulgunun Gwet AC1 değeri 1’dir.

Tezdeki %95 güven aralıkları çocuk düzeyinde 5.000 bootstrap örneklemesine dayanır ve aynı çocuğun uygun iki gözünü birlikte tutar. Bu toplu tablolarda çocuk bağlantısı bulunmadığından betik yalnızca nokta tahminlerini yeniden üretir.
