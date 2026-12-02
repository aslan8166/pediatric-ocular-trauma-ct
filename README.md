# Pediatrik oküler travma · açık veri ve R analizi

**Sürüm 1.0 · 2 Aralık 2026.** Bu paket 25 Kasım 2026 tarihli nihai tez analizini temel alır. Araştırma sorusu, travma sonrası ilk BT'deki bulgu yükünün 4–8. ayda ölçülen görme keskinliğini öngörmede Oküler Travma Skoru'na (OTS) ne eklediğidir.

**[Çalışma ortamını aç](https://pediatrik-okuler-travma-analiz.aslan81.chatgpt.site)**. Gerçek göz verisini indirmek, R kodunu düzenlemek veya sonuçları yeniden hesaplamak için tarayıcıdaki analiz ekranını kullanabilirsiniz.

## Bilgisayarda yeniden çalıştırma

ZIP dosyasını açın. R kurulu bir bilgisayarda, bu dosyanın bulunduğu dizinde aşağıdaki komutu çalıştırın. Açık analizlerin tamamı standart R ile çalışır. İnternet bağlantısı ve ek paket kurulumu gerekmez.

```sh
Rscript --vanilla dogrula.R
```

Komut gerçek göz verisindeki modelleri kurar, tahmin hatalarını ve olay oranlarını hesaplar, toplu görme tablolarını ve okuyucular arası uyumu arşiv sonuçlarıyla karşılaştırır. Bir kontrol başarısız olursa komut hata koduyla sonlanır. İndirilen arşivdeki her dosyanın SHA-256 özeti `SHA256SUMS.txt` içindedir.

## Dosyalar ve doğrulanabilen sonuçlar

| Dosya veya dizin | İçerik | Yeniden hesaplanabilen sonuç |
|---|---|---|
| [Göz verisi](veri/goz_analizi.csv) · [R kodu](veri/goz_analizi.R) · [sözlük](veri/README.md) | Gerçek 59 göz. Ham OTS, BT6, 4–8 ay logMAR ve temel ikincil sonuç | Birincil OTS ve OTS + BT6 modelleri, çocuk dışarıda çapraz doğrulama, bootstrap, BT6–görme korelasyonu ve BT6 grubuna göre olay sayısı |
| [Görme ve BT6 sayımları](aggregate/README.md) | BT6 grubu ve görme bandı bazında sayımlar | Oranlar, %95 Wilson aralıkları ve ek olarak iki yönlü Fisher kesin testi |
| [Okuyucu uyumu](okuyucu/README.md) | Bağımsız iki okuyucunun her bulgu için çapraz tablosu | 19 BT bulgusunda yüzde uyum, kappa ve AC1. Vitreus hemorajisi derecesinde yüzde tam uyum ve ağırlıklı kappa |
| [Model özeti ve sentetik örnek](model/README.md) | Gerçek kohorta ait toplamlar ve açıkça etiketlenmiş ayrı bir yapay veri dosyası | Toplu girdilerden bağımsız katsayı ve hata ölçüsü kontrolü. Kurgusal çocuklarda iki gözün birlikte dışarıda bırakılması örneği |
| [Tezde kullanılan betikler](tez-kodlari/README.md) | Nihai arşivden 37 R betiği, kaynak dizini ve özgün değişken sözlüğü | Özgün yöntem, ek analiz ve doğrulama kodlarının incelenmesi. Bazı ikincil betikler ayrıntılı klinik girdiler gerektirir |

## Örneklem ve veri paylaşım kapsamı

Çalışmada 58 çocuğun 59 gözü vardır. Birincil karşılaştırma için aynı 42 çocuğun 42 korunmuş gözünde hem OTS hem BT6 hem de 4–8 ay logMAR mevcuttur. Her çapraz doğrulama adımında bir çocuk dışarıda bırakılarak iki model kalan 41 çocukla yeniden kurulur. BT6 ile görme korelasyonu 55 göz üzerinden hesaplanır. Temel ikincil sonuç ondalık görmenin ≤0,1 olması veya ilk altı ayda gözün alınmasıdır. Birincil sonucun paydası ve ikincil sonucun paydası farklıdır.

Göz düzeyindeki açık CSV yalnızca bu dört analiz değişkenini içerir. Özgün göz ve çocuk kodları, kayıt sırası, demografik bilgiler, tarihler, görüntüler ve bireysel cerrahi ayrıntılar paylaşım kapsamı dışındadır. Satırlar karıştırılmıştır. Özgün sıraya dayalı sabit-tohum bootstrap örneklemleri bu nedenle değişir. Nokta tahminleri ve çapraz doğrulama hataları arşiv değerleriyle eşleşir. Okuyucu verilerinde her bulgunun bağımsız çapraz tablosu yayımlanmıştır.

## Yazılım lisansı ve atıf

Bu paketteki araştırma kodu MIT lisansıyla paylaşılır. Lisans metni [LICENSE](LICENSE) dosyasındadır ve yazılımı kapsar. Çalışmaya atıf verirken tez künyesine ek olarak bu paketin adını, sürümünü ve erişim adresini belirtin.

*Pediatrik oküler travma · Açık veri ve R analizi*, sürüm 1.0, 2 Aralık 2026. https://pediatrik-okuler-travma-analiz.aslan81.chatgpt.site
