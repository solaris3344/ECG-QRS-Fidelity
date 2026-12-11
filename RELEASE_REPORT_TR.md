# ECG-QRS-Fidelity · Paylaşım ve yeniden üretilebilirlik raporu

Yerel Git deposu main dalında hazırlandı. Dosyalar inceleme için Git indeksine alındı. GitHub bağlantısı hesap düzeyinde doğrulandı. Yetkili sorguda ECG-QRS-Fidelity bulunmadı ve bu çalışmada uzak depo, commit veya push oluşturulmadı. Kamuya açma kararından önce yazarın dağıtım lisansını ve atıf künyesini onaylaması gerekiyor. Bu rapor yerel teslimin parçasıdır ve Git indeksinin dışındadır.

## Paylaşılacak dosyalar

- İngilizce README, kurulum bağımlılıkları, atıf taslağı, lisans durumu, Code Availability taslağı ve çalışma talimatları.
- Nihai makalenin 37 CSV tablo/panel çıktısı, ölçüm ve güven aralığı CSV’leri, kalibrasyon katsayıları, tohumlar, 19 checkpoint için SHA-256 ve taşınabilir arşiv yolları.
- Makaledeki 17 toplulaştırılmış bilimsel grafik, iş akışı şeması, yayıma esas figür kopyaları ve toplulaştırılmış grafik girdileri.
- Tablo ve grafik üretimi, arşivle yeniden çalıştırma, kaynak doğrulama ve indise alınan dosyaların bütünlük denetimi için gerekli kodlar.

## Paket dışında tutulanlar

- Ham ECG, kayıt seviyesinde tahmin ve dalga biçimleri, kişisel bilgiler, PTB-XL hasta/kayıt kimliği listeleri, erişim bilgileri ve parolalar.
- Bireysel ECG çizgileri içeren Şekil 2 ve diğer örnek kayıt görselleri. Şekil 2 için güvenilen yerel arşivden özel yeniden üretim yolu belgelenmiş durumda.
- DeepFilter ve DeScoD-ECG kaynak kopyaları, üçüncü taraf ve çalışmaya özgü ağırlıklar, yerel önbellekler, makale DOCX’leri ve eski/başarısız deney kodları. Arşivdeki destek modülleri yalnızca yerel yeniden çalıştırma sırasında harici bağımlılık olarak kullanılır.
- DeepFilter’ın yukarı akış kaynak kodu MIT lisanslıdır. DeScoD-ECG’nin yukarı akış şartları araştırma amaçlı kullanıma izin verir ve ticari kullanım hakkı vermez. Araştırma paketinin kendi dağıtım lisansı seçimi yazar onayına bırakıldı.

## Doğrulanan kapsam

- Yeni eğitim veya çıkarım yapılmadan, Python 3.13.13 ortamında üç test geçti. Tablo 4, 5, 8 ve Tablo 9’un üç paneli tam hassasiyetli toplu sonuçlardan yeniden oluşturuldu ve Word çıkışıyla hücre düzeyinde eşleşti. Kalan 31 CSV, dondurulmuş nihai tablo/panel kopyasıdır.
- Çalıştırıcı 17 toplulaştırılmış grafiği PNG, TIFF ve PDF olarak yeniden çizdi. Şekil 1 hazır şemadan kopyalandı. Tarihsel figürlerde biçim küçük farklılıklar gösterebilir. Toplam uyuşmazlıkta ters filtre için 37/48 ve 35/48 sayımları toplu geçiş verilerinden tekrar doğrulandı.
- Güvenilen yerel arşivle bağımlılık ve import kontrolü geçti. Ham sinyalden uçtan uca tekrar bu teslimde çalıştırılmadı. Tam tekrar, çalışma checkpoint’lerini, arşivlenmiş tahmin ve ölçüm önbelleklerini ve özgün hasta/kayıt seçimlerini gerektirir. Bu dosyalar hazırlanan GitHub paketinde yer almaz.
- Yayım adayında sistem yolu, yaygın token ve özel anahtar biçimleri, hasta kimliği sütunları ve izin verilen dosya türleri tarandı. Dosya listesi ve sağlama değerleri manifests/release_sha256.json dosyasındadır.

İngilizce Code Availability metni CODE_AVAILABILITY.md dosyasında. Doğrulanmış bir GitHub depo adresi oluştuğunda metne eklenebilir.
