# ECG-QRS-Fidelity · Paylaşım ve yeniden üretilebilirlik raporu

Herkese açık depo [GitHub’da](https://github.com/solaris3344/ECG-QRS-Fidelity). Çalışmaya ait kod MIT lisansıyla dağıtılır. Toplu araştırma çıktıları kod lisansının kapsamı dışında kalır. DeepFilter ve DeScoD-ECG uygulamaları kendi lisanslarına tabidir ve bu depoda yer almaz.

## Depo kapsamı

- İngilizce README, kurulum bağımlılıkları, yazılım atıf kaydı, MIT lisansı ve Code Availability metni.
- Nihai makaleye ait 37 tablo/panel CSV’si, toplu analiz çıktıları, dondurulmuş filtre katsayıları ve 19 checkpoint’in SHA-256 kaydı.
- 17 toplu bilimsel grafik ve bunların yeniden çizim kodu. Şekil 1’in iş akışı şeması protokol adımlarından kodla çizilir.
- Ham ECG, tekil tahminler, hasta ve kayıt listeleri, model ağırlıkları, parolalar ve yerel önbellekler paylaşım paketi dışındadır. Şekil 2 bireysel ECG çizimleri içerdiği için yalnızca yerel arşivden yeniden üretilebilir.

## Doğrulama

Tablo 4, 5, 8 ve Tablo 9’un üç paneli toplu kaynaklardan yeniden oluşturuldu ve nihai makaleyle hücre düzeyinde eşleşti. Otuz bir tablo/panel nihai CSV kopyası olarak korundu. Üç test geçti ve 17 toplu grafik ile iş akışı şeması yeniden üretildi. Ham sinyalden tam tekrar için özgün çalışma arşivi ve eşleşen checkpoint’ler gerekir.

Yayımlama denetiminden sonra manifestte yalnızca veri bölmelerinin toplamları tutuldu. Tablo 4 için yayımlanan hasta-kümeli özet 15 toplu satırla sınırlandırıldı. Makale, kaynak analiz dosyaları ve sayısal bulgular korundu.

Makalenin tam yazar listesi gönderim belgelerinde teyit edilene kadar CITATION.cff yalnızca yazılımın atıf bilgilerini kaydeder.
