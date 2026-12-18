# Görev 5a: bağımsız doğrulama planı (KOŞULMADI, onay bekliyor)

Protokol eki `9c76468`. Aday kümelerden hiçbir sinyal indirilmedi veya okunmadı.

## Aday veri kümeleri

|  | Georgia (G12EC) | Chapman-Shaoxing + Ningbo | SPH (Shandong) | MIMIC-IV-ECG |
| --- | --- | --- | --- | --- |
| Lisans | CC BY 4.0 (Challenge 2021) | CC BY 4.0 | Makale CC BY 4.0; veri lisansı doğrulanamadı | ODbL 1.0 |
| Örnekleme | 500 Hz | 500 Hz | 500 Hz | 500 Hz |
| Süre | 5-10 s | 10 s | 10-60 s (çoğu 10-15 s) | 10 s |
| Açık kayıt | 10344 | 45152 (10247 + 34905) | 25770 | yaklaşık 800000 |
| **LVH kaydı** | **1232** | **647** (15 + 632) | **209** | doğrulanamadı |
| Hasta kimliği | belirtilmiyor | alan yok; 45152 hasta için 45152 kayıt bildiriliyor | var (24666 hasta) | var |
| Cinsiyet | makaleye göre var | var | var | açık dosyalarda bulunamadı |
| Kalite bilgisi | yok | yok; yazarlar gürültü giderme öneriyor | baseline wander cihazda temizlenmiş, kötü kayıtlar çıkarılmış | bant genişliği ve filtre sütunları |

CODE-15% elendi: etiket sütunlarında LVH yok, örnekleme 400 Hz. EchoNext elendi: erişimi kısıtlı, 250 Hz.

**Öneri: Georgia ve Chapman-Shaoxing + Ningbo birlikte, kaynağa göre tabakalı.** Tek başına hiçbiri Cornell eşdeğerliği için yeterli güç vermiyor. SPH küçük, ama referansı baseline wander'dan arındırılmış ve hasta kimliği var; ikincil duyarlılık analizi olarak eklenebilir. MIMIC-IV-ECG, cinsiyet olmadan Cornell için kullanılamaz.

## Önerilen sabit kural

fc (Vanilla L, Vanilla NL, LANL 1 Hz; DeepFilter 2 Hz), FIR, medyan + LP 1 Hz, ağırlıklar ve bütün ayarlar donuk. Dört modelin her biri için ayrı ayrı:

1. **Voltaj:** a = 0.5'te toplam Cornell uyumsuzluğu farkının (x_lp eksi FIR 0.67 Hz) %95 GA üst sınırı 1 puanın altında.
2. **ST:** a = 1.0'da ST vekil hatası klasik yöntemden düşük (Holm, dört model, p < 0.05 ve GA tümüyle 0'ın altında).

Bir model iki koşulu da sağlarsa doğrulanmış sayılır. Genel iddia ancak dört modelin dördü de sağlarsa kurulur.

## Karar vermeniz gereken iki nokta

**1. ST için hangi klasik yöntem?** Seçim kuralı FIR 0.67 Hz'i verdi. 2b ise medyan + LP 1 Hz'in kazancın %82-89'unu eğitimsiz sağladığını gösterdi. FIR'a karşı test neredeyse kesin geçer ve asıl soruyu yanıtlamaz. **Önerim medyan + LP 1 Hz'i ana karşılaştırıcı yapmak,** FIR'ı da yanında raporlamak.

**2. DeepFilter.** fc = 2 Hz donuk kalırsa DeepFilter'ın kuralı geçme olasılığı pratikte sıfır; dolayısıyla "dört model birden" iddiası da baştan başarısız olur. fc'yi değiştirmek PTB-XL testine bakarak ayar yapmak olur. **Önerim fc'yi değiştirmemek,** sonucu model başına vermek ve DeepFilter'ın kalacağını önceden yazmak.

## Güç hesabı

Girdiler PTB-XL LVH kohortundan (1720 EKG), a = 0.5:

| Model | Cornell farkı (puan) | Standart sapma | İki yöntemin ayrıştığı EKG |
| --- | --- | --- | --- |
| Vanilla L | 0.35 | 10.8 | %1.2 |
| Vanilla NL | 0.00 | 9.0 | %0.8 |
| LANL | -0.06 | 8.7 | %0.8 |
| DeepFilter | 2.03 | 17.8 | %3.2 |

Georgia'da hasta kimliği olmadığından örneklem, kayıt/hasta oranına (20678 / 15742 = 1.31) bölündü; bu temkinli bir varsayımdır. Normal yaklaşım kullanıldı.

Cornell eşdeğerliği, PTB-XL'deki fark geçerliyse:

| Model | Georgia | Chapman + Ningbo | İkisi birlikte | SPH |
| --- | --- | --- | --- | --- |
| Vanilla L | %46 | %34 | %67 | %14 |
| Vanilla NL | %92 | %80 | %99 | %36 |
| LANL | %96 | %87 | %100 | %42 |
| DeepFilter | %0 | %0 | %0 | %0 |

Gerçek fark sıfırsa:

| Model | Georgia | Chapman + Ningbo | İkisi birlikte | SPH |
| --- | --- | --- | --- | --- |
| Vanilla L | %81 | %66 | %96 | %27 |
| Vanilla NL | %92 | %80 | %99 | %36 |
| LANL | %94 | %83 | %100 | %38 |
| DeepFilter | %41 | %30 | %61 | %13 |

PTB-XL farkı geçerli ve yeni veride değişkenlik iki katıysa:

| Model | Georgia | Chapman + Ningbo | İkisi birlikte | SPH |
| --- | --- | --- | --- | --- |
| Vanilla L | %26 | %19 | %40 | %9 |
| Vanilla NL | %67 | %51 | %88 | %20 |
| LANL | %75 | %59 | %93 | %24 |
| DeepFilter | %0 | %0 | %0 | %1 |

ST, medyan + LP 1 Hz'e karşı, a = 1.0 (model başına p < 0.0125):

| Model | Georgia | Chapman + Ningbo | İkisi birlikte | SPH |
| --- | --- | --- | --- | --- |
| Vanilla L | %100 | %100 | %100 | %74 |
| Vanilla NL | %100 | %100 | %100 | %100 |
| LANL | %100 | %100 | %100 | %100 |
| DeepFilter | %0 | %0 | %0 | %0 |

Darboğaz voltaj koşulu. İki kaynak birleşince Vanilla NL ve LANL için güç yüksek, Vanilla L için sınırlı. Etiketli LVH sayıları kalite elemesinden önceki sayılardır; elemeden sonra güç düşer.

## Yürütme

- Dahil etme: LVH etiketi (SNOMED 164873001), 500 Hz, tam 10 s, 12 derivasyon, sonlu sinyal, cinsiyet var, en az 3 R tepesi. "High voltage" etiketi (55827005) LVH sayılmaz.
- Kalite elemesi: kalite etiketi olmadığından referansın kendi gezinmesi ölçülür (0.5 Hz altı tepe-tepe / medyan vuru tepe-tepe). Eşik, PTB-XL temiz kohortunun 95. yüzdeliği olarak yeni veri açılmadan dondurulur.
- Gürültü: aynı NSTDB test yarısı, a = 0, 0.5 ve 1.0, kayıt başına sabit tohum.
- İstatistik: 4000 bootstrap, kaynağa göre tabakalı. Georgia'da kimlik olmadığı için kayıt bazlıdır; GA'lar fazla dar olabilir ve bu bir sınırlılık olarak yazılır.
- Protokol ve kod, veri indirilmeden önce commit edilir.

## Süre

2b'de 135850 derivasyon-sinyali 70 dakikada işlendi. Bu plan 1879 EKG x 3 düzey x 10 derivasyon = 56370 sinyal eder: yaklaşık **30 dakika** hesap. İndirme, 12 derivasyon x 5000 örnek x 2 bayttan Georgia için yaklaşık 1.2 GB, Chapman + Ningbo için yaklaşık 5.4 GB'tır; yalnız LVH kayıtlarının başlık ve sinyali seçilerek azaltılabilir. Kodlama, protokol ve rapor dahil toplam yaklaşık 2 saat.

## Kaynaklar

- [Challenge 2021 etiket sayıları](https://github.com/physionetchallenges/evaluation-2021/blob/main/dx_mapping_unscored.csv)
- [PhysioNet Challenge 2021](https://physionet.org/content/challenge-2021/1.0.3/)
- [Chapman-Shaoxing + Ningbo](https://physionet.org/content/ecg-arrhythmia/1.0.0/)
- [Georgia hasta ve kayıt sayıları, Perez Alday 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8015789/)
- [SPH, Liu 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9174207/)
- [MIMIC-IV-ECG](https://physionet.org/content/mimic-iv-ecg/1.0/)
- [CODE-15%](https://zenodo.org/records/4916206)
