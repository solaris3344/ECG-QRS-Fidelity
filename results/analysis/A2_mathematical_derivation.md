# QRS hata enerjisinin ayrıştırılması

Her anlamlı QRS penceresinde, temiz x ve işlenmiş x̂ vektörlerinden kendi izoelektrik düzeyleri çıkarılır. Hesap, ||x||² > 0 olan pencereleri kullanır. Projeksiyon katsayısı k = ⟨x,x̂⟩/||x||², artık ise r⊥ = x̂ − kx olarak tanımlanır.

⟨x,r⊥⟩ = ⟨x,x̂⟩ − k||x||² = 0. x̂ − x = (k − 1)x + r⊥ olduğundan çapraz terim sıfırdır:

**||x̂ − x||²/||x||² = (k − 1)² + ||r⊥||²/||x||².**

Birinci terim ölçekleme hata enerjisidir. İkinci terim, ortogonal artık hata enerjisidir. Faz kayması, biçim değişikliği ve artık gürültü bu artıkta birlikte bulunabilir.

Ayrıştırma ayrı ayrı her model seed’i ve her eşleşmiş vuruş üzerinde uygulanır. Karşılaştırmada aynı vuruş için seed hata enerjileri önce ortalanır. Toplam genlik payı, ortalama genlik enerjisinin ortalama toplam enerjiye oranıdır. Ortalama dalga biçiminin ayrıştırılması ve vuruş başına oranların ortalaması farklı estimand’lardır. Toplam hata sıfır olduğunda oran tanımsızdır.

## Parseval bağlantısı

Aynı reel x ve x̂ vektörlerinin aynı iki taraflı DFT’siyle k = Σ Re(X̂X*) / Σ|X|². H_b = X̂/X, X ≠ 0 olan frekanslarda tanımlandığında, k = Σ w Re(H_b) ve w = |X|²/Σ|X|² elde edilir. Sıfır temiz güçte çapraz terim sıfırdır. Birden çok vuruş birleştirildiğinde özdeşlik temiz enerjiyle ağırlıklı projeksiyona aittir. Özdeşlik tekrar ortalaması ve medyan k’yı genel olarak vermez.

Çalışmanın frekans kestirimi R çevresindeki demean+Hann pencerelerini, k ise QRS sınırları ve izoelektrik çıkarımını kullanır. Bu iki sayı farklı işlem zincirlerinden gelir. H, veri, pencere ve gürültü koşullarına bağlı bir çapraz spektral kestirimdir. G, karekök alınmış güç oranıdır ve genlik ölçeğindedir. Cauchy–Schwarz, aynı örneklerde |H| ≤ G verir.

Pencere 52 örnektir (R−22 ile R+29, iki uç dahil). 360 Hz’de örnek desteği yaklaşık 144 ms ve doğal frekans aralığı 6,92 Hz’dir. Hann ana lobu komşu bileşenlerin ayrımını daha da sınırlar. 512 noktalı FFT’nin 0,703 Hz ızgarası örnekleme yoğunluğudur. 5–25 Hz ve 7–25 Hz aynı koşullar altında ayrı raporlanır.
