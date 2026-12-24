# Sunum Planı ve Konuşma Notları

**Konu:** Comparative DNA and Protein Sequence Alignment Using Dot Plot Matrices and Dynamic Programming Algorithms (Needleman–Wunsch & Smith–Waterman) in Python

**Süre:** kişi başı 5 dakika, demo dahil. Toplam 10 dakika, ardından 5 dakika soru-cevap. Ders kuralı canlı demo dahil **en az 10 dakika** istiyor; acele edip kısaltmayın.

| Kim | Slayt | İçerik | Süre |
|---|---|---|---|
| Baran | 1–5 | Giriş, veri, mesafeler, dot plot, indel | 3:20 |
| Baran | 6 | Canlı demo: mesafe ve dot plot | 1:40 |
| Mustafa | 7–11 | NW / SW, sonuçlar, kendi kodumuz, ayarlar, homoloji | 3:15 |
| Mustafa | 12 | Canlı demo: NW ve SW | 1:25 |
| Mustafa | 13 | Sonuç ve teşekkür | 0:20 |
| — | 14 | Kaynaklar (anlatılmaz, soru-cevapta açık kalabilir) | — |

Slaytlar: `SOX2_Sunum.pdf` / `SOX2_Sunum.pptx` (aynı notlar PowerPoint'in not bölümünde de var). İngilizcesi: `SOX2_Slides_EN.pdf` / `.pptx` ve `speaker_notes_EN.md`. Sayıların hepsi `outputs/A_baran/A_summary.txt` ve `outputs/B_mustafa/B_summary.txt` dosyalarından alındı.

## Sunumdan önce (demo hazırlığı)

1. Proje klasöründe arayüzü başlatın ve tarayıcıyı açık bırakın:
   ```powershell
   .\.venv\Scripts\python.exe -m streamlit run app.py
   ```
2. Tarayıcıda `http://localhost:8501` açılır. Yazılar küçük kalırsa `Ctrl` ve `+` ile büyütün.
3. Demo adımlarını bir kez baştan sona deneyin, sonra sayfayı yenileyin (`F5`); ayarlar başa döner.
4. Slaytlar ve tarayıcı aynı anda açık olsun, aralarında `Alt+Tab` ile geçin.
5. Arayüz açılmazsa: 6. ve 12. slaytlarda beklenen sonuçlar yazıyor, oradan anlatın. Terminal yedeği: `python demo.py dotplot --type protein -w 5 -t 3` ve `python demo.py align --pair sox2-sry --mode local`.

---

## BÖLÜM A — BARAN (5:00)

### Slayt 1 — Başlık (0:20)

**Konuşma notu (Baran):**
> Merhaba, biz Baran ve Mustafa. Aynı geni farklı türlerde karşılaştırdık ve bunu iki yolla yaptık: grafiksel olarak dot plot ile, sayısal olarak dinamik programlama ile. Ben veriyi, mesafeleri ve dot plot'u anlatacağım; Mustafa hizalama algoritmalarını anlatacak.

### Slayt 2 — Veri seti (0:40)

**Konuşma notu (Baran):**
> Genimiz SOX2. Kök hücrelerde ve sinir sistemi gelişiminde önemli bir transkripsiyon faktörü. DNA'ya HMG-box adlı bir domain ile bağlanıyor. Sorumuz şu: bu gen insan, fare ve zebra balığında ne kadar benzer ve hangi bölgesi korunmuş? Proteinleri UniProt'tan, DNA'yı NCBI'dan aldık. DNA'da sadece proteini kodlayan bölgeyi, yani CDS'yi kullandık; böylece DNA ve protein aynı bölgeyi temsil ediyor. SRY ise kontrolümüz: SOX2 ile sadece HMG-box'ı paylaşıyor.

### Slayt 3 — Mesafe ölçüleri (0:50)

**Konuşma notu (Baran):**
> İki dizinin farkını iki ölçüyle hesapladık. Hamming aynı sıradaki harfleri karşılaştırır; ekleme ve silmeyi göremez. Levenshtein ise bir diziyi diğerine çevirmek için gereken en az ekleme, silme ve değiştirme sayısıdır ve dinamik programlamayla bulunur. Sonuç çok çarpıcı: insan ve fare proteininde Hamming yüzde 84 buçuk fark gösteriyor, Levenshtein sadece yüzde 3,8, yani 12 işlem. Çünkü farede başa yakın 2 amino asitlik bir ekleme var. Ondan sonra her şey kayıyor ve Hamming kayan harfleri farklı sayıyor. Yani akraba dizilerde eklemeyi tanıyan bir ölçü şart.

### Slayt 4 — Dot plot (0:50)

**Konuşma notu (Baran):**
> Dot plot'ta bir diziyi satıra, diğerini sütuna yazıp eşleşen yerlere nokta koyuyoruz. DNA'da sadece 4 harf olduğu için en soldaki ham grafikte hücrelerin yaklaşık yüzde 28'i dolu; çoğu şans eseri. Çözüm kayan pencere: tek harfe değil, W uzunluğunda bir parçaya bakıyoruz ve en az T eşleşme varsa nokta koyuyoruz. Pencere 7 olunca yoğunluk yüzde 0,1'e iniyor. Geriye ana köşegen, yani gerçek benzerlik kalıyor. Köşegenin baştan sona uzanması da iki genin tüm boyunca akraba olduğunu gösteriyor.

### Slayt 5 — İndel tespiti (0:40)

**Konuşma notu (Baran):**
> Burada insan ve fare proteininin başına yakınlaştık. 19. amino asit civarında köşegen iki birim kayıyor. Bu, az önceki 2 amino asitlik eklemenin ta kendisi. DNA'da aynı yerde 6 nükleotidlik kayma var; 6, 3'ün katı olduğu için okuma çerçevesi bozulmuyor. HMG-box'ta ise köşegen zebra balığında bile hiç kopmuyor; yani bu bölge yaklaşık 430 milyon yıldır korunmuş. Şimdi bunu canlı gösterelim.

### Slayt 6 — Canlı demo, Bölüm A (1:40)

| Adım | Ne yapılacak | Beklenen sonuç |
|---|---|---|
| 1 | **Mesafeler** sekmesi. `CACGTTA` ve `CACTTA` hazır gelir. | Levenshtein 1, Hamming tanımsız |
| 2 | Aşağıda **Hesapla** düğmesi (protein). | İnsan–Fare: %84,54 / %3,76 |
| 3 | **Dot plot** sekmesi, Protein ve Fare. **Pencere W** = 1. | 7.022 nokta, %6,94 |
| 4 | **Pencere W** = 5 (T kendiliğinden 3 olur). | 707 nokta, %0,70; tabloda 19. pozisyon, +2 |

**Konuşma notu (Baran):**
> Bu arayüz kendi yazdığımız kodu çağırıyor. İki kısa dizimiz var, ikincisinde G silinmiş. Levenshtein 1 diyor; Hamming ise uzunluklar farklı olduğu için tanımsız. Aynı hesabı gerçek veride yapıyorum: yüzde 84 buçuğa karşı yüzde 3,8. Şimdi dot plot'a geçiyorum. İnsan ve fare proteini seçili. Pencereyi 1 yapınca 7 bin nokta var, grafik gürültülü; köşegen zor seçiliyor. 5'e çıkarıyorum: 700 nokta kaldı ve köşegen netleşti. Kırmızı kutu HMG-box. Sağdaki tabloda kodumuz kaymayı kendisi buldu: 19. pozisyon, artı 2. Bu benzerliği sayısal olarak nasıl ölçtüğümüzü Mustafa anlatacak.

---

## BÖLÜM B — MUSTAFA (5:00)

### Slayt 7 — Global ve lokal hizalama (0:45)

**Konuşma notu (Mustafa):**
> Teşekkürler Baran. İki algoritma kullandık. İkisi de bir skor tablosu dolduruyor; her hücre üç seçeneğin en iyisi: çapraz gelirsek eşleşme ya da uyumsuzluk, yukarıdan veya soldan gelirsek boşluk. Needleman–Wunsch globaldir: dizileri baştan sona hizalar ve geri izlemeye sağ alt köşeden başlar. Smith–Waterman lokaldir: negatif değerleri sıfır yapar, en büyük hücreden başlar ve sıfırda durur. Yani sadece en benzer bölgeyi bulur. Yakın türler için globali, ortak bir domain aramak için lokali kullandık.

### Slayt 8 — Gerçek veri sonuçları (0:45)

**Konuşma notu (Mustafa):**
> Üstte global sonuç var: insan ve fare proteinleri yüzde 96 özdeş ve tek bir boşluk var, 2 amino asit. Bu, Baran'ın dot plot'ta gösterdiği kaymayla aynı yer. İki yöntem birbirini doğruluyor. Altta lokal sonuç var: SOX2 ile SRY'yi karşılaştırdık. Smith–Waterman 31 ile 200 arasını buldu ve HMG-box'ın tamamı bu bölgenin içinde. Lokal özdeşlik yüzde 45,6; global hizalarsak yüzde 25,6'ya düşüyor, çünkü global yöntem ilgisiz uçları da hizalamak zorunda.

### Slayt 9 — Kendi uygulamamız (0:35)

**Konuşma notu (Mustafa):**
> Hazır kütüphaneyle yetinmedik, iki algoritmayı da NumPy ile sıfırdan yazdık. Soldaki tablo küçük bir örnek; turuncu hücreler geri izleme yolunu gösteriyor. Afin boşluk cezası için Gotoh yöntemini kullandık: tek tablo yerine üç tablo tutuluyor. Sonra Biopython ile karşılaştırdık: 14 ayarın 14'ünde optimal skor aynı çıktı. Biopython'ı doğrulama ve toplu karşılaştırmalar için, BLOSUM ve PAM tablolarını da hazır olarak kullandık.

### Slayt 10 — Skorlama ayarları (0:35)

**Konuşma notu (Mustafa):**
> Ayarlar sonucu değiştiriyor. Doğrusal cezada her boşluk harfi aynı bedeli öder ve ceza küçükse algoritma her yere küçük boşluklar serpiştirir. Afin cezada boşluk açmak pahalı, uzatmak ucuzdur. İnsan–zebra balığında boşluk sayısı 10'dan 2'ye indi. Bu biyolojik olarak daha gerçekçi, çünkü tek bir mutasyon birkaç harfi birden ekleyebilir. Matrislerde ise özdeşlik neredeyse aynı kaldı; PAM250 benzer amino asitlere daha hoşgörülü olduğu için benzerliği yükseltti.

### Slayt 11 — Evrimsel homoloji (0:35)

**Konuşma notu (Mustafa):**
> Burada araya tavuk ve kurbağayı da ekledik. Türler ne kadar eskiden ayrıldıysa protein özdeşliği o kadar düşük: farede yüzde 96, zebra balığında yüzde 87. Ama sarı çizgi, yani HMG-box, hep yüzde 97'nin üstünde. DNA farklarının çoğu üçüncü kodon pozisyonunda ve genellikle amino asidi değiştirmiyor. Yani seleksiyon proteini koruyor. Şimdi canlı gösterelim.

### Slayt 12 — Canlı demo, Bölüm B (1:25)

| Adım | Ne yapılacak | Beklenen sonuç |
|---|---|---|
| 1 | **NW / SW tablosu** sekmesi. `GATTACA` ve `GCATGCU` hazır gelir, NW seçili. | Skor 0, turuncu yol köşeden köşeye |
| 2 | **SW (lokal)** seç. | Skor 2, yalnızca `AT`–`AT` |
| 3 | **Gerçek veri hizalama** sekmesi. SOX2–SRY ve SW seçili gelir. **Hizala**. | 348 = 348, %45,61 |
| 4 | **NW (global)** seç, tekrar **Hizala**. | 268 = 268, %25,6 |

**Konuşma notu (Mustafa):**
> Küçük bir örnekle başlıyorum. Turuncu hücreler geri izleme yolu; global hizalamada sağ alt köşeden başa kadar gidiyor. Lokal seçince yol kısalıyor, sadece ortak AT parçası kalıyor. Şimdi gerçek veriye geçiyorum: SOX2 ve SRY, Smith–Waterman, BLOSUM62. Bizim skorumuz 348, Biopython da 348. Özdeşlik yüzde 45,6. Aynı çifti global hizalıyorum: yüzde 25,6. Çünkü ilgisiz uçlar da hizalamaya giriyor. Domain ararken lokal yöntemi bu yüzden seçtik.

### Slayt 13 — Sonuç (0:20)

**Konuşma notu (Mustafa):**
> Özetle: dot plot ve dinamik programlama aynı indel'i ve aynı korunmuş bölgeyi gösterdi. Yakın türler için global, domain aramak için lokal hizalama uygun. SOX2'nin HMG-box'ı evrimde neredeyse değişmemiş. Dinlediğiniz için teşekkürler, sorularınızı alabiliriz.

### Slayt 14 — Kaynaklar

Anlatılmaz. Soru-cevap sırasında 13. ya da 14. slayt açık kalabilir.

---

## Olası sorular ve kısa cevaplar

**Baran'a:**
- *Neden W=1'de bu kadar gürültü var?* DNA'da 4 harf var; iki rastgele harfin aynı olma ihtimali yaklaşık 1/4. GC zenginliği bu oranı biraz daha artırıyor.
- *W'yi çok büyütürsek ne olur?* Gürültü kaybolur ama kısa benzer bölgeler de silinir; hassasiyet düşer.
- *Levenshtein'in karmaşıklığı nedir?* Zaman O(n·m). Bellek iki satır tutularak O(m)'e indirilebilir; kodumuz bunu yapıyor.
- *Neden mRNA değil CDS?* UTR bölgeleri proteine çevrilmez ve türler arasında çok değişkendir; protein ile birebir karşılaştırma için CDS kullandık.
- *GC-içeriği neyi gösteriyor?* İnsan %65,8, fare %66,0, zebra balığı %60,0. G–C çiftinde 3, A–T çiftinde 2 hidrojen bağı var; GC'si yüksek DNA daha kararlıdır.
- *Bu kısa dizilerin anlamı ne?* Yöntemi elle takip edebilmek için seçilmiş örnekler. Asıl sonuçlar `data/` klasöründeki gerçek dizilerden geliyor.

**Mustafa'ya:**
- *Global ile lokal arasındaki fark tabloda nerede?* Lokalde negatif değerler 0'a çekilir ve geri izleme en büyük hücreden başlar; globalde ilk satır ve sütun boşluk cezalarıyla dolar ve geri izleme sağ alt köşeden başlar.
- *Neden open −10, extend −0.5?* EMBOSS needle/water'ın standart değerleri. Açmayı pahalı, uzatmayı ucuz yapıyor.
- *Hangi matris daha iyi?* Yakın türlerde BLOSUM62 standarttır. PAM250 uzak akrabalık için tasarlandı; benzerlik puanını artırır ama yakın dizilerde fazla hoşgörülü olabilir.
- *SRY lokal hizalaması neden 200'e kadar uzuyor?* Uzatma cezası küçük (−0.5) olduğu için hizalama domainin ötesine biraz taşıyor. Yine de özdeşliğin büyük kısmı HMG-box'ta; korunmuşluk profilinde bu açıkça görülüyor.
- *Neden yalnızca doğrusal −1'de hizalamanız Biopython'dan farklı?* Skor aynı (1503); aynı skorlu birden fazla optimal hizalama var ve iki program eşitlikleri farklı sırayla çözüyor.
- *Kurbağanın DNA özdeşliği neden zebra balığından düşük?* Fark küçük (%80,2 ve %81,4). Uzak türlerde aynı pozisyon birden çok kez değişebilir (doygunluk), bu yüzden DNA özdeşliği uzak mesafeleri iyi ayırmaz. Protein beklenen sırayı veriyor (%88,4 ve %86,8).
