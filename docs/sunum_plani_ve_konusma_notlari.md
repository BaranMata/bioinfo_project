# Sunum Planı ve Konuşma Notları

**Konu:** Comparative DNA and Protein Sequence Alignment Using Dot Plot Matrices and Dynamic Programming Algorithms (Needleman–Wunsch & Smith–Waterman) in Python

**Süre önerisi:** ~15 dakika. Baran ~7 dk (Slayt 1–8), Mustafa ~7 dk (Slayt 9–16), ~3 dk canlı demo (Slayt 17), 1 dk ortak kapanış (Slayt 18–19).

Bütün figürler `outputs/` klasöründe. Slaytta hangi dosyanın kullanılacağı her slaytın altında yazıyor. Konuşma notlarındaki sayıların hepsi `outputs/A_baran/A_summary.txt` ve `outputs/B_mustafa/B_summary.txt` dosyalarından alındı.

---

## BÖLÜM A — BARAN'IN ANLATACAĞI KISIM

### Slayt 1 — Başlık
- Proje başlığı, iki isim ve öğrenci numaraları, ders adı.
- Altına küçük not: "Bölüm A: Baran Asar · Bölüm B: Mustafa Temur Turan".

**Konuşma notu (Baran):**
> Merhaba, biz Baran ve Mustafa. Projemizde farklı türlerden aynı geni karşılaştırdık ve bunu iki yolla yaptık: grafiksel olarak dot plot ile, sayısal olarak da dinamik programlama tabanlı hizalama algoritmalarıyla. Sunumun ilk yarısında ben verileri, temel istatistikleri ve dot plot'u anlatacağım; ikinci yarıda Mustafa hizalama algoritmalarını ve skorlama ayarlarının etkisini anlatacak.

### Slayt 2 — Amaç ve veri seti
- Soru: Aynı gen insan, fare ve zebra balığında ne kadar benzer? Hangi bölgeler korunmuş?
- Gen: **SOX2**. Kök hücre ve sinir sistemi gelişiminde rol oynayan bir transkripsiyon faktörü. DNA'ya **HMG-box** domaini ile bağlanır.
- Tablo: 3 tür × protein (UniProt) + DNA/CDS (NCBI). Uzunluklar: 317 / 319 / 315 aa ve 954 / 960 / 948 nt.
- Kontrol dizisi: İnsan **SRY**. SOX2 ile sadece HMG-box'ı paylaşan bir paralog.
- Araçlar: Python, Biopython, NumPy, Matplotlib, Pandas.

**Konuşma notu (Baran):**
> SOX2'yi seçtik, çünkü omurgalılarda çok iyi korunmuş bir gen ve içinde HMG-box denen, DNA'ya bağlanan net bir domain var. Bu domain bize "korunmuş bölge nerede?" sorusunu test etme imkânı veriyor. Proteinleri UniProt'tan, DNA'yı NCBI'dan indirdik. DNA'da mRNA'nın tamamını değil, sadece proteini kodlayan kısmı, yani CDS'yi aldık. Bu sayede DNA ve protein karşılaştırmaları aynı bölgeyi temsil ediyor. Kontrol olarak bir de insan SRY proteini ekledik; onu Mustafa kullanacak.

### Slayt 3 — Proje mimarisi
- Klasör yapısı diyagramı: `data/` → `src/` (A: `sequence_stats.py`, `dotplot.py` | B: `alignments.py`) → `outputs/A_baran`, `outputs/B_mustafa`.
- `python main.py` tek komutla bütün tablo ve grafikleri üretiyor.

**Konuşma notu (Baran):**
> Kodu iki bölüme ayırdık. Benim modüllerim dizileri okuyor, istatistik ve mesafe hesaplıyor, dot plot çiziyor; Mustafa'nın modülü hizalamaları yapıyor. main.py dosyası ikisini sırayla çalıştırıp bütün figürleri ve tabloları outputs klasörüne kaydediyor. Yani proje tek komutla baştan sona tekrar üretilebiliyor.

### Slayt 4 — Nükleotid bileşimi ve GC-içeriği
- Figür: `A1_base_composition_gc.png`.
- GC-içeriği: İnsan **%65,8**, Fare **%66,0**, Zebra balığı **%60,0**.
- Yan figür (isteğe bağlı): `A1_amino_acid_composition.png`. İnsanda en sık amino asitler: S %11,4, G %11,0, A %8,2, P %8,2.

**Konuşma notu (Baran):**
> İlk analiz baz bileşimi. Memelilerde SOX2'nin GC oranı yüzde 66 civarında, zebra balığında ise yüzde 60. G ile C arasında üç, A ile T arasında iki hidrojen bağı var; bu yüzden GC oranı yüksek DNA daha kararlıdır. Protein tarafında serin, glisin, alanin ve prolin çok fazla. Bunlar SOX2'nin domain dışındaki esnek, düşük karmaşıklıklı bölgelerine işaret ediyor; bunu birazdan dot plot'ta da göreceğiz.

### Slayt 5 — Hamming ve Levenshtein mesafesi
- Figür: `A2_levenshtein_example_table.png` (CACGTTA → CACTTA, mesafe 1).
- Tablo (`A2_distances_hamming_levenshtein.csv`):

| Çift (protein) | Hamming (ilk N poz.) | Levenshtein |
|---|---|---|
| İnsan–Fare | %84,5 | **%3,8** (12 işlem) |
| İnsan–Zebra b. | %88,3 | **%12,6** (40 işlem) |

- Mesaj: Hamming indel'i göremez, Levenshtein görür.

**Konuşma notu (Baran):**
> İki dizinin ne kadar farklı olduğunu ölçmek için iki mesafe kullandık. Hamming mesafesi sadece aynı pozisyondaki harflerin farklı olup olmadığına bakıyor; bu yüzden eşit uzunlukta diziler ister ve ekleme ya da silmeyi göremez. Levenshtein ise dinamik programlamayla ekleme, silme ve değiştirme işlemlerinin en az sayısını buluyor; tablodaki örnekte tek bir silme yeterli. Gerçek veride sonuç çok çarpıcı: insan ve fare proteini için Hamming yüzde 84 fark gösteriyor, Levenshtein ise sadece yüzde 4. Sebebi, farede başa yakın 2 amino asitlik bir ekleme olması. Hamming bu eklemeden sonraki bütün pozisyonları kaymış olarak "farklı" sayıyor. Yani homolog diziler için ekleme ve silmeyi tanıyan bir ölçü şart.

### Slayt 6 — Dot plot ve gürültü filtresi (DNA)
- Figür: `A3_dotplot_dna_human_vs_mouse.png`.
- Formül: pencere W içinde en az T eşleşme varsa nokta.
- Nokta yoğunluğu: W=1 → **%27,9**, W=3 → %2,4, W=5 → %0,31, W=7 → **%0,10**.

**Konuşma notu (Baran):**
> Dot plot'ta bir diziyi yatay, diğerini dikey eksene yazıyoruz ve harfler aynıysa o hücreye nokta koyuyoruz. DNA'da sadece 4 harf olduğu için en soldaki ham grafikte noktaların neredeyse yüzde 28'i şans eseri; grafik siyaha boğuluyor. Bunu çözmek için kayan pencere kullandık: tek tek harflere bakmak yerine W uzunluğunda bir parçaya bakıyoruz ve en az T harf eşleşiyorsa nokta koyuyoruz. W büyüdükçe gürültü yüzde 28'den yüzde 0,1'e iniyor; geriye sadece gerçek benzerliği gösteren ana köşegen kalıyor. GC oranı yüksek DNA'da gevşek eşikler gürültüyü azaltmadığı için DNA'da pencerenin tamamının eşleşmesini istedik.

### Slayt 7 — Protein dot plot ve HMG-box
- Figür: `A3_dotplot_protein_human_vs_zebrafish.png` (kırmızı kutu = HMG-box).
- Ana köşegen baştan sona kesintisiz → diziler tüm boyunca homolog.
- HMG-box içinde köşegen hiç kopmuyor.
- Köşegenin dışındaki küçük yoğun bloklar (~20 ve ~145. pozisyonlar) → tekrarlı, düşük karmaşıklıklı bölgeler.

**Konuşma notu (Baran):**
> Proteinde 20 farklı amino asit olduğu için gürültü daha az, ama filtre yine fark yaratıyor. İnsan ve zebra balığı arasında yaklaşık 430 milyon yıllık bir ayrışma olmasına rağmen köşegen baştan sona görünüyor. Kırmızı kutu HMG-box domaini; çizginin burada hiç kopmadığını görüyoruz. Köşegen dışındaki küçük yoğun kareler glisin ve alanin tekrarlarından kaynaklanıyor.

### Slayt 8 — Tekrarlar ve indel kaymaları
- Sol: `A4_dotplot_self_human_protein_repeats.png`. Kendisiyle karşılaştırmada ana köşegen kesin; yandaki bloklar tekrar.
- Sağ: `A5_indel_zoom_protein_human_vs_mouse.png`. Yaklaşık 19. pozisyonda köşegen **+2** kayıyor, yani farede 2 aa insersiyon var. DNA'da aynı yerde **6 nt** kayma görülüyor (`A5_indel_zoom_dna_human_vs_mouse.png`).
- Otomatik tespit: kod uzun köşegen parçalarını bulup aradaki offset farkını raporluyor.

**Konuşma notu (Baran):**
> Bir diziyi kendisiyle karşılaştırınca ana köşegen her zaman tam çıkar; önemli olan yanındaki ek çizgi ve bloklar, çünkü bunlar tekrarları gösterir. Sağdaki yakınlaştırmada insan ve fareyi görüyorsunuz: yaklaşık 19. amino asitte köşegen iki birim sağa kayıyor. Bu, farede 2 amino asitlik bir ekleme olduğu anlamına geliyor. DNA'da aynı yerde 6 nükleotidlik kayma var; 6, 3'ün katı olduğu için okuma çerçevesi bozulmuyor. Bu kaymayı kodumuz otomatik olarak buluyor. Grafiksel analiz burada bitiyor; bu benzerliği sayısal olarak nasıl ölçtüğümüzü Mustafa anlatacak.

---

## BÖLÜM B — MUSTAFA'NIN ANLATACAĞI KISIM

### Slayt 9 — Global ve lokal hizalama (kavram)
- Needleman–Wunsch (global): uçtan uca hizalar; tablo boşluk cezalarıyla başlar; geri izleme **sağ alt köşeden** başlar.
- Smith–Waterman (lokal): negatif değerler 0 yapılır; geri izleme **tablodaki en büyük değerden** başlar ve 0'da durur.
- İkisinin karmaşıklığı da O(n·m). Biopython `PairwiseAligner` ile uygulandı.
- Ayarlar: BLOSUM62, gap open −10 / extend −0.5 (EMBOSS needle/water varsayılanı).

**Konuşma notu (Mustafa):**
> Baran'ın gösterdiği benzerliği şimdi sayıya çeviriyoruz. İki temel algoritma var. Needleman–Wunsch global hizalama yapar: iki diziyi baştan sona hizalar ve skor tablosunun sağ alt köşesinden geri izlemeye başlar. Smith–Waterman lokal hizalama yapar: tablodaki negatif değerleri sıfıra çeker ve en yüksek skorlu hücreden başlayıp sıfıra gelene kadar geri izler. Böylece sadece en benzer alt bölgeyi bulur. İkisi de dinamik programlama kullanır ve süreleri iki dizinin uzunluklarının çarpımıyla orantılıdır. Biz Biopython'daki PairwiseAligner'ı kullandık.

### Slayt 10 — Global hizalama: İnsan vs Fare
- Dosyalar: `B1_global_NW_protein_human_vs_mouse.txt` ve `..._dna_...txt` (kısa bir hizalama kesiti slayta konabilir).
- Protein: özdeşlik **%96,2**, benzerlik %97,5, **1 boşluk bloğu (2 aa)**, skor 1622,5.
- DNA: özdeşlik **%94,1**, **1 boşluk bloğu (6 nt)**.

**Konuşma notu (Mustafa):**
> Yakın türler olan insan ve fare için global hizalama kullandık. Proteinler yüzde 96 özdeş ve hizalamada sadece tek bir boşluk var: 2 amino asit uzunluğunda. Bu, Baran'ın dot plot'ta gördüğü kaymanın ta kendisi. DNA'da da aynı yerde 6 nükleotidlik tek bir boşluk çıkıyor. Yani grafiksel ve sayısal yöntem birbirini doğruluyor.

### Slayt 11 — Lokal hizalama ve HMG-box tespiti
- İnsan vs Zebra balığı (SW): özdeşlik %86,8. Diziler tüm boyunca benzer olduğu için lokal hizalama da neredeyse tamamını kapsıyor (1–317).
- **İnsan SOX2 vs İnsan SRY (SW):** bulunan bölge SOX2'nin **31–200** aralığı; HMG-box (41–109) ile **%100 örtüşme**.
- Aynı çift global hizalanınca özdeşlik **%25,6**, lokal hizalamada **%45,6**.
- Dosya: `B2_local_SW_protein_SOX2_vs_SRY_hmgbox.txt` (HMG-box bölgesindeki `||||` dizilimi slayta konabilir).

**Konuşma notu (Mustafa):**
> İnsan ve zebra balığı SOX2 proteinleri baştan sona benzer olduğu için lokal hizalama da neredeyse bütün diziyi aldı. Lokal hizalamanın asıl gücünü göstermek için kontrol olarak SRY'yi kullandık. SRY de bu ailenin bir üyesi ama SOX2 ile sadece HMG-box'ı paylaşıyor. Smith–Waterman, SOX2'de 31 ile 200 arasını buldu ve bu bölge HMG-box'ı tamamen içine alıyor. Aynı iki proteini global hizalarsak özdeşlik yüzde 26'ya düşüyor, çünkü global yöntem birbiriyle ilgisi olmayan uçları da zorla hizalıyor ve korunmuş domaini sulandırıyor. Lokal hizalama ise domaini doğrudan izole ediyor.

### Slayt 12 — BLOSUM62 vs PAM250
- Figür: `B3_matrix_comparison_BLOSUM62_vs_PAM250.png`.
- Özdeşlik neredeyse aynı (İnsan–Zebra: 86,8 / 86,8); benzerlik PAM250'de daha yüksek (91,5 → **95,3**; SOX2–SRY lokal: 63,7 → **70,3**).
- Ham skorlar farklı ölçekte (W–W: BLOSUM62'de 11, PAM250'de 17) → doğrudan karşılaştırılmaz.

**Konuşma notu (Mustafa):**
> Protein hizalamada her amino asit çiftine bir puan veren bir skorlama matrisi kullanılır. BLOSUM62 gerçek, korunmuş protein bloklarından türetilmiş ve yakın-orta akrabalık için standart. PAM250 ise yakın akraba dizilerden hesaplanıp uzun evrimsel süreye uzatılmış; uzak akrabalık varsayıyor ve benzer amino asit değişimlerine daha hoşgörülü. Sonuçta özdeşlik yüzdeleri neredeyse aynı kaldı, ama PAM250 benzerlik yüzdesini artırdı, özellikle uzak çift olan SOX2–SRY'de. Bir uyarı: iki matrisin puan ölçekleri farklı olduğu için ham skorları birbiriyle karşılaştırmak yanıltıcı olur; yüzdelere bakmak gerekiyor.

### Slayt 13 — Linear vs Affine boşluk cezası
- Figür: `B4_gap_model_comparison_linear_vs_affine.png`.
- İnsan vs Zebra balığı: Linear −1 → **10 boşluk bloğu**, ort. uzunluk 1,2. Affine −10/−0.5 → **2 boşluk bloğu**, ort. uzunluk 2,0.
- İnsan vs Fare: Linear −1 tek gerçek indel'i 5 parçaya bölüyor; diğer bütün ayarlar 1 blok veriyor.
- Formül: linear = g × L, affine = open + extend × (L − 1).

**Konuşma notu (Mustafa):**
> Boşluk cezası, hizalamaya boşluk eklemenin bedelidir. Linear modelde her boşluk karakterinin bedeli aynıdır. Affine modelde ise boşluğu açmak pahalı, uzatmak ucuzdur. Ceza çok küçük olunca, örneğin linear eksi 1'de, algoritma her yere küçük boşluklar serpiştiriyor: insan–zebra balığında 10 ayrı boşluk bloğu çıktı. Affine modelde bu sayı 2'ye iniyor ve boşluklar daha uzun oluyor. Biyolojik olarak affine daha gerçekçi, çünkü tek bir mutasyon olayı genellikle birkaç harfi birden ekler ya da siler. İnsan–farede de linear eksi 1 tek bir gerçek eklemeyi 5 parçaya bölüyor; affine ise doğru şekilde tek blok olarak gösteriyor.

### Slayt 14 — Evrimsel mesafe merdiveni (B5 + B7)
- Figür: `B7_identity_vs_divergence_time.png` (üç türün ısı haritası `B5_identity_heatmaps.png` raporda duruyor).
- İnsan SOX2 ile özdeşlik (protein / DNA), ayrışma süresi TimeTree medyanı:
  Fare ~87 My **%96,2 / %94,1** · Tavuk ~319 My **%93,4 / %85,3** · Kurbağa ~352 My **%88,4 / %80,2** · Zebra b. ~429 My **%86,8 / %81,4**.
- HMG-box özdeşliği: %100 / %98,6 / %98,6 / %97,1. Domain dışı: %96,0 / %91,9 / %85,9 / %84,3.
- Kurbağa DNA'sı zebra balığından biraz düşük: uzak türlerde DNA özdeşliği doygunluğa yaklaşır, protein daha güvenilir ölçü.
- Tavuk ve kurbağa sadece bu analizde (B7) kullanılıyor; diğer bütün analizler üç türle.
- DNA farklarının kodon pozisyonu: 3. pozisyon İnsan–Fare'de **%88**, İnsan–Zebra'da **%72** (`B5_codon_position_mismatches.csv`).

**Konuşma notu (Mustafa):**
> İnsan SOX2'yi dört omurgalıyla global olarak hizaladık. Ana analizdeki fare ve zebra balığının arasını doldurmak için tavuk ve kurbağa ekledik. Yatay eksende insanla ortak atadan ayrışma süresi var. Fare yaklaşık 87 milyon yıl önce ayrıldı ve protein yüzde 96 özdeş; tavukta yüzde 93, kurbağada 88, 430 milyon yıl önce ayrılan zebra balığında 87. Yani türler ne kadar eskiden ayrıldıysa benzerlik o kadar düşük. Sarı çizgi HMG-box: dört türde de yüzde 97 ile 100 arasında, neredeyse düz. Düşüş domain dışından geliyor. Bir de şunu fark ettik: DNA özdeşliği protein özdeşliğinden hep daha düşük. DNA'daki farkların yüzde 72 ila 88'i kodonun üçüncü pozisyonunda. Bu değişimler genetik kodun dejenere olması sayesinde çoğunlukla amino asidi değiştirmiyor. Yani doğal seleksiyon protein dizisini koruyor; buna arındırıcı seleksiyon deniyor.

### Slayt 15 — Korunmuşluk profili: HMG-box
- Figür: `B5_conservation_profile_hmgbox.png`.
- HMG-box içi / dışı özdeşlik: Fare **%100 / %96**, Zebra b. **%97,1 / %84,3**, SRY **%66,7 / %31,7**.

**Konuşma notu (Mustafa):**
> Son grafik insan SOX2 boyunca 15 amino asitlik pencerelerle özdeşliği gösteriyor. Sarı bölge HMG-box. Fare ile domain yüzde 100, zebra balığıyla yüzde 97 özdeş; zebra balığında domain dışında özdeşlik yüzde 84'e düşüyor. SRY'de fark daha da net: domain içinde yüzde 67, dışında yüzde 32. Yani DNA'ya bağlanan fonksiyonel bölge evrim boyunca korunurken, değişim domain dışındaki esnek bölgelerde birikiyor.

### Slayt 16 — Kendi NW/SW uygulamamız (Mustafa)
- Dosyalar: `src/dp_align.py`, `B6_nw_dp_table_example.png`, `B6_scratch_vs_biopython_validation.csv`
- Konuşma: "Hazır kütüphaneyi sadece çalıştırmamak için Needleman–Wunsch ve Smith–Waterman'ı NumPy ile sıfırdan yazdık. Afin boşluk için Gotoh algoritması: üç tablo var; M eşleşmeyle, X ve Y iki dizideki boşlukla biten en iyi skoru tutuyor. Smith–Waterman'da M'ye sıfır seçeneği ekleniyor, geri izleme en büyük hücreden başlıyor. Projedeki 14 ayarın hepsinde optimal skor Biopython ile birebir aynı çıktı. Sadece doğrusal −1'de skor aynı ama hizalama farklı: aynı skorlu birden fazla optimal hizalama var."

### Slayt 17 — Canlı demo (önce Baran, sonra Mustafa)
- Baran: `python demo.py distance CACGTTA CACTTA` → `python demo.py dotplot --type dna -w 1 -t 1` → `-w 7 -t 7` → `python demo.py dotplot --type protein -w 5 -t 3`
- Mustafa: `python demo.py nw GATTACA GCATGCU` → `python demo.py sw GATTACA GCATGCU` → `python demo.py align --pair sox2-sry --mode local` → `--mode global`
- Hazırlık: `.venv` aktif, `$env:PYTHONIOENCODING="utf-8"`, terminal yazı boyutu büyük. Dot plot penceresini kapatınca sıradaki komut. Seyirci isterse kendi iki kısa dizisi `nw`/`sw` ile çalıştırılabilir.
- Süre: ~3 dk (toplam sunum 10 dakikanın üstünde kalmalı).

### Slayt 18 — Sonuç (Mustafa başlar, Baran kapatır)
- Dot plot ve dinamik programlama aynı sonucu verdi: aynı indel, aynı korunmuş bölge.
- İndel'i tanıyan ölçüler (Levenshtein, affine gap) homolog diziler için şart.
- Yakın türler → global hizalama; domain arama ve uzak diziler → lokal hizalama.
- SOX2'nin HMG-box domaini insan, fare ve zebra balığında neredeyse değişmeden korunmuş.
- Referanslar slaytı ayrı eklenebilir (README'deki 5 kaynak).

**Konuşma notu (Mustafa):**
> Özetlersek: grafiksel yöntem ile dinamik programlama aynı sonucu verdi. İkisi de fareye özgü aynı eklemeyi ve aynı korunmuş bölgeyi gösterdi. Yakın türler için global, domain arama için lokal hizalama doğru seçim. Boşluk cezası ve matris seçimi de sonucu doğrudan etkiliyor.

**Konuşma notu (Baran):**
> Projenin tamamı Python ile, tek komutla tekrar üretilebilir şekilde hazırlandı; kod, veri ve bütün çıktılar paylaştığımız klasörde. Dinlediğiniz için teşekkürler, sorularınızı alabiliriz.

---

## Olası sorular ve kısa cevaplar

**Baran'a:**
- *Neden W=1'de bu kadar gürültü var?* DNA'da 4 harf var; iki rastgele harfin aynı olma ihtimali yaklaşık 1/4. GC zenginliği bu oranı biraz daha artırıyor.
- *W'yi çok büyütürsek ne olur?* Gürültü kaybolur ama kısa benzer bölgeler de silinir; hassasiyet düşer.
- *Levenshtein'in karmaşıklığı nedir?* Zaman O(n·m). Bellek iki satır tutularak O(m)'e indirilebilir; kodumuz bunu yapıyor.
- *Neden mRNA değil CDS?* UTR bölgeleri proteine çevrilmez ve türler arasında çok değişkendir; protein ile birebir karşılaştırma için CDS kullandık.

**Mustafa'ya:**
- *Global ile lokal arasındaki fark tabloda nerede?* Lokalde negatif değerler 0'a çekilir ve geri izleme en büyük hücreden başlar; globalde ilk satır ve sütun boşluk cezalarıyla dolar ve geri izleme sağ alt köşeden başlar.
- *Neden open −10, extend −0.5?* EMBOSS needle/water'ın standart değerleri. Açmayı pahalı, uzatmayı ucuz yapıyor.
- *Hangi matris daha iyi?* Yakın türlerde BLOSUM62 standarttır. PAM250 uzak akrabalık için tasarlandı; benzerlik puanını artırır ama yakın dizilerde fazla hoşgörülü olabilir.
- *SRY lokal hizalaması neden 200'e kadar uzuyor?* Uzatma cezası küçük (−0.5) olduğu için hizalama domainin ötesine biraz taşıyor. Yine de özdeşliğin büyük kısmı HMG-box'ta; korunmuşluk profilinde bu açıkça görülüyor.
