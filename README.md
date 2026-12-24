# Comparative DNA and Protein Sequence Alignment Using Dot Plot Matrices and Dynamic Programming Algorithms

**Needleman–Wunsch & Smith–Waterman in Python** · Bioinformatics dönem projesi

| Üye | Bölüm | Dosyalar |
|---|---|---|
| **Baran Asar** (22118080072) | A — Veri, dizi istatistikleri, mesafeler, Dot Plot | `src/fetch_data.py`, `src/sequence_stats.py`, `src/dotplot.py` → `outputs/A_baran/` |
| **Mustafa Temur Turan** (22118080021) | B — Global/lokal hizalama, skorlama matrisleri, boşluk cezaları, homoloji | `src/dp_align.py`, `src/alignments.py` → `outputs/B_mustafa/` |

Veri seti: İnsan, fare ve zebra balığı **SOX2** transkripsiyon faktörü (protein: UniProt, DNA: NCBI RefSeq CDS) + kontrol olarak **İnsan SRY** (SOX2 ile sadece HMG-box domainini paylaşan paralog). Evrimsel mesafe merdiveni (B7) için ayrıca **tavuk** ve **kurbağa** (*Xenopus tropicalis*) SOX2 dizileri kullanılır.

## Klasör yapısı

```
bioinfo_project/
├── main.py                  # her iki bölümü çalıştırır (--part A / B)
├── demo.py                  # sunumdaki canlı demo komutları
├── app.py                   # tarayıcı arayüzü (streamlit run app.py)
├── requirements.txt
├── data/                    # FASTA dosyaları (hazır indirilmiş)
│   ├── sox2_{human,mouse,zebrafish}_protein.fasta
│   ├── sox2_{human,mouse,zebrafish}_cds.fasta
│   ├── sox2_{chicken,frog}_{protein,cds}.fasta   # yalnızca B7
│   └── sry_human_protein.fasta
├── src/
│   ├── fetch_data.py        # [A] UniProt / NCBI'dan dizi indirme
│   ├── sequence_stats.py    # [A] FASTA okuma, baz/aa bileşimi, GC, Hamming, Levenshtein
│   ├── dotplot.py           # [A] Dot plot, kayan pencere + eşik filtresi, indel tespiti
│   ├── dp_align.py          # [B] NW / SW / Gotoh (afin) SIFIRDAN, NumPy
│   └── alignments.py        # [B] Biopython hizalama, BLOSUM62 vs PAM250, Linear vs Affine, homoloji
├── outputs/
│   ├── A_baran/             # .png / .csv / A_summary.txt
│   └── B_mustafa/           # .png / .csv / .txt hizalamalar / B_summary.txt
└── docs/
    ├── SOX2_Proje_Raporu.pdf / SOX2_Project_Report.pdf   # rapor (TR / EN)
    ├── SOX2_Proje_Rehberi.pdf                            # ekip içi teknik rehber
    ├── SOX2_Sunum.pdf / SOX2_Sunum.pptx                  # slaytlar (konuşmacı notlu)
    ├── SOX2_Slides_EN.pdf / SOX2_Slides_EN.pptx          # slaytların İngilizcesi (İngilizce konuşmacı notlu)
    ├── sunum_plani_ve_konusma_notlari.md
    └── speaker_notes_EN.md                               # konuşma notlarının İngilizcesi
```

## Kurulum ve çalıştırma (Windows PowerShell)

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python main.py
```

macOS / Linux: `source .venv/bin/activate` kullanın.

- `python main.py --part A` → sadece Baran'ın bölümü
- `python main.py --part B` → sadece Mustafa'nın bölümü
- `python src/fetch_data.py --force` → dizileri NCBI/UniProt'tan yeniden indir (internet gerekir; `data/` doluysa gerekmez)

### Canlı demo: tarayıcı arayüzü (ana yol)

```powershell
streamlit run app.py
```

Tarayıcıda `http://localhost:8501` açılır. Arayüz `src/` içindeki aynı fonksiyonları çağırır, dosyaya bir şey yazmaz; sonuçlar `main.py` ve `demo.py` ile aynıdır.

| Sekme | Ne gösterir |
|---|---|
| Veri seti | Dizi uzunlukları, A/T/G/C oranları, GC-içeriği, amino asit dağılımı |
| Mesafeler | Serbest girilen iki dizi için Hamming + Levenshtein ve DP tablosu; gerçek veride tür çiftleri |
| Dot plot | W (pencere) ve T (eşik) kaydırıcılı dot plot, nokta yoğunluğu, indel (köşegen kayması) tespiti |
| NW / SW tablosu | Ders örneği DP tablosu, geri izleme yolu turuncu, skor ve hizalama |
| Gerçek veri hizalama | Kendi NW/SW (Gotoh) uygulamamız vs Biopython: skor, özdeşlik, boşluk açılışı, hizalama |
| Proje çıktıları | `main.py`'nin `outputs/` klasörüne kaydettiği grafikler ve özet metinleri |

### Canlı demo: terminal alternatifi

Arayüz açılmazsa aynı sonuçları terminalden tek satırla alabilirsiniz. `nw` ve `sw` komutları DP tablosunu ve geri izlemeyi adım adım yazdırdığı için algoritmayı anlatırken de işe yarar.

```powershell
python demo.py distance CACGTTA CACTTA                 # Hamming + Levenshtein DP tablosu
python demo.py dotplot --type dna -w 7 -t 7            # dot plot, yoğunluk, indel kayması
python demo.py nw GATTACA GCATGCU                      # kendi NW'miz: tablo + geri izleme
python demo.py sw GATTACA GCATGCU --plot               # lokal; --plot tabloyu PNG olarak açar
python demo.py align --pair sox2-sry --mode local      # kendi SW'miz vs Biopython, gerçek veri
```

`--save` verilirse grafikler `outputs/demo/` klasörüne kaydedilir.

Konsolda Türkçe karakterler bozuk görünürse önce `$env:PYTHONIOENCODING="utf-8"` çalıştırın. `main.py` bilgisayara göre birkaç saniye ile yarım dakika arasında sürer.

## Kullanılan diziler

| Dosya | Kaynak | Uzunluk |
|---|---|---|
| sox2_human_protein | UniProt P48431 | 317 aa |
| sox2_mouse_protein | UniProt P48432 | 319 aa |
| sox2_zebrafish_protein | UniProt Q6P0E1 | 315 aa |
| sox2_human_cds | NCBI NM_003106 (CDS) | 954 nt |
| sox2_mouse_cds | NCBI NM_011443 (CDS) | 960 nt |
| sox2_zebrafish_cds | NCBI NM_213118 (CDS) | 948 nt |
| sry_human_protein | UniProt Q05066 | 204 aa |

## Çıktılar

**A — Baran**

| Dosya | İçerik |
|---|---|
| `A1_sequence_stats.csv`, `A1_base_composition_gc.png` | Uzunluk, A/T/G/C oranları, GC-içeriği |
| `A1_amino_acid_composition.csv/.png` | 20 amino asidin dağılımı |
| `A2_distances_hamming_levenshtein.csv` | Tüm tür çiftleri için Hamming ve Levenshtein |
| `A2_levenshtein_example_table.png` | Küçük örnek DP tablosu (CACGTTA → CACTTA) |
| `A3_dotplot_{protein,dna}_human_vs_{mouse,zebrafish}.png` | W = 1, 3, 5, 7 karşılaştırmalı dot plot |
| `A3_dotplot_noise_reduction.csv` | Her W/T için nokta sayısı (gürültü azalması) |
| `A4_dotplot_self_human_protein_repeats.png` | Kendisiyle karşılaştırma → tekrar blokları |
| `A5_indel_zoom_*.png` | İndel kaymasının yakınlaştırılmış görüntüsü |
| `A_summary.txt` | Tüm sayısal sonuçlar ve yorumlar |

**B — Mustafa**

| Dosya | İçerik |
|---|---|
| `B1_global_NW_*.txt` | İnsan vs Fare global hizalama (protein + DNA) |
| `B2_local_SW_*.txt` | İnsan vs Zebra balığı ve SOX2 vs SRY lokal hizalama |
| `B3_matrix_comparison_BLOSUM62_vs_PAM250.csv/.png` | Matris karşılaştırması |
| `B4_gap_model_comparison_linear_vs_affine.csv/.png`, `B4_alignment_*.txt` | Boşluk cezası karşılaştırması |
| `B5_identity_matrix_*.csv`, `B5_identity_heatmaps.png` | Türler arası özdeşlik |
| `B5_conservation_profile_hmgbox.png` | SOX2 boyunca korunmuşluk, HMG-box vurgulu |
| `B5_codon_position_mismatches.csv` | DNA farklarının kodon pozisyonuna dağılımı |
| `B6_scratch_vs_biopython_validation.csv` | Kendi NW/SW (Gotoh) uygulamamız vs Biopython: 14 ayarda skor karşılaştırması |
| `B6_scratch_SW_SOX2_vs_SRY.txt` | Kendi SW'mizle SOX2–SRY hizalaması |
| `B6_{nw,sw}_dp_table_example.png` | Ders örneği DP tabloları (GATTACA vs GCATGCU) + geri izleme yolu |
| `B7_species_ladder_identity.csv`, `B7_identity_vs_divergence_time.png` | Evrimsel mesafe merdiveni: İnsan SOX2 vs fare, tavuk, kurbağa, zebra balığı (özdeşlik ve ayrışma süresi) |
| `B_summary.txt` | Tüm sayısal sonuçlar ve evrimsel yorum |

## Öne çıkan sonuçlar

- NW ve SW (afin boşluk için Gotoh) `src/dp_align.py` içinde **sıfırdan** yazıldı; projedeki 14 ayarın **14'ünde** optimal skor Biopython ile birebir aynı.

- İnsan–Fare protein özdeşliği **%96,2**, İnsan–Zebra balığı **%86,8**: ayrışma süresi arttıkça özdeşlik düşüyor.
- Tavuk ve kurbağa eklenince sıralama korunuyor (protein: fare %96,2 > tavuk %93,4 > kurbağa %88,4 > zebra balığı %86,8); HMG-box her türde **%97–100** özdeş kalıyor.
- Farede başa yakın **2 aa (6 nt) insersiyon** var. Dot plot'ta köşegen kayması olarak görünüyor ve Hamming mesafesini %84'e şişiriyor; Levenshtein ise %3,8 veriyor.
- HMG-box (41–109) zebra balığında bile **%97** korunmuş. Smith–Waterman, SOX2 vs SRY'de HMG-box'ı **%100 örtüşmeyle** buluyor.
- DNA farklarının **%88'i (fare) / %72'si (zebra balığı)** kodonun 3. pozisyonunda: sinonim değişim, arındırıcı seleksiyon.

## Kendi yazdığımız / dış kaynak

Sıfırdan: Hamming, Levenshtein, pencereli dot plot, indel tespiti, NW/SW/Gotoh DP + geri izleme, tüm metrikler ve homoloji analizleri. Dış: Biopython `PairwiseAligner` (doğrulama ve tarama), BLOSUM62/PAM250 sayı tabloları, UniProt/NCBI verisi. Ayrıntı: raporun 3.5 bölümü.

## Referanslar

1. Cock, P. J., et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
2. Needleman, S. B., & Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. *J. Mol. Biol.*, 48(3), 443–453.
3. Smith, T. F., & Waterman, M. S. (1981). Identification of common molecular subsequences. *J. Mol. Biol.*, 147(1), 195–197.
4. Blastn2dotplots: multiple dot-plot visualizer for genome and sequence comparisons (2025). PMC12131419.
5. Biopython Project. Pairwise sequence alignment (`Bio.Align.PairwiseAligner`). https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html
