"""
sequence_stats.py — FASTA OKUMA, DİZİ İSTATİSTİKLERİ ve MESAFE ÖLÇÜMLERİ
========================================================================
(Bölüm A · Baran Asar — Sunum 1. kısım)

Bu modül şunları yapar:
  1. read_fasta()            : FASTA dosyasını Bio.SeqIO ile okur.
  2. base_composition()      : DNA'da A, T, G, C sayısı ve oranları.
  3. gc_content()            : GC-içeriği (%) = (G + C) / uzunluk × 100.
  4. amino_acid_composition(): Proteinde 20 amino asidin yüzde dağılımı.
  5. hamming_distance()      : EŞİT uzunluktaki iki dizide farklı pozisyon sayısı
                               (sadece substitution sayar, indel'i göremez).
  6. levenshtein_distance()  : Dinamik programlama ile düzenleme mesafesi
                               (insertion + deletion + substitution; her biri 1 maliyet).
  7. plot_* fonksiyonları    : Sonuçları grafik olarak outputs/ klasörüne kaydeder.

Neden iki mesafe?
  Hamming hızlıdır ama bir harf eklenince/silinince sonraki TÜM pozisyonlar
  kayar ve mesafe yapay olarak büyür. Levenshtein ise indel'i 1 işlem olarak
  sayar; bu yüzden homolog diziler için daha gerçekçidir.
"""

from collections import Counter
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")                 # ekran açmadan dosyaya çiz
import matplotlib.pyplot as plt
from Bio import SeqIO

AMINO_ACIDS = list("ACDEFGHIKLMNPQRSTVWY")   # 20 standart amino asit
BASES = list("ATGC")


# ---------------------------------------------------------------- FASTA okuma
def read_fasta(path):
    """Tek kayıtlı bir FASTA dosyasını okuyup SeqRecord döndürür."""
    # Başlıklarda Türkçe karakter var; işletim sisteminin varsayılan kodlamasına
    # (Windows'ta cp1254) bırakmadan her yerde UTF-8 okuyoruz.
    with open(path, encoding="utf-8") as handle:
        return next(SeqIO.parse(handle, "fasta"))


def load_dataset(data_dir, species=("human", "mouse", "zebrafish")):
    """data/ klasöründen her tür için protein ve CDS dizilerini sözlük olarak yükler.

    Dönüş: {"protein": {"human": "MYNM...", ...}, "dna": {"human": "ATGT...", ...}}
    """
    data_dir = Path(data_dir)
    out = {"protein": {}, "dna": {}}
    for sp in species:
        out["protein"][sp] = str(read_fasta(data_dir / f"sox2_{sp}_protein.fasta").seq).upper()
        out["dna"][sp] = str(read_fasta(data_dir / f"sox2_{sp}_cds.fasta").seq).upper()
    return out


# ------------------------------------------------------------- bileşim analizi
def base_composition(dna):
    """A, T, G, C sayılarını ve yüzde oranlarını döndürür."""
    counts = Counter(dna)
    n = len(dna)
    return {b: {"count": counts.get(b, 0), "percent": 100 * counts.get(b, 0) / n} for b in BASES}


def gc_content(dna):
    """GC-içeriği yüzdesi. G-C arasında 3, A-T arasında 2 hidrojen bağı vardır;
    GC oranı yüksek DNA ısıya karşı daha kararlıdır."""
    return 100 * (dna.count("G") + dna.count("C")) / len(dna)


def amino_acid_composition(protein):
    """20 amino asidin proteindeki yüzde oranı (stop '*' karakteri sayılmaz)."""
    protein = protein.replace("*", "")
    counts = Counter(protein)
    return {aa: 100 * counts.get(aa, 0) / len(protein) for aa in AMINO_ACIDS}


# --------------------------------------------------------------- mesafeler
def hamming_distance(s1, s2):
    """Eşit uzunluktaki iki dizide farklı karakter sayısı.
    Uzunluklar farklıysa ValueError verir — Hamming indel'i tanımlayamaz."""
    if len(s1) != len(s2):
        raise ValueError("Hamming mesafesi yalnızca eşit uzunluktaki diziler için tanımlıdır.")
    return sum(a != b for a, b in zip(s1, s2))


def levenshtein_distance(s1, s2, return_matrix=False):
    """Levenshtein (edit) mesafesi — dinamik programlama.

    D[i][j] = s1'in ilk i harfini s2'nin ilk j harfine çevirmenin en az maliyeti.
        D[i][0] = i            (i harfi sil)
        D[0][j] = j            (j harf ekle)
        D[i][j] = min( D[i-1][j]   + 1,          # deletion
                       D[i][j-1]   + 1,          # insertion
                       D[i-1][j-1] + (s1[i-1] != s2[j-1]) )   # match(0) / substitution(1)
    Zaman O(n·m). Bellek: sadece iki satır tutarak O(m) yapılabilir;
    küçük örneklerde tabloyu göstermek için tüm matris de döndürülebilir.
    """
    n, m = len(s1), len(s2)
    if return_matrix:
        D = np.zeros((n + 1, m + 1), dtype=int)
        D[:, 0] = np.arange(n + 1)
        D[0, :] = np.arange(m + 1)
        for i in range(1, n + 1):
            for j in range(1, m + 1):
                D[i, j] = min(D[i - 1, j] + 1, D[i, j - 1] + 1,
                              D[i - 1, j - 1] + (s1[i - 1] != s2[j - 1]))
        return int(D[n, m]), D

    # Bellek dostu sürüm: NumPy ile satır satır (uzun diziler için hızlı)
    a = np.frombuffer(s1.encode(), dtype=np.uint8)
    b = np.frombuffer(s2.encode(), dtype=np.uint8)
    prev = np.arange(m + 1)
    for i in range(1, n + 1):
        sub = prev[:-1] + (b != a[i - 1])          # çapraz (match/substitution)
        dele = prev[1:] + 1                        # yukarıdan (deletion)
        cur = np.empty(m + 1, dtype=int)
        cur[0] = i
        best = np.minimum(sub, dele)
        # soldan (insertion) bağımlılığı sıralı olduğu için küçük bir döngü:
        for j in range(1, m + 1):
            v = best[j - 1]
            left = cur[j - 1] + 1
            cur[j] = v if v < left else left
        prev = cur
    return int(prev[m])


def pairwise_distance_table(seqs):
    """Tüm tür çiftleri için Hamming (ortak ilk N pozisyon) ve Levenshtein mesafesi.

    Hamming için diziler eşit uzunlukta olmadığından, ikisinin de sahip olduğu
    ilk N = min(len1, len2) pozisyon karşılaştırılır. Bu, indel olan yerden
    sonraki kaymanın Hamming'i nasıl şişirdiğini göstermek için bilinçli bir seçimdir.
    """
    names = list(seqs)
    rows = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = seqs[names[i]], seqs[names[j]]
            n = min(len(a), len(b))
            ham = hamming_distance(a[:n], b[:n])
            lev = levenshtein_distance(a, b)
            rows.append({
                "pair": f"{names[i]} vs {names[j]}",
                "len_1": len(a), "len_2": len(b),
                "hamming_first_N": ham, "N": n,
                "hamming_percent": round(100 * ham / n, 2),
                "levenshtein": lev,
                "levenshtein_percent": round(100 * lev / max(len(a), len(b)), 2),
            })
    return rows


# --------------------------------------------------------------- grafikler
SPECIES_COLORS = {"human": "#2a6fdb", "mouse": "#e07b39", "zebrafish": "#2e9e6a"}
SPECIES_TR = {"human": "İnsan", "mouse": "Fare", "zebrafish": "Zebra balığı"}


def plot_base_composition(dna_seqs, out_path):
    """Türlere göre A/T/G/C oranları + GC-içeriği çubuk grafiği."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [3, 1.3]})
    x = np.arange(len(BASES))
    w = 0.8 / len(dna_seqs)
    for k, (sp, seq) in enumerate(dna_seqs.items()):
        comp = base_composition(seq)
        ax1.bar(x + k * w - 0.4 + w / 2, [comp[b]["percent"] for b in BASES], w,
                label=SPECIES_TR[sp], color=SPECIES_COLORS[sp])
    ax1.set_xticks(x, BASES)
    ax1.set_ylabel("Oran (%)")
    ax1.set_title("SOX2 CDS — Nükleotid bileşimi")
    ax1.legend(frameon=False)
    ax1.grid(axis="y", alpha=.3)

    gcs = [gc_content(s) for s in dna_seqs.values()]
    bars = ax2.bar([SPECIES_TR[s] for s in dna_seqs], gcs, color=[SPECIES_COLORS[s] for s in dna_seqs])
    for b, v in zip(bars, gcs):
        ax2.text(b.get_x() + b.get_width() / 2, v + 0.5, f"%{v:.1f}", ha="center", fontsize=9)
    ax2.set_ylim(0, max(gcs) + 10)
    ax2.set_title("GC-içeriği")
    ax2.grid(axis="y", alpha=.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_amino_acid_composition(prot_seqs, out_path):
    """20 amino asidin türlere göre yüzde dağılımı."""
    fig, ax = plt.subplots(figsize=(12, 4.2))
    x = np.arange(len(AMINO_ACIDS))
    w = 0.8 / len(prot_seqs)
    for k, (sp, seq) in enumerate(prot_seqs.items()):
        comp = amino_acid_composition(seq)
        ax.bar(x + k * w - 0.4 + w / 2, [comp[a] for a in AMINO_ACIDS], w,
               label=SPECIES_TR[sp], color=SPECIES_COLORS[sp])
    ax.set_xticks(x, AMINO_ACIDS)
    ax.set_ylabel("Oran (%)")
    ax.set_title("SOX2 proteini — Amino asit dağılımı (G, A, S, P zengin bölgeler dikkat çekici)")
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_levenshtein_matrix(s1, s2, D, out_path, title="Levenshtein DP tablosu"):
    """Küçük bir örnek için DP tablosunu sayılarıyla birlikte çizer (sunumda anlatmak için)."""
    fig, ax = plt.subplots(figsize=(0.55 * (len(s2) + 2), 0.55 * (len(s1) + 2)))
    ax.imshow(D, cmap="Blues")
    for i in range(D.shape[0]):
        for j in range(D.shape[1]):
            ax.text(j, i, D[i, j], ha="center", va="center", fontsize=10,
                    color="white" if D[i, j] > D.max() * .6 else "black")
    ax.set_xticks(range(len(s2) + 1), ["-"] + list(s2))
    ax.set_yticks(range(len(s1) + 1), ["-"] + list(s1))
    ax.xaxis.tick_top()
    ax.set_title(f"{title}\n{s1} → {s2}  (mesafe = {D[-1, -1]})", pad=28)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)
