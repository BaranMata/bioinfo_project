"""
alignments.py — GLOBAL / LOKAL HİZALAMA, SKORLAMA MATRİSLERİ ve BOŞLUK CEZALARI
================================================================================
(Bölüm B · Mustafa Temur Turan — Sunum 2. kısım)

Kullanılan araç: Bio.Align.PairwiseAligner (Biopython). Arka planda C ile yazılmış
dinamik programlama çalışır; zaman karmaşıklığı O(n·m).

  * Needleman–Wunsch (GLOBAL, mode="global")
      Dizileri UÇTAN UCA hizalar. Tablo ilk satır/sütunda boşluk cezalarıyla başlar,
      geri izleme (traceback) SAĞ ALT köşeden başlar. Uzunlukları yakın, yakın
      akraba diziler için uygundur → İnsan vs Fare.

  * Smith–Waterman (LOKAL, mode="local")
      Negatif değerler 0'a çekilir; geri izleme tablodaki EN BÜYÜK değerden
      başlar ve 0'a gelince durur. Sonuç: en benzer ALT bölge.
      Uzak akraba diziler / domain arama için uygundur → İnsan vs Zebra balığı,
      İnsan SOX2 vs İnsan SRY (sadece HMG-box ortak).

  * Skorlama matrisleri (protein):
      BLOSUM62 — gerçek, korunmuş blokların hizalamalarından türetilmiş; ~%62 özdeş
                 diziler arasında ölçülmüş. Yakın/orta akrabalık için standart.
      PAM250   — yakın akraba dizilerden (PAM1) türetilip 250 evrimsel birime
                 ekstrapole edilmiş. UZAK akrabalık varsayar; benzer amino asit
                 değişimlerine daha hoşgörülüdür.

  * Boşluk (gap) cezaları:
      Linear : her boşluk karakteri aynı ceza  → g × uzunluk
      Affine : boşluk AÇMA cezası büyük, UZATMA cezası küçük
               → open + extend × (uzunluk − 1)
               Biyolojik gerçeğe yakın: tek bir mutasyon olayı çoğu zaman
               birkaç harfi birden ekler/siler; birçok küçük boşluk yerine
               az sayıda uzun boşluk tercih edilir.

Not — Biopython'da affine ceza: open_gap_score boşluğun İLK karakterinin cezası,
extend_gap_score sonraki her karakterin cezasıdır.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Align
from Bio.Align import substitution_matrices

# İnsan SOX2 HMG-box domaini (UniProt P48431: 41–109, 1 tabanlı). Python'da 0 tabanlı [40, 109)
HMG_BOX_HUMAN_SOX2 = (40, 109)
# İnsan SRY HMG-box domaini (UniProt Q05066: 58–126)
HMG_BOX_HUMAN_SRY = (57, 126)

SPECIES_TR = {"human": "İnsan", "mouse": "Fare", "zebrafish": "Zebra balığı", "sry": "İnsan SRY"}


# --------------------------------------------------------------- hizalayıcı kurulumu
def make_aligner(mode="global", matrix="BLOSUM62", open_gap=-10.0, extend_gap=-0.5,
                 linear_gap=None, match=None, mismatch=None):
    """PairwiseAligner nesnesi hazırlar.

    mode       : "global" (Needleman–Wunsch) veya "local" (Smith–Waterman)
    matrix     : "BLOSUM62", "PAM250", ... (protein için). DNA için None verip match/mismatch kullanın.
    open_gap / extend_gap : affine boşluk cezası (EMBOSS needle/water varsayılanı: −10 / −0.5)
    linear_gap : verilirse affine yerine sabit (linear) ceza kullanılır (open = extend = linear_gap)
    """
    al = Align.PairwiseAligner()
    al.mode = mode
    if matrix is not None:
        al.substitution_matrix = substitution_matrices.load(matrix)
    else:
        al.match_score = match if match is not None else 5      # EDNAFULL benzeri
        al.mismatch_score = mismatch if mismatch is not None else -4
    if linear_gap is not None:
        al.open_gap_score = linear_gap
        al.extend_gap_score = linear_gap
    else:
        al.open_gap_score = open_gap
        al.extend_gap_score = extend_gap
    return al


# --------------------------------------------------------------- hizalama + istatistik
def gap_blocks(alignment):
    """Hizalamadaki boşluk bloklarının uzunluk listesini döndürür (iki dizideki toplam)."""
    blocks = []
    for row in (alignment[0], alignment[1]):
        run = 0
        for ch in row:
            if ch == "-":
                run += 1
            elif run:
                blocks.append(run)
                run = 0
        if run:
            blocks.append(run)
    return blocks


def align_pair(seq1, seq2, aligner, matrix_name=None):
    """İki diziyi hizalar ve özet istatistikleri sözlük olarak döndürür.

    identity %   = özdeş sütun / hizalama uzunluğu (boşluklu sütunlar dahil, EMBOSS tanımı)
    similarity % = pozitif skorlu sütun / hizalama uzunluğu (sadece protein + matris)
    coverage_1 % = hizalamaya giren seq1 harf oranı (lokal hizalamada önemlidir)
    """
    aln = aligner.align(seq1, seq2)[0]
    matrix = substitution_matrices.load(matrix_name) if matrix_name else None
    c = aln.counts(matrix) if matrix is not None else aln.counts()
    length = aln.shape[1]
    blocks = gap_blocks(aln)
    (s1_start, s1_end) = (int(aln.coordinates[0][0]), int(aln.coordinates[0][-1]))
    (s2_start, s2_end) = (int(aln.coordinates[1][0]), int(aln.coordinates[1][-1]))
    res = {
        "score": round(float(aln.score), 2),
        "aln_length": length,
        "identities": c.identities,
        "identity_percent": round(100 * c.identities / length, 2),
        "gaps_total": c.gaps,
        "gap_openings": len(blocks),
        "mean_gap_length": round(float(np.mean(blocks)), 2) if blocks else 0.0,
        "seq1_range": f"{s1_start + 1}-{s1_end}",
        "seq2_range": f"{s2_start + 1}-{s2_end}",
        "coverage_1_percent": round(100 * (s1_end - s1_start) / len(seq1), 1),
        "coverage_2_percent": round(100 * (s2_end - s2_start) / len(seq2), 1),
    }
    if matrix is not None:
        res["similarity_percent"] = round(100 * c.positives / length, 2)
    return aln, res


def save_alignment(aln, stats, path, header):
    """Hizalamayı ve istatistikleri okunur bir .txt dosyasına yazar."""
    with open(path, "w", encoding="utf-8") as f:
        f.write(header + "\n" + "=" * len(header) + "\n")
        for k, v in stats.items():
            f.write(f"{k:22s}: {v}\n")
        f.write("\n" + format(aln) + "\n")


def map_position(aln, pos, from_row=0):
    """from_row dizisindeki bir pozisyonun diğer dizide karşılık geldiği pozisyonu bulur
    (o pozisyon boşluğa denk geliyorsa en yakın sonraki harf)."""
    coords = aln.coordinates
    to_row = 1 - from_row
    for k in range(coords.shape[1] - 1):
        a0, a1 = coords[from_row][k], coords[from_row][k + 1]
        b0, b1 = coords[to_row][k], coords[to_row][k + 1]
        if a0 <= pos < a1:
            return int(b0 + (pos - a0)) if b1 > b0 else int(b0)
    return None


def conservation_profile(aln, ref_len, window=15):
    """Referans dizinin (satır 0) her pozisyonu için 'karşısındaki harf aynı mı' (1/0)
    ve kayan pencere ortalaması. Korunmuş domainler grafikte tepe yapar."""
    same = np.zeros(ref_len)
    covered = np.zeros(ref_len, dtype=bool)
    i = int(aln.coordinates[0][0])
    for a, b in zip(aln[0], aln[1]):
        if a == "-":
            continue
        covered[i] = True
        same[i] = 1.0 if a == b else 0.0
        i += 1
    kernel = np.ones(window) / window
    smooth = np.convolve(same, kernel, mode="same")
    return same, smooth, covered


def codon_position_mismatches(dna_aln):
    """CDS hizalamasında uyumsuzlukların (mismatch) kodon pozisyonlarına (1., 2., 3.) dağılımı.
    Referans: satır 0 (okuma çerçevesi ATG'den başlar). 3. pozisyondaki değişimler çoğunlukla
    sinonimdir (amino asidi değiştirmez) — genetik kodun dejenerasyonu."""
    pos = [0, 0, 0]
    i = int(dna_aln.coordinates[0][0])
    for a, b in zip(dna_aln[0], dna_aln[1]):
        if a == "-":
            continue
        if b != "-" and a != b:
            pos[i % 3] += 1
        i += 1
    return pos


# --------------------------------------------------------------- karşılaştırma tabloları
def compare_matrices(pairs, matrices=("BLOSUM62", "PAM250"), modes=("global", "local"),
                     open_gap=-10.0, extend_gap=-0.5):
    """Her dizi çifti × matris × mod için skor/özdeşlik tablosu (pandas DataFrame).
    pairs: {"İnsan vs Fare": (seq1, seq2), ...}"""
    rows = []
    for pair_name, (s1, s2) in pairs.items():
        for mode in modes:
            for mat in matrices:
                al = make_aligner(mode, mat, open_gap, extend_gap)
                _, st = align_pair(s1, s2, al, mat)
                rows.append({"pair": pair_name, "mode": mode, "matrix": mat, **st})
    return pd.DataFrame(rows)


def compare_gap_models(pairs, gap_settings, matrix="BLOSUM62", mode="global"):
    """Linear ve affine boşluk cezalarının karşılaştırma tablosu.
    gap_settings: [("Linear g=-4", {"linear_gap": -4}), ("Affine -10/-0.5", {"open_gap": -10, "extend_gap": -0.5}), ...]"""
    rows = []
    for pair_name, (s1, s2) in pairs.items():
        for label, kw in gap_settings:
            al = make_aligner(mode, matrix, **kw)
            _, st = align_pair(s1, s2, al, matrix)
            rows.append({"pair": pair_name, "gap_model": label,
                         "model_type": "linear" if "linear_gap" in kw else "affine", **st})
    return pd.DataFrame(rows)


def identity_matrix(seqs, aligner, matrix_name=None):
    """Tüm türler arası global özdeşlik yüzdesi matrisi (evrimsel yakınlık için)."""
    names = list(seqs)
    M = pd.DataFrame(100.0, index=names, columns=names)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            _, st = align_pair(seqs[a], seqs[b], aligner, matrix_name)
            M.loc[a, b] = M.loc[b, a] = st["identity_percent"]
    return M


# --------------------------------------------------------------- grafikler
def plot_matrix_comparison(df, out_path):
    """BLOSUM62 vs PAM250: skor ve özdeşlik/benzerlik yüzdeleri (global ve lokal)."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    colors = {"BLOSUM62": "#2a6fdb", "PAM250": "#d1495b"}
    labels = [f"{p} ({m})" for p, m in df[["pair", "mode"]].drop_duplicates().itertuples(index=False)]
    x = np.arange(len(labels))
    for ax, col, title in zip(axes, ["score", "identity_percent", "similarity_percent"],
                              ["Hizalama skoru (ham)", "Özdeşlik (identity %)", "Benzerlik (similarity %)"]):
        for k, mat in enumerate(["BLOSUM62", "PAM250"]):
            vals = df[df.matrix == mat][col].values
            bars = ax.bar(x + (k - .5) * .38, vals, .38, label=mat, color=colors[mat])
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.0f}" if col == "score" else f"{v:.1f}",
                        ha="center", va="bottom", fontsize=7)
        short = [l.replace("İnsan vs ", "İnsan–").replace("SOX2 vs ", "SOX2–").replace("Zebra b.", "Zebra")
                  .replace(" (", "\n(") for l in labels]
        ax.set_xticks(x, short, fontsize=8)
        ax.set_title(title, fontsize=11)
        ax.grid(axis="y", alpha=.3)
    axes[0].legend(frameon=False)
    fig.suptitle("Skorlama matrisi etkisi — BLOSUM62 vs PAM250 (gap: open −10, extend −0.5)", fontsize=12)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_gap_comparison(df, out_path):
    """Linear vs Affine: boşluk açılış sayısı, ortalama boşluk uzunluğu ve özdeşlik."""
    pairs = df.pair.unique()
    fig, axes = plt.subplots(len(pairs), 3, figsize=(15, 3.6 * len(pairs)), squeeze=False)
    for r, pair in enumerate(pairs):
        sub = df[df.pair == pair]
        colors = ["#8c8c8c" if t == "linear" else "#2e9e6a" for t in sub.model_type]
        for ax, col, title in zip(axes[r], ["gap_openings", "mean_gap_length", "identity_percent"],
                                  ["Boşluk bloğu (gap opening) sayısı", "Ortalama boşluk uzunluğu",
                                   "Özdeşlik (%)"]):
            bars = ax.bar(sub.gap_model, sub[col], color=colors)
            for b, v in zip(bars, sub[col]):
                ax.text(b.get_x() + b.get_width() / 2, v, f"{v:g}", ha="center", va="bottom", fontsize=8)
            ax.set_title(f"{pair} — {title}", fontsize=10)
            ax.tick_params(axis="x", labelsize=7, rotation=25)
            ax.grid(axis="y", alpha=.3)
    fig.suptitle("Boşluk cezası modeli — gri: Linear, yeşil: Affine (BLOSUM62, global)", fontsize=12)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_conservation(profiles, ref_len, out_path, domain=HMG_BOX_HUMAN_SOX2, window=15):
    """İnsan SOX2 boyunca diğer türlerle özdeşlik profili; HMG-box gölgeli."""
    fig, ax = plt.subplots(figsize=(12, 4))
    ax.axvspan(domain[0] + 1, domain[1], color="#f4c542", alpha=.3, label="HMG-box (41–109)")
    col = {"mouse": "#e07b39", "zebrafish": "#2e9e6a", "sry": "#7b4fd6"}
    pos = np.arange(1, ref_len + 1)
    for sp, (same, smooth, covered) in profiles.items():
        y = np.where(covered, smooth * 100, np.nan)
        ax.plot(pos, y, lw=1.8, color=col.get(sp, "k"), label=f"İnsan vs {SPECIES_TR[sp]}")
    ax.set_xlim(1, ref_len)
    ax.set_ylim(0, 105)
    ax.set_xlabel("İnsan SOX2 amino asit pozisyonu")
    ax.set_ylabel(f"Özdeşlik (%), {window} aa kayan pencere")
    ax.set_title("SOX2 boyunca korunmuşluk profili — HMG-box neredeyse %100 korunmuş")
    ax.legend(frameon=True, framealpha=.9, loc="lower right", fontsize=9)
    ax.grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_identity_heatmaps(prot_M, dna_M, out_path):
    """Protein ve DNA özdeşlik matrislerini yan yana ısı haritası olarak çizer."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), gridspec_kw={"wspace": 0.35})
    for ax, M, title in zip(axes, [prot_M, dna_M], ["Protein özdeşliği (%)", "DNA (CDS) özdeşliği (%)"]):
        im = ax.imshow(M.values, cmap="YlGnBu", vmin=50, vmax=100)
        names = [SPECIES_TR.get(n, n).replace("Zebra balığı", "Zebra b.") for n in M.index]
        ax.set_xticks(range(len(names)), names)
        ax.set_yticks(range(len(names)), names)
        for i in range(len(names)):
            for j in range(len(names)):
                v = M.values[i, j]
                ax.text(j, i, f"{v:.1f}", ha="center", va="center",
                        color="white" if v > 85 else "black", fontsize=11)
        ax.set_title(title)
    fig.colorbar(im, ax=axes, shrink=.8)
    fig.suptitle("Türler arası global hizalama özdeşliği (Needleman–Wunsch)", fontsize=12)
    fig.savefig(out_path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_divergence_ladder(df, out_path):
    """B7: İnsan SOX2 ile özdeşlik (%) — ortak atadan ayrışma süresine (milyon yıl) karşı."""
    fig, ax = plt.subplots(figsize=(9.5, 5))
    series = [("hmg_box_identity", "HMG-box (protein)", "#c9a227", "s"),
              ("protein_identity", "Protein (tüm dizi)", "#2a6fdb", "o"),
              ("outside_hmg_identity", "HMG-box dışı (protein)", "#7b4fd6", "^"),
              ("dna_identity", "DNA (CDS)", "#d1495b", "D")]
    x = df["divergence_mya"].to_numpy()
    for col, label, color, marker in series:
        ax.plot(x, df[col], marker=marker, ms=7, lw=2, color=color, label=label)
    for xi, name, y in zip(x, df["species"], df["dna_identity"]):
        ax.annotate(name, (xi, y), textcoords="offset points", xytext=(0, -18),
                    ha="center", fontsize=9, color="#333")
    ax.set_xlim(0, 470)
    ax.set_ylim(75, 102)
    ax.set_xlabel("İnsan ile ortak atadan ayrışma (milyon yıl önce, TimeTree)")
    ax.set_ylabel("İnsan SOX2 ile özdeşlik (%)")
    ax.set_title("Evrimsel mesafe arttıkça özdeşlik düşüyor — HMG-box korunuyor")
    ax.grid(alpha=.3)
    ax.legend(loc="lower left", fontsize=9, framealpha=.9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)
