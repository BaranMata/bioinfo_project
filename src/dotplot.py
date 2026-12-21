"""
dotplot.py — DOT PLOT MATRİSİ ve GÜRÜLTÜ FİLTRELEME
=====================================================
(Bölüm A · Baran Asar — Sunum 1. kısım)

Dot plot nedir?
  Bir dizi yatay (x), diğeri dikey (y) eksene yazılır. i. ve j. karakterler
  aynıysa (i, j) hücresine nokta konur. Benzer bölgeler köşegen çizgi olarak görünür.

Okuma rehberi:
  * Ana köşegen boyunca kesintisiz çizgi   → diziler o bölgede korunmuş (benzer)
  * Köşegenin yana kayması                  → kayma noktasında insertion/deletion (indel)
  * Ana köşegene paralel ek çizgiler         → tekrar (repeat) bölgeleri
  * Ters yönde (sağ üstten sol alta) çizgi   → ters tekrar / inversiyon
  * Rastgele dağılmış tekil noktalar         → gürültü (şans eseri eşleşmeler)

Kayan pencere (sliding window, W) ve eşik (threshold, T):
  DNA'da sadece 4 harf olduğu için iki rastgele harfin aynı olma olasılığı 1/4'tür;
  W=1 grafiği gürültüyle dolar. Filtrede, (i, j)'den başlayan W uzunluğundaki
  köşegen pencerede EN AZ T eşleşme varsa nokta konur:

        S[i, j] = Σ_{k=0}^{W-1}  [ x[i+k] == y[j+k] ]       nokta ⇔  S[i, j] ≥ T

  W büyüdükçe rastgele noktalar kaybolur, gerçek korunmuş bölgeler kalır;
  ama çok büyük W/T kısa benzerlikleri de siler (hassasiyet kaybı).
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# --------------------------------------------------------------- hesaplama
def match_matrix(seq_y, seq_x):
    """Ham eşleşme matrisi: M[i, j] = 1 ⇔ seq_y[i] == seq_x[j]  (W = 1 dot plot).
    NumPy yayınlama (broadcasting) ile döngüsüz hesaplanır."""
    y = np.frombuffer(seq_y.encode(), dtype=np.uint8)
    x = np.frombuffer(seq_x.encode(), dtype=np.uint8)
    return (y[:, None] == x[None, :]).astype(np.uint8)


def windowed_dotplot(seq_y, seq_x, window=1, threshold=None):
    """Kayan pencere + eşik filtreli dot plot matrisi döndürür.

    window    : W, köşegen boyunca bakılan karakter sayısı
    threshold : T, noktanın konması için gereken en az eşleşme (varsayılan: W, yani tam eşleşme)

    Uygulama: M'nin k kadar kaydırılmış kopyalarını toplayarak her başlangıç
    hücresi için pencere toplamını O(W·n·m) sürede bulur. Nokta pencerenin
    ORTASINA yerleştirilir, böylece çizgiler eksenlerle hizalı kalır.
    """
    if threshold is None:
        threshold = window
    M = match_matrix(seq_y, seq_x)
    n, m = M.shape
    if window == 1:
        return M.astype(bool)
    h, w = n - window + 1, m - window + 1
    S = np.zeros((h, w), dtype=np.int16)
    for k in range(window):
        S += M[k:k + h, k:k + w]
    out = np.zeros((n, m), dtype=bool)
    c = window // 2
    out[c:c + h, c:c + w] = S >= threshold
    return out


def diagonal_profile(dots):
    """Her köşegen kayması (offset = j - i) için nokta sayısı.
    En yoğun köşegenler gerçek hizalanma yollarını gösterir."""
    n, m = dots.shape
    offsets = np.arange(-(n - 1), m)
    counts = np.array([np.trace(dots, offset=o) for o in offsets])
    return offsets, counts


def detect_indel_shifts(dots, min_run=15):
    """Uzun köşegen parçalarını bulur ve ana köşegenin nereden kaydığını raporlar.

    Her köşegen boyunca en az `min_run` uzunluğunda kesintisiz nokta dizileri
    'segment' kabul edilir. Ardışık iki büyük segmentin offset farkı ≠ 0 ise
    arada bir indel vardır (offset farkı kadar harf eklenmiş/silinmiş).
    Dönüş: segment listesi [(y_başlangıç, x_başlangıç, uzunluk, offset), ...]
    """
    n, m = dots.shape
    segments = []
    for off in range(-(n - 1), m):
        d = np.diagonal(dots, offset=off).astype(np.int8)
        if d.sum() < min_run:
            continue
        padded = np.concatenate([[0], d, [0]])
        edges = np.diff(padded)
        starts, ends = np.where(edges == 1)[0], np.where(edges == -1)[0]
        for s, e in zip(starts, ends):
            if e - s >= min_run:
                y0 = s + max(0, -off)
                x0 = s + max(0, off)
                segments.append((int(y0), int(x0), int(e - s), int(off)))
    segments.sort()
    return segments


def main_path_shifts(segments):
    """Segmentleri y eksenine göre sıralayıp ana yol üzerindeki offset değişimlerini verir.
    Kısa yan segmentleri (tekrarlar) atlamak için açgözlü (greedy) bir zincir kurar."""
    chain, last_end_y = [], -1
    for y0, x0, L, off in sorted(segments, key=lambda s: (s[0], -s[2])):
        if y0 >= last_end_y - 5:                 # küçük örtüşmelere izin ver
            chain.append((y0, x0, L, off))
            last_end_y = y0 + L
    shifts = []
    for a, b in zip(chain, chain[1:]):
        if a[3] != b[3]:
            shifts.append({"y_pos": b[0], "x_pos": b[1], "offset_change": b[3] - a[3],
                           "type": "insertion (x dizisinde fazla)" if b[3] > a[3]
                           else "deletion (x dizisinde eksik)"})
    return chain, shifts


# --------------------------------------------------------------- çizim
def _draw(ax, dots, title, label_x, label_y, marker_size, region=None):
    ys, xs = np.nonzero(dots)
    ax.scatter(xs, ys, s=marker_size, c="black", marker="s", linewidths=0)
    ax.set_xlim(-0.5, dots.shape[1] - 0.5)
    ax.set_ylim(dots.shape[0] - 0.5, -0.5)            # y ekseni yukarıdan aşağı
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel(label_x, fontsize=8)
    ax.set_ylabel(label_y, fontsize=8)
    ax.tick_params(labelsize=7)
    if region is not None:                              # ör. HMG-box bölgesini işaretle
        (y0, y1), (x0, x1), name = region
        ax.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False,
                                   ec="#d62728", lw=1.2, ls="--"))
        ax.text(x1, y0, f" {name}", color="#d62728", fontsize=7, va="bottom")


def plot_window_comparison(seq_y, seq_x, settings, out_path, label_y, label_x,
                           suptitle, region=None):
    """Aynı dizi çifti için birden fazla (W, T) ayarını yan yana çizer.
    settings: [(W, T), ...]   ör. [(1,1), (3,3), (5,4), (7,5)]
    Dönüş: her ayar için nokta sayısı (gürültü azalmasını sayıyla göstermek için)."""
    fig, axes = plt.subplots(1, len(settings), figsize=(4.1 * len(settings), 4.6))
    # Nokta boyutu: panel ~3.5 inç ≈ 250 pt; hücre başına (250/n)² pt² alan, en az 0.8 (görünür kalsın)
    size = max(0.8, (250 / max(len(seq_x), len(seq_y))) ** 2)
    counts = []
    for ax, (W, T) in zip(np.atleast_1d(axes), settings):
        dots = windowed_dotplot(seq_y, seq_x, W, T)
        n_dots = int(dots.sum())
        counts.append({"W": W, "T": T, "dots": n_dots,
                       "density_percent": round(100 * n_dots / dots.size, 2)})
        _draw(ax, dots, f"W={W}, T={T}\n{n_dots:,} nokta (%{100 * n_dots / dots.size:.1f})".replace(",", "."),
              label_x, label_y, size, region)
    fig.suptitle(suptitle, fontsize=12, y=0.99)
    fig.tight_layout()
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    return counts


def plot_single(seq_y, seq_x, W, T, out_path, label_y, label_x, title,
                region=None, zoom=None, annotate_shifts=None):
    """Tek bir dot plot (isteğe bağlı yakınlaştırma ve indel kayması işaretleri ile)."""
    dots = windowed_dotplot(seq_y, seq_x, W, T)
    if zoom:
        (y0, y1), (x0, x1) = zoom
        sub = np.zeros_like(dots)
        sub[y0:y1, x0:x1] = dots[y0:y1, x0:x1]
        dots_to_draw = sub
    else:
        dots_to_draw = dots
    fig, ax = plt.subplots(figsize=(6.2, 6.2))
    size = 6 if zoom else max(1.0, (380 / max(len(seq_x), len(seq_y))) ** 2)
    _draw(ax, dots_to_draw, title, label_x, label_y, size, region)
    if zoom:
        ax.set_xlim(zoom[1][0] - .5, zoom[1][1] - .5)
        ax.set_ylim(zoom[0][1] - .5, zoom[0][0] - .5)
    for s in annotate_shifts or []:
        ax.annotate(f"indel ({s['offset_change']:+d})", (s["x_pos"], s["y_pos"]),
                    xytext=(s["x_pos"] + 15, s["y_pos"] - 25), color="#d62728", fontsize=8,
                    arrowprops=dict(arrowstyle="->", color="#d62728"))
    fig.tight_layout()
    fig.savefig(out_path, dpi=170)
    plt.close(fig)
    return dots
