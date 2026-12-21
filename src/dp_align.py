"""
dp_align.py — NEEDLEMAN–WUNSCH ve SMITH–WATERMAN'IN SIFIRDAN UYGULAMASI
=======================================================================
(Bölüm B · Mustafa Temur Turan)

Bu modül hizalama algoritmalarını kütüphane kullanmadan, NumPy ile yazar.
Biopython yalnızca skorlama matrisinin SAYILARINI (BLOSUM62/PAM250 tablosu)
okumak için kullanılır; dinamik programlama ve geri izleme tamamen buradadır.
Sonuçlar alignments.py içindeki Biopython PairwiseAligner ile karşılaştırılarak
doğrulanır (main.py → B6).

Afin boşluk cezası için Gotoh (1982) algoritması: üç DP matrisi
    M[i,j] : a_i ile b_j hizalı (eşleşme/uyumsuzluk) biterse en iyi skor
    X[i,j] : a_i bir boşluğa karşı hizalı biterse (b'de boşluk, dikey hareket)
    Y[i,j] : b_j bir boşluğa karşı hizalı biterse (a'da boşluk, yatay hareket)

    M[i,j] = s(a_i, b_j) + max( M[i-1,j-1], X[i-1,j-1], Y[i-1,j-1] )      (+ 0 seçeneği lokal modda)
    X[i,j] = max( M[i-1,j] + o, X[i-1,j] + e, Y[i-1,j] + o )
    Y[i,j] = max( M[i,j-1] + o, Y[i,j-1] + e, X[i,j-1] + o )

    o = boşluk açma skoru (ilk boşluk karakteri), e = uzatma skoru (sonrakiler)
    Uzunluğu L olan boşluğun skoru: o + (L-1)·e     (Biopython ile aynı tanım)
    Doğrusal (linear) ceza, o = e özel durumudur.

Global (NW): ilk satır/sütun boşluk cezalarıyla başlar, geri izleme (n,m)'den başlar.
Lokal  (SW): M'ye 0 seçeneği eklenir (hizalama her yerde yeniden başlayabilir),
             geri izleme M'nin en büyük hücresinden başlar ve 0'a gelince durur.

Hız: M ve X yalnızca bir ÖNCEKİ satıra bağlı → satır boyunca vektörel hesaplanır.
Y aynı satırdaki SOL hücreye bağlıdır; bunu da kümülatif maksimum ile vektörleştiriyoruz:
    Y[i,j] = max_{k<j} ( H[i,k] + o + (j-1-k)·e ),  H = max(M, X)
           = o + (j-1)·e + max_{k<j} ( H[i,k] - k·e )   → np.maximum.accumulate
Böylece 960×954'lük DNA tablosu bile saniyenin altında dolar. Zaman O(n·m), bellek O(n·m).
"""

import numpy as np

NEG = -1e18


def score_table(seq_a, seq_b, matrix=None, match=None, mismatch=None):
    """S[i, j] = s(a_i, b_j). matrix: Biopython substitution matrix nesnesi (sadece sayı tablosu)."""
    if matrix is not None:
        alpha = matrix.alphabet
        idx = {c: k for k, c in enumerate(alpha)}
        full = np.array(matrix, dtype=float)
        ia = np.array([idx[c] for c in seq_a])
        ib = np.array([idx[c] for c in seq_b])
        return full[np.ix_(ia, ib)]
    a = np.frombuffer(seq_a.encode(), dtype=np.uint8)[:, None]
    b = np.frombuffer(seq_b.encode(), dtype=np.uint8)[None, :]
    return np.where(a == b, float(match), float(mismatch))


def fill(seq_a, seq_b, S, open_gap, extend_gap, local=False):
    """Gotoh DP tablolarını doldurur. Döner: M, X, Y  (boyut (n+1)×(m+1))."""
    n, m = len(seq_a), len(seq_b)
    o, e = float(open_gap), float(extend_gap)
    M = np.full((n + 1, m + 1), NEG)
    X = np.full((n + 1, m + 1), NEG)
    Y = np.full((n + 1, m + 1), NEG)
    M[0, 0] = 0.0
    if not local:
        X[1:, 0] = o + e * np.arange(n)          # a'nın ilk i harfi boşluğa karşı
        Y[0, 1:] = o + e * np.arange(m)          # b'nin ilk j harfi boşluğa karşı
    ks = np.arange(m + 1, dtype=float)
    for i in range(1, n + 1):
        prev_best = np.maximum(np.maximum(M[i - 1, :-1], X[i - 1, :-1]), Y[i - 1, :-1])
        if local:
            prev_best = np.maximum(prev_best, 0.0)   # SW: her yerden yeniden başla
        M[i, 1:] = S[i - 1] + prev_best
        X[i, 1:] = np.maximum(np.maximum(M[i - 1, 1:] + o, X[i - 1, 1:] + e), Y[i - 1, 1:] + o)
        # Y: aynı satırda soldan gelen boşluk — kümülatif maksimum ile
        H = np.maximum(M[i], X[i])                    # boşluğu açabilecek durumlar
        cand = H[:-1] - ks[:-1] * e                   # k = 0..m-1
        run = np.maximum.accumulate(cand)             # max_{k<=j-1}
        Y[i, 1:] = o + (ks[1:] - 1) * e + run
        # (Y→Y uzatma bu formülde zaten var; Y'den açılan tekrar boşluk o kadar iyi olamaz)
    return M, X, Y


def traceback(seq_a, seq_b, S, M, X, Y, open_gap, extend_gap, local=False):
    """Geri izleme: hizalanmış iki satırı ve başlangıç/bitiş koordinatlarını döndürür."""
    o, e = float(open_gap), float(extend_gap)
    n, m = len(seq_a), len(seq_b)
    T = {"M": M, "X": X, "Y": Y}
    if local:
        i, j = np.unravel_index(np.argmax(M), M.shape)
        state = "M"
    else:
        i, j = n, m
        state = max("MXY", key=lambda s: T[s][n, m])
    end = (int(i), int(j))
    top, bot = [], []
    eq = lambda u, v: abs(u - v) < 1e-6
    while i > 0 or j > 0:
        if state == "M":
            if i == 0 or j == 0:
                break
            cur = M[i, j] - S[i - 1, j - 1]          # önceki hücreden gelen değer
            top.append(seq_a[i - 1]); bot.append(seq_b[j - 1])
            if (local and eq(cur, 0.0)) or (i == 1 and j == 1):
                i, j = i - 1, j - 1                   # SW: 0'dan başladı / NW: (0,0)'a ulaştı
                break
            nxt = next(s for s in "MXY" if eq(T[s][i - 1, j - 1], cur))
            i, j, state = i - 1, j - 1, nxt
        elif state == "X":
            v = X[i, j]
            top.append(seq_a[i - 1]); bot.append("-")
            if not local and j == 0:
                i -= 1
                continue
            if eq(v, M[i - 1, j] + o):
                state = "M"
            elif eq(v, X[i - 1, j] + e):
                state = "X"
            else:
                state = "Y"
            i -= 1
        else:  # Y
            v = Y[i, j]
            top.append("-"); bot.append(seq_b[j - 1])
            if not local and i == 0:
                j -= 1
                continue
            if eq(v, M[i, j - 1] + o):
                state = "M"
            elif eq(v, Y[i, j - 1] + e):
                state = "Y"
            else:
                state = "X"
            j -= 1
        if not local and i == 0 and j == 0:
            break
    start = (int(i), int(j))
    return "".join(reversed(top)), "".join(reversed(bot)), start, end


def align(seq_a, seq_b, mode="global", matrix=None, open_gap=-10.0, extend_gap=-0.5,
          match=None, mismatch=None):
    """Tam hizalama. mode: 'global' (NW) veya 'local' (SW).
    Döner: sözlük (score, aligned_a, aligned_b, start, end, identity_percent, gap_openings, ...)."""
    local = mode == "local"
    S = score_table(seq_a, seq_b, matrix, match, mismatch)
    M, X, Y = fill(seq_a, seq_b, S, open_gap, extend_gap, local)
    if local:
        score = float(M.max())
    else:
        score = float(max(M[-1, -1], X[-1, -1], Y[-1, -1]))
    ta, tb, start, end = traceback(seq_a, seq_b, S, M, X, Y, open_gap, extend_gap, local)
    return {"score": score, "aligned_a": ta, "aligned_b": tb,
            "a_range": f"{start[0] + 1}-{end[0]}", "b_range": f"{start[1] + 1}-{end[1]}",
            **alignment_stats(ta, tb), "rescored": rescore(ta, tb, matrix, match, mismatch,
                                                           open_gap, extend_gap)}


def alignment_stats(ta, tb):
    L = len(ta)
    ident = sum(x == y and x != "-" for x, y in zip(ta, tb))
    gaps = sum(x == "-" or y == "-" for x, y in zip(ta, tb))
    openings = 0
    for row in (ta, tb):
        prev = False
        for c in row:
            if c == "-" and not prev:
                openings += 1
            prev = c == "-"
    return {"aln_length": L, "identities": ident, "identity_percent": round(100 * ident / L, 2),
            "gaps_total": gaps, "gap_openings": openings}


def rescore(ta, tb, matrix, match, mismatch, o, e):
    """Bulunan hizalamanın skorunu satırlardan BAĞIMSIZ olarak yeniden hesaplar (traceback kontrolü)."""
    s = 0.0
    in_a = in_b = False
    for x, y in zip(ta, tb):
        if x == "-":
            s += e if in_a else o
            in_a, in_b = True, False
        elif y == "-":
            s += e if in_b else o
            in_a, in_b = False, True
        else:
            s += (matrix[x][y] if matrix is not None else (match if x == y else mismatch))
            in_a = in_b = False
    return float(s)


# ----------------------------------------------------------------- ders örneği (küçük tablo)
def simple_table(seq_a, seq_b, match=1, mismatch=-1, gap=-1, local=False):
    """Doğrusal cezalı klasik NW/SW tablosu + ok yönleri (derste elle çözülen sürüm).
    Döner: F (tam tablo), path (geri izleme hücreleri), aligned_a, aligned_b, score."""
    n, m = len(seq_a), len(seq_b)
    F = np.zeros((n + 1, m + 1), dtype=int)
    if not local:
        F[:, 0] = gap * np.arange(n + 1)
        F[0, :] = gap * np.arange(m + 1)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = F[i - 1, j - 1] + (match if seq_a[i - 1] == seq_b[j - 1] else mismatch)
            F[i, j] = max(d, F[i - 1, j] + gap, F[i, j - 1] + gap, 0 if local else -10 ** 9)
    if local:
        i, j = np.unravel_index(np.argmax(F), F.shape)
    else:
        i, j = n, m
    score = int(F[i, j])
    path, ta, tb = [(int(i), int(j))], [], []
    while (i > 0 or j > 0) and not (local and F[i, j] == 0):
        s = match if i > 0 and j > 0 and seq_a[i - 1] == seq_b[j - 1] else mismatch
        if i > 0 and j > 0 and F[i, j] == F[i - 1, j - 1] + s:
            ta.append(seq_a[i - 1]); tb.append(seq_b[j - 1]); i, j = i - 1, j - 1
        elif i > 0 and F[i, j] == F[i - 1, j] + gap:
            ta.append(seq_a[i - 1]); tb.append("-"); i -= 1
        else:
            ta.append("-"); tb.append(seq_b[j - 1]); j -= 1
        path.append((int(i), int(j)))
    return F, path, "".join(reversed(ta)), "".join(reversed(tb)), score


def plot_simple_table(seq_a, seq_b, F, path, title, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n, m = F.shape
    fig, ax = plt.subplots(figsize=(0.62 * m + 1.4, 0.55 * n + 1.2))
    on = set(path)
    for i in range(n):
        for j in range(m):
            ax.add_patch(plt.Rectangle((j, i), 1, 1, fc="#F4B183" if (i, j) in on else "white",
                                       ec="#9AA3B5", lw=0.6))
            ax.text(j + 0.5, i + 0.5, str(F[i, j]), ha="center", va="center", fontsize=10)
    ax.set_xlim(0, m); ax.set_ylim(n, 0)
    ax.set_xticks(np.arange(m) + 0.5, ["-"] + list(seq_b))
    ax.set_yticks(np.arange(n) + 0.5, ["-"] + list(seq_a))
    ax.xaxis.tick_top(); ax.tick_params(length=0, labelsize=11)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(title, fontsize=11, pad=24)
    fig.tight_layout()
    fig.savefig(out_path, dpi=160)
    plt.close(fig)
