"""
app.py — SOX2 projesi için tarayıcı arayüzü (Streamlit)
=======================================================
Başlatmak için:
    streamlit run app.py

Arayüz yalnızca src/ altındaki mevcut fonksiyonları çağırır; hesaplamaların
hepsi main.py ve demo.py ile aynı koddan gelir. Hiçbir dosyaya yazmaz.

Sekmeler:
    1. Veri seti          — dizi uzunlukları, baz bileşimi, GC, amino asit dağılımı   [A]
    2. Mesafeler          — Hamming + Levenshtein, DP tablosu (serbest giriş)         [A]
    3. Dot plot           — W / T ayarlı dot plot ve indel (köşegen kayması) tespiti  [A]
    4. NW / SW tablosu    — ders örneği DP tablosu + geri izleme yolu                 [B]
    5. Gerçek veri hizalama — kendi NW/SW (Gotoh) uygulamamız vs Biopython            [B]
    6. Proje çıktıları    — main.py'nin outputs/ klasörüne kaydettiği grafikler
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import streamlit as st

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import sequence_stats as ss   # noqa: E402
import dotplot as dp          # noqa: E402
import dp_align as dpa        # noqa: E402

DATA = ROOT / "data"
OUTPUTS = ROOT / "outputs"
SPECIES_TR = {"human": "İnsan", "mouse": "Fare", "zebrafish": "Zebra balığı"}
HMG_BOX = (40, 109)            # insan SOX2'de HMG-box (0 tabanlı başlangıç, bitiş)

st.set_page_config(page_title="SOX2 Dizi Hizalama", layout="wide")


# ------------------------------------------------------------------ veri
@st.cache_data
def load_data():
    data = ss.load_dataset(DATA)
    data["sry"] = str(ss.read_fasta(DATA / "sry_human_protein.fasta").seq).upper()
    return data


def alignment_text(ta, tb, width=60, limit=None):
    """Hizalamayı 60'lık satırlar halinde, eşleşmeleri '|' ile gösteren metne çevirir."""
    end = len(ta) if limit is None else min(len(ta), limit)
    blocks = []
    for k in range(0, end, width):
        x, y = ta[k:k + width], tb[k:k + width]
        mid = "".join("|" if p == q and p != "-" else " " for p, q in zip(x, y))
        blocks.append(f"{x}\n{mid}\n{y}")
    return "\n\n".join(blocks)


SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def _labels(seq):
    """Tablo başlıkları: '-' ve harf + alt simge konum (C₁, A₂ ...). Aynı harf tekrar
    edebildiği için konum eklenir; tablo görünümü benzersiz sütun adı ister."""
    return ["-"] + [f"{c}{str(i).translate(SUB)}" for i, c in enumerate(seq, 1)]


def dp_table_frame(a, b, F):
    return pd.DataFrame(np.asarray(F), index=_labels(a), columns=_labels(b))


def highlight_path(df, path):
    on = set(path)
    styles = pd.DataFrame("", index=df.index, columns=df.columns)
    for i, j in on:
        styles.iat[i, j] = "background-color: #F4B183; font-weight: bold"
    return df.style.apply(lambda _: styles, axis=None)


try:
    DATASET = load_data()
except FileNotFoundError:
    st.error("data/ klasöründe FASTA dosyaları yok. Önce `python src/fetch_data.py` çalıştırın.")
    st.stop()
PROT, DNA, SRY = DATASET["protein"], DATASET["dna"], DATASET["sry"]

st.title("SOX2 Dizi Karşılaştırma")
st.caption("Dot plot ve dinamik programlama (Needleman–Wunsch, Smith–Waterman) ile "
           "İnsan, Fare ve Zebra balığı SOX2 karşılaştırması")

tabs = st.tabs(["Veri seti", "Mesafeler", "Dot plot", "NW / SW tablosu",
                "Gerçek veri hizalama", "Proje çıktıları"])

# ------------------------------------------------------------------ 1. veri seti
with tabs[0]:
    st.subheader("Diziler ve temel istatistikler")
    rows = []
    for sp in ("human", "mouse", "zebrafish"):
        comp = ss.base_composition(DNA[sp])
        rows.append({"Tür": SPECIES_TR[sp], "CDS (nt)": len(DNA[sp]), "Protein (aa)": len(PROT[sp]),
                     **{f"{b} %": round(comp[b]["percent"], 2) for b in ss.BASES},
                     "GC %": round(ss.gc_content(DNA[sp]), 2)})
    rows.append({"Tür": "İnsan SRY (kontrol)", "CDS (nt)": None, "Protein (aa)": len(SRY)})
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")

    aa = pd.DataFrame({SPECIES_TR[sp]: ss.amino_acid_composition(PROT[sp])
                       for sp in ("human", "mouse", "zebrafish")})
    st.markdown("**Amino asit dağılımı (%)**")
    st.bar_chart(aa, stack=False, height=320)

    sp = st.selectbox("Diziyi göster", ["human", "mouse", "zebrafish"],
                      format_func=lambda s: SPECIES_TR[s])
    c1, c2 = st.columns(2)
    c1.text_area("Protein", PROT[sp], height=160, disabled=True)
    c2.text_area("CDS (DNA)", DNA[sp], height=160, disabled=True)

# ------------------------------------------------------------------ 2. mesafeler
with tabs[1]:
    st.subheader("Hamming ve Levenshtein mesafesi")
    c1, c2 = st.columns(2)
    s1 = c1.text_input("Dizi 1", "CACGTTA").strip().upper()
    s2 = c2.text_input("Dizi 2", "CACTTA").strip().upper()
    if s1 and s2:
        if len(s1) > 40 or len(s2) > 40:
            st.warning("Tabloyu okunur tutmak için en fazla 40 harf girin.")
        else:
            try:
                ham = str(ss.hamming_distance(s1, s2))
            except ValueError:
                ham = "tanımsız (uzunluklar farklı)"
            lev, D = ss.levenshtein_distance(s1, s2, return_matrix=True)
            m1, m2 = st.columns(2)
            m1.metric("Hamming", ham)
            m2.metric("Levenshtein", lev)
            st.markdown("**DP tablosu** · D[i][j] = ilk i harfi ilk j harfe çevirmenin en az maliyeti")
            st.dataframe(dp_table_frame(s1, s2, D), width="content")

    st.divider()
    st.markdown("**Gerçek veri: tür çiftleri** (Hamming ortak ilk N pozisyonda, Levenshtein tüm dizide)")
    kind = st.radio("Dizi türü", ["protein", "dna"], horizontal=True,
                    format_func=lambda k: "Protein" if k == "protein" else "DNA (CDS)")
    seqs = PROT if kind == "protein" else DNA
    if st.button("Hesapla", key="dist_real"):
        out = []
        for a, b in (("human", "mouse"), ("human", "zebrafish"), ("mouse", "zebrafish")):
            x, y = seqs[a], seqs[b]
            n = min(len(x), len(y))
            h = ss.hamming_distance(x[:n], y[:n])
            lev = ss.levenshtein_distance(x, y)
            out.append({"Çift": f"{SPECIES_TR[a]} – {SPECIES_TR[b]}", "Hamming (ilk N)": h,
                        "Hamming %": round(100 * h / n, 2), "Levenshtein": lev,
                        "Levenshtein %": round(100 * lev / max(len(x), len(y)), 2)})
        st.dataframe(pd.DataFrame(out), hide_index=True, width="stretch")

# ------------------------------------------------------------------ 3. dot plot
with tabs[2]:
    st.subheader("Dot plot: kayan pencere (W) ve eşik (T)")
    c1, c2, c3, c4 = st.columns(4)
    kind = c1.radio("Dizi türü", ["protein", "dna"], key="dp_kind",
                    format_func=lambda k: "Protein" if k == "protein" else "DNA (CDS)")
    other = c2.radio("İnsan ile karşılaştır", ["mouse", "zebrafish"],
                     format_func=lambda s: SPECIES_TR[s])
    W = c3.slider("Pencere W", 1, 15, 5 if kind == "protein" else 7)
    # Varsayılan T, main.py'deki ayarlarla aynı: protein (1,1) (3,2) (5,3) (7,4), DNA T = W.
    if W == 1:                 # kaydırıcı min = max kabul etmez; W=1'de T zaten yalnızca 1 olabilir
        T = 1
        c4.slider("Eşik T", 1, 2, 1, disabled=True, key="t_fixed")
    else:
        T = c4.slider("Eşik T", 1, W, W // 2 + 1 if kind == "protein" else W)
    seqs = PROT if kind == "protein" else DNA
    y, x = seqs["human"], seqs[other]

    t0 = time.perf_counter()
    dots = dp.windowed_dotplot(y, x, W, T)
    ms = 1000 * (time.perf_counter() - t0)
    if kind == "protein":
        segs = dp.detect_indel_shifts(dp.windowed_dotplot(y, x, 5, 3), min_run=10)
    else:
        segs = dp.detect_indel_shifts(dp.windowed_dotplot(y, x, 11, 9), min_run=30)
    _, shifts = dp.main_path_shifts(segs)

    left, right = st.columns([3, 2])
    with left:
        fig, ax = plt.subplots(figsize=(6.4, 6.4))
        n = max(len(y), len(x))
        iy, ix = np.nonzero(dots)
        ax.scatter(ix, iy, s=max(0.8, (250 / n) ** 2), c="#14213D", marker="s", lw=0)
        ax.set_xlim(0, len(x)); ax.set_ylim(len(y), 0)
        if kind == "protein":
            y0, y1 = HMG_BOX
            ax.add_patch(plt.Rectangle((y0, y0), y1 - y0, y1 - y0, fill=False,
                                       ec="#d62728", lw=1.2, ls="--"))
            ax.text(y1, y0, " HMG-box", color="#d62728", fontsize=8, va="bottom")
        ax.set_xlabel(f"{SPECIES_TR[other]} SOX2"); ax.set_ylabel("İnsan SOX2")
        n_dots = f"{int(dots.sum()):,}".replace(",", ".")
        ax.set_title(f"W={W}, T={T}  ·  {n_dots} nokta (%{100 * dots.mean():.2f})")
        st.pyplot(fig)
        plt.close(fig)
    with right:
        st.metric("Nokta sayısı", f"{int(dots.sum()):,}".replace(",", "."))
        st.metric("Yoğunluk", f"%{100 * dots.mean():.2f}")
        st.caption(f"Hesaplama süresi: {ms:.0f} ms")
        st.markdown("**Köşegen kayması (indel) tespiti**")
        st.caption("Protein için W=5, T=3; DNA için W=11, T=9 ile sabit ayarda bulunur.")
        if shifts:
            st.dataframe(pd.DataFrame([{"İnsan pozisyonu": s["y_pos"] + 1,
                                        "Kayma": f"{s['offset_change']:+d}",
                                        "Tür": s["type"]} for s in shifts]),
                         hide_index=True, width="stretch")
        else:
            st.write("Köşegen kayması bulunamadı.")

# ------------------------------------------------------------------ 4. NW / SW tablosu
with tabs[3]:
    st.subheader("Ders örneği: DP tablosu ve geri izleme")
    c1, c2, c3 = st.columns([2, 2, 1])
    a = c1.text_input("Dizi A (satırlar)", "GATTACA").strip().upper()
    b = c2.text_input("Dizi B (sütunlar)", "GCATGCU").strip().upper()
    mode = c3.radio("Yöntem", ["global", "local"],
                    format_func=lambda m: "NW (global)" if m == "global" else "SW (lokal)")
    c1, c2, c3 = st.columns(3)
    match = c1.number_input("Eşleşme", value=1, step=1)
    mismatch = c2.number_input("Uyumsuzluk", value=-1, step=1)
    gap = c3.number_input("Boşluk", value=-1, step=1)
    if a and b:
        if len(a) > 25 or len(b) > 25:
            st.warning("Tabloyu okunur tutmak için en fazla 25 harf girin.")
        else:
            F, path, ta, tb, sc = dpa.simple_table(a, b, int(match), int(mismatch), int(gap),
                                                   mode == "local")
            st.metric("Skor", sc)
            st.code(alignment_text(ta, tb), language=None)
            st.markdown("**DP tablosu** (turuncu hücreler = geri izleme yolu)")
            st.dataframe(highlight_path(dp_table_frame(a, b, F), path), width="content")

# ------------------------------------------------------------------ 5. gerçek veri hizalama
with tabs[4]:
    st.subheader("Gerçek veri: kendi NW / SW (Gotoh) uygulamamız ve Biopython")
    pairs = {"sox2-sry": ("İnsan SOX2 – İnsan SRY", PROT["human"], SRY),
             "human-mouse": ("İnsan – Fare SOX2", PROT["human"], PROT["mouse"]),
             "human-zebrafish": ("İnsan – Zebra balığı SOX2", PROT["human"], PROT["zebrafish"])}
    c1, c2, c3, c4, c5 = st.columns([3, 2, 2, 1, 1])
    pair = c1.selectbox("Çift", list(pairs), format_func=lambda k: pairs[k][0])
    mode = c2.radio("Yöntem", ["local", "global"], key="real_mode",
                    format_func=lambda m: "SW (lokal)" if m == "local" else "NW (global)")
    matrix = c3.radio("Skorlama matrisi", ["BLOSUM62", "PAM250"])
    g_open = c4.number_input("Boşluk açma", value=-10.0, step=0.5)
    g_ext = c5.number_input("Boşluk uzatma", value=-0.5, step=0.5)

    if st.button("Hizala", type="primary"):
        from Bio.Align import substitution_matrices as sm
        import alignments as al
        _, sa, sb = pairs[pair]
        with st.spinner("Hizalanıyor..."):
            t0 = time.perf_counter()
            r = dpa.align(sa, sb, mode, sm.load(matrix), g_open, g_ext)
            ms = 1000 * (time.perf_counter() - t0)
            bio = al.make_aligner(mode, matrix, g_open, g_ext).score(sa, sb)
        same = abs(bio - r["score"]) < 1e-6
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Bizim skor", f"{r['score']:g}")
        m2.metric("Biopython skoru", f"{bio:g}")
        m3.metric("Özdeşlik", f"%{r['identity_percent']}")
        m4.metric("Boşluk açılışı", r["gap_openings"])
        (st.success if same else st.error)(
            "Skorlar AYNI" if same else "Skorlar FARKLI")
        st.caption(f"Hizalanan aralık: {r['a_range']} / {r['b_range']} · süre {ms:.0f} ms")
        st.code(alignment_text(r["aligned_a"], r["aligned_b"]), language=None)

# ------------------------------------------------------------------ 6. proje çıktıları
with tabs[5]:
    st.subheader("main.py çıktıları")
    st.caption("Bu grafikler `python main.py` ile outputs/ klasörüne kaydedilir. "
               "Burada yalnızca gösterilir.")
    for folder, title in (("A_baran", "İstatistikler, mesafeler ve dot plot"),
                          ("B_mustafa", "Hizalama, skorlama ve homoloji")):
        pngs = sorted((OUTPUTS / folder).glob("*.png"))
        st.markdown(f"**{title}**")
        if not pngs:
            st.write("Henüz çıktı yok. Önce `python main.py` çalıştırın.")
            continue
        choice = st.selectbox("Grafik", pngs, key=folder, format_func=lambda p: p.stem)
        st.image(str(choice), width="stretch")
        summary = OUTPUTS / folder / f"{folder[0]}_summary.txt"
        if summary.exists():
            with st.expander("Özet metni"):
                # İlk iki satır (bölüm başlığı ve çizgi) arayüzde gösterilmez.
                st.text("\n".join(summary.read_text(encoding="utf-8").splitlines()[2:]).strip())
