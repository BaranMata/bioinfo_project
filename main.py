"""
main.py — PROJENİN TAMAMINI ÇALIŞTIRAN ANA DOSYA
================================================
Comparative DNA and Protein Sequence Alignment Using Dot Plot Matrices and
Dynamic Programming Algorithms (Needleman–Wunsch & Smith–Waterman) in Python

Çalıştırma:
    python main.py              # her iki bölüm
    python main.py --part A     # sadece Baran'ın bölümü
    python main.py --part B     # sadece Mustafa'nın bölümü

Çıktılar:
    outputs/A_baran/    → dizi istatistikleri, mesafeler, dot plot figürleri
    outputs/B_mustafa/  → hizalama metinleri, matris/boşluk karşılaştırma tabloları, homoloji grafikleri
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import sequence_stats as ss          # Bölüm A — Baran
import dotplot as dp                 # Bölüm A — Baran
import alignments as al              # Bölüm B — Mustafa
import dp_align as dpa               # Bölüm B — Mustafa (kendi NW/SW uygulaması)

DATA = ROOT / "data"
OUT_A = ROOT / "outputs" / "A_baran"
OUT_B = ROOT / "outputs" / "B_mustafa"
TR = {"human": "İnsan", "mouse": "Fare", "zebrafish": "Zebra balığı"}


def ensure_data():
    """data/ boşsa dizileri NCBI/UniProt'tan indirir."""
    needed = [DATA / f"sox2_{sp}_{kind}.fasta" for sp in ("human", "chicken", "frog")
              for kind in ("protein", "cds")]
    if not all(f.exists() for f in needed):
        print("data/ boş — diziler indiriliyor...")
        import fetch_data
        fetch_data.fetch_all()


def hmg_region_in(other_seq, human_seq):
    """İnsan SOX2 HMG-box koordinatlarını global hizalama ile diğer diziye taşır
    (dot plot üzerinde kutu çizmek için)."""
    aln, _ = al.align_pair(human_seq, other_seq, al.make_aligner("global"))
    y0, y1 = al.HMG_BOX_HUMAN_SOX2
    return (y0, y1), (al.map_position(aln, y0), al.map_position(aln, y1 - 1) + 1), "HMG-box"


# ============================================================================
#  BÖLÜM A — BARAN ASAR: FASTA, istatistikler, mesafeler, dot plot
# ============================================================================
def part_a(data):
    OUT_A.mkdir(parents=True, exist_ok=True)
    P, D = data["protein"], data["dna"]
    report = ["BÖLÜM A — DİZİ İSTATİSTİKLERİ, MESAFELER ve DOT PLOT (Baran Asar)", "=" * 66, ""]

    # --- A1. Temel istatistikler -------------------------------------------
    rows = []
    for sp in P:
        comp = ss.base_composition(D[sp])
        rows.append({"species": TR[sp], "cds_length_nt": len(D[sp]), "protein_length_aa": len(P[sp]),
                     **{f"{b}_percent": round(comp[b]["percent"], 2) for b in ss.BASES},
                     "GC_percent": round(ss.gc_content(D[sp]), 2)})
    stats = pd.DataFrame(rows)
    stats.to_csv(OUT_A / "A1_sequence_stats.csv", index=False, encoding="utf-8-sig")
    aa = pd.DataFrame({TR[sp]: ss.amino_acid_composition(P[sp]) for sp in P}).round(2)
    aa.index.name = "amino_acid"
    aa.to_csv(OUT_A / "A1_amino_acid_composition.csv", encoding="utf-8-sig")
    ss.plot_base_composition(D, OUT_A / "A1_base_composition_gc.png")
    ss.plot_amino_acid_composition(P, OUT_A / "A1_amino_acid_composition.png")
    report += ["A1. Temel istatistikler", stats.to_string(index=False), "",
               "En sık 5 amino asit (İnsan): " +
               ", ".join(f"{k} %{v:.1f}" for k, v in aa["İnsan"].sort_values(ascending=False).head(5).items()), ""]

    # --- A2. Mesafeler -------------------------------------------------------
    dist = pd.DataFrame([{"type": "protein", **r} for r in ss.pairwise_distance_table(P)] +
                        [{"type": "dna_cds", **r} for r in ss.pairwise_distance_table(D)])
    dist.to_csv(OUT_A / "A2_distances_hamming_levenshtein.csv", index=False, encoding="utf-8-sig")
    # Küçük, anlatılabilir örnekler
    ex_h = ss.hamming_distance("GATTACA", "GACTATA")
    ex_l, Dm = ss.levenshtein_distance("CACGTTA", "CACTTA", return_matrix=True)
    ss.plot_levenshtein_matrix("CACGTTA", "CACTTA", Dm, OUT_A / "A2_levenshtein_example_table.png",
                               "Levenshtein DP tablosu (örnek)")
    report += ["A2. Mesafeler (Hamming: ortak ilk N pozisyon; Levenshtein: tüm dizi)",
               dist.to_string(index=False), "",
               f"Örnek: Hamming(GATTACA, GACTATA) = {ex_h}  (2 substitution)",
               f"Örnek: Levenshtein(CACGTTA, CACTTA) = {ex_l}  (1 deletion; Hamming bu çift için tanımsız)",
               "Yorum: Fare SOX2'de başa yakın 2 amino asitlik (6 nt) bir insersiyon var. Bu yüzden",
               "Hamming kaymadan sonraki tüm pozisyonları 'farklı' sayıyor (%80+), Levenshtein ise",
               "gerçek farkı (%4-6) veriyor. Homolog diziler için indel'i tanıyan ölçü şarttır.", ""]

    # --- A3. Dot plot: pencere/eşik karşılaştırması ----------------------------
    prot_settings = [(1, 1), (3, 2), (5, 3), (7, 4)]
    # DNA'da 4 harf + yüksek GC → rastgele eşleşme çok; pencerede TAM eşleşme (T = W) isteniyor.
    # (W=5,T=4 gibi gevşek eşikler GC-zengin DNA'da gürültüyü azaltmıyor.)
    dna_settings = [(1, 1), (3, 3), (5, 5), (7, 7)]
    counts_rows = []
    for other in ("mouse", "zebrafish"):
        region = hmg_region_in(P[other], P["human"])
        c = dp.plot_window_comparison(
            P["human"], P[other], prot_settings, OUT_A / f"A3_dotplot_protein_human_vs_{other}.png",
            "İnsan SOX2 (aa)", f"{TR[other]} SOX2 (aa)",
            f"Protein dot plot — İnsan vs {TR[other]} (kesikli kutu: HMG-box)", region)
        counts_rows += [{"pair": f"protein human vs {other}", **r} for r in c]
        c = dp.plot_window_comparison(
            D["human"], D[other], dna_settings, OUT_A / f"A3_dotplot_dna_human_vs_{other}.png",
            "İnsan SOX2 CDS (nt)", f"{TR[other]} SOX2 CDS (nt)",
            f"DNA dot plot — İnsan vs {TR[other]}: W büyüdükçe gürültü kayboluyor")
        counts_rows += [{"pair": f"dna human vs {other}", **r} for r in c]
    noise = pd.DataFrame(counts_rows)
    noise.to_csv(OUT_A / "A3_dotplot_noise_reduction.csv", index=False, encoding="utf-8-sig")

    # --- A4. Tekrarlar (kendisiyle karşılaştırma) ---------------------------
    dp.plot_window_comparison(P["human"], P["human"], [(1, 1), (5, 3)],
                              OUT_A / "A4_dotplot_self_human_protein_repeats.png",
                              "İnsan SOX2", "İnsan SOX2",
                              "Kendisiyle karşılaştırma: ana köşegen + düşük karmaşıklıklı tekrar blokları")

    # --- A5. İndel kaymalarının tespiti --------------------------------------
    report += ["A3-A5. Dot plot — gürültü azalması (nokta sayıları)", noise.to_string(index=False), "",
               "İndel (köşegen kayması) tespiti:"]
    for kind, seqs, W, T, min_run, unit in [("protein", P, 5, 3, 10, "aa"), ("dna", D, 11, 9, 30, "nt")]:
        for other in ("mouse", "zebrafish"):
            dots = dp.windowed_dotplot(seqs["human"], seqs[other], W, T)
            chain, shifts = dp.main_path_shifts(dp.detect_indel_shifts(dots, min_run))
            report.append(f"  {kind:7s} İnsan vs {TR[other]:13s} (W={W},T={T}): "
                          f"{len(chain)} köşegen parçası, {len(shifts)} kayma")
            for s in shifts:
                report.append(f"      İnsan poz. ~{s['y_pos'] + 1} {unit}: offset {s['offset_change']:+d} → {s['type']}")
            if kind == "protein" and other == "mouse":
                dp.plot_single(seqs["human"], seqs[other], W, T, OUT_A / "A5_indel_zoom_protein_human_vs_mouse.png",
                               "İnsan SOX2 (aa)", "Fare SOX2 (aa)",
                               f"Yakınlaştırma (1–80 aa, W={W}, T={T}): köşegen kayması = indel",
                               zoom=((0, 80), (0, 80)), annotate_shifts=shifts)
            if kind == "dna" and other == "mouse":
                dp.plot_single(seqs["human"], seqs[other], W, T, OUT_A / "A5_indel_zoom_dna_human_vs_mouse.png",
                               "İnsan SOX2 CDS (nt)", "Fare SOX2 CDS (nt)",
                               f"Yakınlaştırma (1–200 nt, W={W}, T={T}): 6 nt'lik kayma",
                               zoom=((0, 200), (0, 200)), annotate_shifts=shifts)
    (OUT_A / "A_summary.txt").write_text("\n".join(report), encoding="utf-8")
    print("\n".join(report))


# ============================================================================
#  BÖLÜM B — MUSTAFA TEMUR TURAN: NW, SW, matrisler, boşluk cezaları, homoloji
# ============================================================================
def part_b(data):
    OUT_B.mkdir(parents=True, exist_ok=True)
    P, D = data["protein"], data["dna"]
    SRY = str(ss.read_fasta(DATA / "sry_human_protein.fasta").seq)
    report = ["BÖLÜM B — HİZALAMA, SKORLAMA MATRİSLERİ ve BOŞLUK CEZALARI (Mustafa Temur Turan)",
              "=" * 80, "", "Varsayılan ayar: BLOSUM62, affine gap open −10 / extend −0.5 (EMBOSS needle/water)", ""]

    # --- B1. Global hizalama (Needleman–Wunsch): İnsan vs Fare -----------------
    nw = al.make_aligner("global", "BLOSUM62")
    aln, st = al.align_pair(P["human"], P["mouse"], nw, "BLOSUM62")
    al.save_alignment(aln, st, OUT_B / "B1_global_NW_protein_human_vs_mouse.txt",
                      "Needleman–Wunsch (global) — SOX2 protein, İnsan vs Fare, BLOSUM62, gap −10/−0.5")
    report += ["B1. Global (NW) protein İnsan vs Fare: " + ", ".join(f"{k}={v}" for k, v in st.items())]
    nw_dna = al.make_aligner("global", None, -10, -0.5, match=5, mismatch=-4)
    aln_d, st_d = al.align_pair(D["human"], D["mouse"], nw_dna)
    al.save_alignment(aln_d, st_d, OUT_B / "B1_global_NW_dna_human_vs_mouse.txt",
                      "Needleman–Wunsch (global) — SOX2 CDS, İnsan vs Fare, match +5 / mismatch −4, gap −10/−0.5")
    report += ["B1. Global (NW) DNA İnsan vs Fare:     " + ", ".join(f"{k}={v}" for k, v in st_d.items()), ""]

    # --- B2. Lokal hizalama (Smith–Waterman) ---------------------------------
    sw = al.make_aligner("local", "BLOSUM62")
    aln_z, st_z = al.align_pair(P["human"], P["zebrafish"], sw, "BLOSUM62")
    al.save_alignment(aln_z, st_z, OUT_B / "B2_local_SW_protein_human_vs_zebrafish.txt",
                      "Smith–Waterman (lokal) — SOX2 protein, İnsan vs Zebra balığı, BLOSUM62, gap −10/−0.5")
    aln_s, st_s = al.align_pair(P["human"], SRY, sw, "BLOSUM62")
    al.save_alignment(aln_s, st_s, OUT_B / "B2_local_SW_protein_SOX2_vs_SRY_hmgbox.txt",
                      "Smith–Waterman (lokal) — İnsan SOX2 vs İnsan SRY (paralog): HMG-box tespiti")
    # global ile karşılaştırma (aynı çift)
    _, st_sg = al.align_pair(P["human"], SRY, nw, "BLOSUM62")
    hmg = al.HMG_BOX_HUMAN_SOX2
    s1a, s1b = map(int, st_s["seq1_range"].split("-"))
    overlap = max(0, min(s1b, hmg[1]) - max(s1a - 1, hmg[0]))
    report += ["B2. Lokal (SW) protein İnsan vs Zebra balığı: " + ", ".join(f"{k}={v}" for k, v in st_z.items()),
               "    → İnsan ve zebra balığı SOX2 tüm boyunca benzer olduğu için SW neredeyse tüm diziyi",
               "      (1-317) hizaladı. Domain izolasyonunu net göstermek için kontrol olarak SRY kullanıldı:",
               "B2. Lokal (SW) İnsan SOX2 vs İnsan SRY:        " + ", ".join(f"{k}={v}" for k, v in st_s.items()),
               f"    → SW'nin bulduğu SOX2 bölgesi {st_s['seq1_range']}; HMG-box (41–109) ile örtüşme "
               f"{overlap}/{hmg[1] - hmg[0]} aa (%{100 * overlap / (hmg[1] - hmg[0]):.0f}).",
               f"    → Aynı çift GLOBAL hizalanınca özdeşlik %{st_sg['identity_percent']} "
               f"(lokal: %{st_s['identity_percent']}). Global, ilgisiz uçları da hizalamaya zorladığı için",
               "      korunmuş domaini 'sulandırır'; lokal hizalama domaini doğrudan izole eder.", ""]

    # --- B3. BLOSUM62 vs PAM250 ----------------------------------------------
    pairs = {"İnsan vs Fare": (P["human"], P["mouse"]),
             "İnsan vs Zebra b.": (P["human"], P["zebrafish"]),
             "SOX2 vs SRY": (P["human"], SRY)}
    mat_df = al.compare_matrices(pairs)
    mat_df.to_csv(OUT_B / "B3_matrix_comparison_BLOSUM62_vs_PAM250.csv", index=False, encoding="utf-8-sig")
    al.plot_matrix_comparison(mat_df, OUT_B / "B3_matrix_comparison_BLOSUM62_vs_PAM250.png")
    cols = ["pair", "mode", "matrix", "score", "identity_percent", "similarity_percent", "gap_openings",
            "aln_length", "seq1_range"]
    report += ["B3. Skorlama matrisi karşılaştırması", mat_df[cols].to_string(index=False), "",
               "    Not: Ham skorlar farklı ölçeklerde olduğu için (PAM250'de değerler daha büyük, ör. W-W=17,",
               "    BLOSUM62'de 11) matrisler arası doğrudan skor karşılaştırması yanıltıcıdır;",
               "    özdeşlik/benzerlik yüzdeleri ve hizalanan bölge karşılaştırılmalıdır.", ""]

    # --- B4. Linear vs Affine gap --------------------------------------------
    gap_settings = [("Linear −1", {"linear_gap": -1}),
                    ("Linear −4", {"linear_gap": -4}),
                    ("Linear −10", {"linear_gap": -10}),
                    ("Affine −5/−2", {"open_gap": -5, "extend_gap": -2}),
                    ("Affine −10/−0.5", {"open_gap": -10, "extend_gap": -0.5}),
                    ("Affine −11/−1", {"open_gap": -11, "extend_gap": -1})]
    gap_df = al.compare_gap_models({k: pairs[k] for k in ("İnsan vs Fare", "İnsan vs Zebra b.")}, gap_settings)
    gap_df.to_csv(OUT_B / "B4_gap_model_comparison_linear_vs_affine.csv", index=False, encoding="utf-8-sig")
    al.plot_gap_comparison(gap_df, OUT_B / "B4_gap_model_comparison_linear_vs_affine.png")
    # Örnek: aynı çiftin Linear −1 ve Affine −10/−0.5 hizalamalarını metin olarak kaydet
    for label, kw in (gap_settings[0], gap_settings[4]):
        a, s = al.align_pair(P["human"], P["zebrafish"], al.make_aligner("global", "BLOSUM62", **kw), "BLOSUM62")
        al.save_alignment(a, s, OUT_B / f"B4_alignment_human_vs_zebrafish_{label.split()[0].lower()}.txt",
                          f"Global — İnsan vs Zebra balığı SOX2, BLOSUM62, {label}")
    report += ["B4. Boşluk cezası karşılaştırması (global, BLOSUM62)",
               gap_df[["pair", "gap_model", "score", "identity_percent", "gap_openings", "gaps_total",
                       "mean_gap_length"]].to_string(index=False), "",
               "    Linear ceza küçükse (−1) hizalayıcı çok sayıda küçük boşluk açar (parçalı, biyolojik olarak",
               "    gerçekçi değil). Affine ceza boşluk AÇMAYI pahalı, UZATMAYI ucuz yaptığı için az sayıda,",
               "    daha uzun boşluk üretir — tek bir indel olayının birkaç harfi birden etkilemesine uygun.", ""]

    # --- B5. Evrimsel homoloji yorumu ---------------------------------------
    prot_M = al.identity_matrix(P, nw, "BLOSUM62")
    dna_M = al.identity_matrix(D, nw_dna)
    prot_M.to_csv(OUT_B / "B5_identity_matrix_protein.csv", encoding="utf-8-sig")
    dna_M.to_csv(OUT_B / "B5_identity_matrix_dna.csv", encoding="utf-8-sig")
    al.plot_identity_heatmaps(prot_M, dna_M, OUT_B / "B5_identity_heatmaps.png")

    profiles = {}
    for sp in ("mouse", "zebrafish"):
        a, _ = al.align_pair(P["human"], P[sp], nw, "BLOSUM62")
        profiles[sp] = al.conservation_profile(a, len(P["human"]))
    profiles["sry"] = al.conservation_profile(aln_s, len(P["human"]))
    al.plot_conservation(profiles, len(P["human"]), OUT_B / "B5_conservation_profile_hmgbox.png")

    codon_rows = []
    for sp in ("mouse", "zebrafish"):
        a, _ = al.align_pair(D["human"], D[sp], nw_dna)
        p1, p2, p3 = al.codon_position_mismatches(a)
        codon_rows.append({"pair": f"İnsan vs {TR[sp]}", "pos1": p1, "pos2": p2, "pos3": p3,
                           "pos3_percent": round(100 * p3 / (p1 + p2 + p3), 1)})
    codon_df = pd.DataFrame(codon_rows)
    codon_df.to_csv(OUT_B / "B5_codon_position_mismatches.csv", index=False, encoding="utf-8-sig")

    hmg_id = {}
    for sp in ("mouse", "zebrafish", "sry"):
        same, _, covered = profiles[sp]
        seg = slice(*hmg)
        rest = covered.copy()
        rest[seg] = False
        hmg_id[sp] = (100 * same[seg].mean(), 100 * same[rest].mean() if rest.any() else float("nan"))
    report += ["B5. Evrimsel homoloji",
               "Protein özdeşlik matrisi (%):", prot_M.round(1).to_string(), "",
               "DNA (CDS) özdeşlik matrisi (%):", dna_M.round(1).to_string(), "",
               "DNA uyumsuzluklarının kodon pozisyonuna dağılımı:", codon_df.to_string(index=False), "",
               "HMG-box içi / dışı özdeşlik (İnsan referans):"]
    for sp, (inside, outside) in hmg_id.items():
        report.append(f"    İnsan vs {al.SPECIES_TR[sp]:13s}: HMG-box içi %{inside:.1f}  |  dışı %{outside:.1f}")
    report += ["",
               "Yorum:",
               f"  * İnsan–Fare (~90 milyon yıl ayrışma) protein özdeşliği %{prot_M.loc['human', 'mouse']:.1f}, "
               f"İnsan–Zebra balığı (~430 milyon yıl) %{prot_M.loc['human', 'zebrafish']:.1f}.",
               "    Ayrışma süresi arttıkça özdeşlik düşüyor → beklenen evrimsel sıralama doğrulanıyor.",
               f"  * DNA özdeşliği proteinden düşük (İnsan–Fare %{dna_M.loc['human', 'mouse']:.1f}). Uyumsuzlukların "
               f"%{codon_df.pos3_percent[0]:.0f}'i (Fare) ve %{codon_df.pos3_percent[1]:.0f}'i (Zebra b.)",
               "    kodonun 3. pozisyonunda; bunlar çoğunlukla amino asidi değiştirmeyen (sinonim) değişimler →",
               "    protein dizisi arındırıcı (purifying) seleksiyonla korunuyor.",
               "  * HMG-box (DNA'ya bağlanan domain) zebra balığında bile neredeyse tamamen korunmuş;",
               "    farklılıklar domain dışındaki düzenleyici/düşük karmaşıklıklı bölgelerde toplanıyor.",
               "  * SRY ile SOX2 sadece HMG-box'ta benzer: aynı ailenin (SOX/SRY) paralogları."]
    # --- B6. Kendi NW/SW (Gotoh) uygulamamız ve Biopython ile doğrulama -------
    import time
    from Bio.Align import substitution_matrices as sm
    cases = [("İnsan vs Fare", "protein", "global", "BLOSUM62", -10, -0.5),
             ("İnsan vs Fare", "dna", "global", None, -10, -0.5),
             ("İnsan vs Zebra b.", "protein", "local", "BLOSUM62", -10, -0.5),
             ("İnsan vs Zebra b.", "dna", "global", None, -10, -0.5),
             ("SOX2 vs SRY", "protein", "local", "BLOSUM62", -10, -0.5),
             ("SOX2 vs SRY", "protein", "global", "BLOSUM62", -10, -0.5),
             ("SOX2 vs SRY", "protein", "local", "PAM250", -10, -0.5),
             ("SOX2 vs SRY", "protein", "global", "PAM250", -10, -0.5)]
    cases += [("İnsan vs Zebra b.", "protein", "global", "BLOSUM62", kw.get("open_gap", kw.get("linear_gap")),
               kw.get("extend_gap", kw.get("linear_gap"))) for _, kw in gap_settings]
    seqs = {"İnsan vs Fare": {"protein": (P["human"], P["mouse"]), "dna": (D["human"], D["mouse"])},
            "İnsan vs Zebra b.": {"protein": (P["human"], P["zebrafish"]), "dna": (D["human"], D["zebrafish"])},
            "SOX2 vs SRY": {"protein": (P["human"], SRY)}}
    val_rows = []
    for pair, kind, mode, mat, o, e in cases:
        a, b = seqs[pair][kind]
        t0 = time.perf_counter()
        mine = dpa.align(a, b, mode, sm.load(mat) if mat else None, o, e,
                         match=None if mat else 5, mismatch=None if mat else -4)
        t_mine = 1000 * (time.perf_counter() - t0)
        if mat:
            ref = al.make_aligner(mode, mat, linear_gap=o) if o == e else al.make_aligner(mode, mat, o, e)
        else:
            ref = al.make_aligner(mode, None, o, e, match=5, mismatch=-4)
        t0 = time.perf_counter()
        _, rst = al.align_pair(a, b, ref, mat)
        t_bio = 1000 * (time.perf_counter() - t0)
        val_rows.append({"pair": pair, "type": kind, "mode": mode, "matrix": mat or "+5/−4",
                         "gap": f"{o}/{e}", "score_ours": mine["score"], "score_biopython": rst["score"],
                         "score_match": abs(mine["score"] - rst["score"]) < 1e-6,
                         "rescored_ours": mine["rescored"],
                         "identity_ours": mine["identity_percent"], "identity_biopython": rst["identity_percent"],
                         "gap_open_ours": mine["gap_openings"], "gap_open_biopython": rst["gap_openings"],
                         "range_ours": mine["a_range"], "range_biopython": rst["seq1_range"],
                         "ms_ours": round(t_mine, 1), "ms_biopython": round(t_bio, 1)})
    val_df = pd.DataFrame(val_rows)
    val_df.to_csv(OUT_B / "B6_scratch_vs_biopython_validation.csv", index=False, encoding="utf-8-sig")
    # Kendi uygulamamızla SOX2–SRY lokal hizalamasını metin olarak da kaydet
    r = dpa.align(P["human"], SRY, "local", sm.load("BLOSUM62"), -10, -0.5)
    lines = [f"Kendi Smith–Waterman (Gotoh) uygulamamız — İnsan SOX2 vs SRY, BLOSUM62, −10/−0.5",
             f"score={r['score']}  identity={r['identity_percent']}%  SOX2 {r['a_range']}  SRY {r['b_range']}", ""]
    for k in range(0, len(r["aligned_a"]), 60):
        x, y = r["aligned_a"][k:k + 60], r["aligned_b"][k:k + 60]
        lines += ["SOX2 " + x, "     " + "".join("|" if p == q else " " for p, q in zip(x, y)), "SRY  " + y, ""]
    (OUT_B / "B6_scratch_SW_SOX2_vs_SRY.txt").write_text("\n".join(lines), encoding="utf-8")
    # Ders örneği tabloları (elle çözülebilir boyut)
    for mode_name, local in (("NW", False), ("SW", True)):
        F, path, ta, tb, sc = dpa.simple_table("GATTACA", "GCATGCU", 1, -1, -1, local)
        dpa.plot_simple_table("GATTACA", "GCATGCU", F, path,
                              f"{mode_name}: GATTACA vs GCATGCU (eşleşme +1, uyumsuz −1, boşluk −1)\n"
                              f"skor = {sc}   {ta} / {tb}",
                              OUT_B / f"B6_{mode_name.lower()}_dp_table_example.png")
    n_ok = int(val_df.score_match.sum())
    report += ["", "B6. Kendi NW/SW (Gotoh, NumPy) uygulamamızın Biopython ile doğrulanması",
               val_df[["pair", "type", "mode", "matrix", "gap", "score_ours", "score_biopython",
                       "identity_ours", "identity_biopython", "gap_open_ours", "gap_open_biopython",
                       "ms_ours"]].to_string(index=False), "",
               f"    {n_ok}/{len(val_df)} durumda optimal skor Biopython ile BİREBİR aynı.",
               "    Skor aynı olup özdeşlik/boşluk sayısı farklıysa: aynı skorlu birden fazla optimal hizalama",
               "    vardır (co-optimal); iki program eşitlikleri farklı sırayla çözer (tie-breaking)."]

    # --- B7. Evrimsel mesafe merdiveni: İnsan SOX2 vs 4 omurgalı ----------------
    # B5'teki aynı ayarlar (NW, BLOSUM62, gap −10/−0.5; DNA +5/−4) kullanılır, araya
    # Tavuk ve Kurbağa eklenerek özdeşliğin ayrışma süresiyle nasıl düştüğü gösterilir.
    ladder = [("mouse", "Fare", 87), ("chicken", "Tavuk", 319),
              ("frog", "Kurbağa", 352), ("zebrafish", "Zebra balığı", 429)]   # milyon yıl, TimeTree medyan
    lad = ss.load_dataset(DATA, species=("human",) + tuple(sp for sp, _, _ in ladder))
    lad_rows = []
    for sp, name, mya in ladder:
        a_p, st_p = al.align_pair(lad["protein"]["human"], lad["protein"][sp], nw, "BLOSUM62")
        _, st_n = al.align_pair(lad["dna"]["human"], lad["dna"][sp], nw_dna)
        same, _, covered = al.conservation_profile(a_p, len(lad["protein"]["human"]))
        seg = slice(*al.HMG_BOX_HUMAN_SOX2)
        rest = covered.copy()
        rest[seg] = False
        lad_rows.append({"species": name, "divergence_mya": mya,
                         "protein_len": len(lad["protein"][sp]), "cds_len": len(lad["dna"][sp]),
                         "protein_identity": st_p["identity_percent"], "dna_identity": st_n["identity_percent"],
                         "hmg_box_identity": round(100 * same[seg].mean(), 1),
                         "outside_hmg_identity": round(100 * same[rest].mean(), 1)})
    lad_df = pd.DataFrame(lad_rows)
    lad_df.to_csv(OUT_B / "B7_species_ladder_identity.csv", index=False, encoding="utf-8-sig")
    al.plot_divergence_ladder(lad_df, OUT_B / "B7_identity_vs_divergence_time.png")
    report += ["", "B7. Evrimsel mesafe merdiveni (İnsan SOX2 vs 4 omurgalı, global NW)",
               lad_df.to_string(index=False), "",
               "Yorum:",
               "  * Protein özdeşliği ayrışma süresiyle düzenli düşüyor (Fare > Tavuk > Kurbağa > Zebra b.).",
               "  * DNA özdeşliği her türde proteinden düşük (sinonim, 3. kodon pozisyonu değişimleri).",
               "    Kurbağa ile Zebra balığında DNA özdeşliği birbirine çok yakın (Kurbağa biraz daha düşük):",
               "    uzak türlerde aynı pozisyonda tekrar tekrar değişim olur (doygunluk), DNA özdeşliği bir",
               "    tabana yaklaşır ve evrimsel mesafeyi ayırt etmek için protein daha güvenilir hale gelir.",
               "  * HMG-box (DNA'ya bağlanan domain) tüm türlerde neredeyse sabit; düşüşün büyük kısmı",
               "    domain dışındaki bölgelerden geliyor → domain güçlü arındırıcı seleksiyon altında.",
               "  * Ayrışma zamanları: TimeTree (Kumar ve ark. 2017) medyan tahminleri."]

    (OUT_B / "B_summary.txt").write_text("\n".join(report), encoding="utf-8")
    print("\n".join(report))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["A", "B", "all"], default="all")
    args = ap.parse_args()
    ensure_data()
    data = ss.load_dataset(DATA)
    if args.part in ("A", "all"):
        part_a(data)
    if args.part in ("B", "all"):
        part_b(data)
    print("\nTüm çıktılar outputs/ klasörüne kaydedildi.")
