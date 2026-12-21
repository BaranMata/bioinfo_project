"""
demo.py — SUNUMDAKİ CANLI DEMO (her komut birkaç saniyede biter)
================================================================
Baran (Bölüm A):
    python demo.py distance CACGTTA CACTTA                 # Hamming + Levenshtein, DP tablosu
    python demo.py dotplot --type protein --other mouse -w 5 -t 3
    python demo.py dotplot --type dna --other zebrafish -w 7 -t 7

Mustafa (Bölüm B):
    python demo.py nw GATTACA GCATGCU                      # elle çözülebilir NW tablosu + geri izleme
    python demo.py sw GATTACA GCATGCU                      # aynı diziler, lokal
    python demo.py align --pair sox2-sry --mode local      # kendi SW'miz vs Biopython, gerçek veri
    python demo.py align --pair human-mouse --mode global --matrix PAM250 --open -10 --extend -0.5

Dizi argümanları serbesttir: seyirciden iki kısa dizi isteyip anında çalıştırabilirsiniz.
--save verilirse grafik pencere açmak yerine outputs/demo/ klasörüne kaydedilir.
"""
import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
import sequence_stats as ss
import dp_align as dpa

DATA = ROOT / "data"
OUT = ROOT / "outputs" / "demo"


def show(fig_path, save):
    import matplotlib.pyplot as plt
    if save:
        OUT.mkdir(parents=True, exist_ok=True)
        plt.savefig(OUT / fig_path, dpi=140, bbox_inches="tight")
        print(f"→ kaydedildi: outputs/demo/{fig_path}")
    else:
        plt.show()


def print_table(a, b, F, path=()):
    on = set(path)
    w = max(len(str(v)) for v in F.flat) + 3
    print(" " * (w + 1) + "".join(f"{c:>{w}}" for c in "-" + b))
    for i, row in enumerate(F):
        cells = "".join((f"[{v}]" if (i, j) in on else f"{v}").rjust(w) for j, v in enumerate(row))
        print(f"{('-' + a)[i]:>{w}} " + cells)


def cmd_distance(args):
    a, b = args.seq1.upper(), args.seq2.upper()
    print(f"\nDizi 1: {a}\nDizi 2: {b}")
    try:
        print(f"Hamming    = {ss.hamming_distance(a, b)}")
    except ValueError as e:
        print(f"Hamming    = tanımsız ({e})")
    d, D = ss.levenshtein_distance(a, b, return_matrix=True)
    print(f"Levenshtein = {d}\n\nDP tablosu (D[i][j] = ilk i harfi ilk j harfe çevirme maliyeti):")
    print_table(a, b, D)


def cmd_dotplot(args):
    import matplotlib
    if args.save:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import dotplot as dp
    if not args.save:
        plt.switch_backend("TkAgg")   # src/ modülleri Agg (dosyaya çizim) seçiyor; canlı pencere için geri al
    data = ss.load_dataset(DATA)
    seqs = data["protein" if args.type == "protein" else "dna"]
    y, x = seqs["human"], seqs[args.other]
    t0 = time.perf_counter()
    dots = dp.windowed_dotplot(y, x, args.window, args.threshold)
    ms = 1000 * (time.perf_counter() - t0)
    print(f"\n{args.type} İnsan ({len(y)}) vs {args.other} ({len(x)}), W={args.window}, T={args.threshold}")
    print(f"nokta sayısı = {int(dots.sum())}  yoğunluk = %{100 * dots.mean():.2f}  süre = {ms:.0f} ms")
    if args.type == "protein":
        segs = dp.detect_indel_shifts(dp.windowed_dotplot(y, x, 5, 3), min_run=10)
    else:
        segs = dp.detect_indel_shifts(dp.windowed_dotplot(y, x, 11, 9), min_run=30)
    chain, shifts = dp.main_path_shifts(segs)
    for s in shifts:
        print(f"  köşegen kayması: insan poz. ~{s['y_pos'] + 1}  offset {s['offset_change']:+d}  → {s['type']}")
    if not shifts:
        print("  köşegen kayması bulunamadı")
    iy, ix = np.nonzero(dots)
    n = max(len(y), len(x))
    plt.figure(figsize=(6.4, 6.4))
    plt.scatter(ix, iy, s=max(0.8, (250 / n) ** 2), c="#14213D", marker="s", lw=0)
    plt.xlim(0, len(x)); plt.ylim(len(y), 0)
    plt.xlabel(f"{args.other}"); plt.ylabel("human")
    plt.title(f"Dot plot {args.type}: W={args.window}, T={args.threshold}  (%{100 * dots.mean():.2f})")
    show(f"dotplot_{args.type}_{args.other}_W{args.window}T{args.threshold}.png", args.save)


def cmd_table(args, local):
    a, b = args.seq1.upper(), args.seq2.upper()
    F, path, ta, tb, sc = dpa.simple_table(a, b, args.match, args.mismatch, args.gap, local)
    name = "Smith–Waterman (lokal)" if local else "Needleman–Wunsch (global)"
    print(f"\n{name}: eşleşme {args.match:+d}, uyumsuzluk {args.mismatch:+d}, boşluk {args.gap:+d}")
    print("Köşeli parantez = geri izleme yolu\n")
    print_table(a, b, F, path)
    print(f"\nSkor = {sc}\n  {ta}\n  {''.join('|' if p == q else ' ' for p, q in zip(ta, tb))}\n  {tb}")
    if args.plot:
        import matplotlib
        if args.save:
            matplotlib.use("Agg")
        OUT.mkdir(parents=True, exist_ok=True)
        out = OUT / f"{args.cmd}_{a}_{b}.png"
        dpa.plot_simple_table(a, b, F, path, f"{name}  skor={sc}   {ta} / {tb}", out)
        print(f"→ tablo görseli: {out.relative_to(ROOT)}")
        if not args.save:
            import os
            os.startfile(out) if hasattr(os, "startfile") else None


def cmd_align(args):
    from Bio.Align import substitution_matrices as sm
    import alignments as al
    data = ss.load_dataset(DATA)
    P = data["protein"]
    SRY = str(ss.read_fasta(DATA / "sry_human_protein.fasta").seq)
    pairs = {"human-mouse": (P["human"], P["mouse"]), "human-zebrafish": (P["human"], P["zebrafish"]),
             "sox2-sry": (P["human"], SRY)}
    a, b = pairs[args.pair]
    mat = sm.load(args.matrix)
    t0 = time.perf_counter()
    r = dpa.align(a, b, args.mode, mat, args.open, args.extend)
    ms = 1000 * (time.perf_counter() - t0)
    ref = al.make_aligner(args.mode, args.matrix, args.open, args.extend)
    bio = ref.score(a, b)
    print(f"\n{args.pair}  mode={args.mode}  {args.matrix}  gap {args.open}/{args.extend}")
    print(f"Bizim uygulama : skor={r['score']}  özdeşlik=%{r['identity_percent']}  "
          f"boşluk açılışı={r['gap_openings']}  aralık {r['a_range']} / {r['b_range']}  ({ms:.0f} ms)")
    print(f"Biopython      : skor={bio}   → {'AYNI' if abs(bio - r['score']) < 1e-6 else 'FARKLI'}")
    ta, tb = r["aligned_a"], r["aligned_b"]
    for k in range(0, min(len(ta), args.show), 60):
        x, y = ta[k:k + 60], tb[k:k + 60]
        print("\n  " + x + "\n  " + "".join("|" if p == q else " " for p, q in zip(x, y)) + "\n  " + y)


def main():
    ap = argparse.ArgumentParser(description="SOX2 projesi canlı demo")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("distance"); p.add_argument("seq1"); p.add_argument("seq2")
    p = sub.add_parser("dotplot")
    p.add_argument("--type", choices=["protein", "dna"], default="protein")
    p.add_argument("--other", choices=["mouse", "zebrafish"], default="mouse")
    p.add_argument("-w", "--window", type=int, default=5)
    p.add_argument("-t", "--threshold", type=int, default=3)
    p.add_argument("--save", action="store_true")
    for name in ("nw", "sw"):
        p = sub.add_parser(name); p.add_argument("seq1"); p.add_argument("seq2")
        p.add_argument("--match", type=int, default=1); p.add_argument("--mismatch", type=int, default=-1)
        p.add_argument("--gap", type=int, default=-1)
        p.add_argument("--plot", action="store_true"); p.add_argument("--save", action="store_true")
    p = sub.add_parser("align")
    p.add_argument("--pair", choices=["human-mouse", "human-zebrafish", "sox2-sry"], default="sox2-sry")
    p.add_argument("--mode", choices=["global", "local"], default="local")
    p.add_argument("--matrix", choices=["BLOSUM62", "PAM250"], default="BLOSUM62")
    p.add_argument("--open", type=float, default=-10); p.add_argument("--extend", type=float, default=-0.5)
    p.add_argument("--show", type=int, default=120, help="gösterilecek hizalama sütunu")
    args = ap.parse_args()
    if args.cmd == "distance":
        cmd_distance(args)
    elif args.cmd == "dotplot":
        cmd_dotplot(args)
    elif args.cmd in ("nw", "sw"):
        cmd_table(args, args.cmd == "sw")
    else:
        cmd_align(args)


if __name__ == "__main__":
    main()
