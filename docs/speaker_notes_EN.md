# Presentation Plan and Speaker Notes

**Topic:** Comparative DNA and Protein Sequence Alignment Using Dot Plot Matrices and Dynamic Programming Algorithms (Needleman–Wunsch & Smith–Waterman) in Python

**Suggested timing:** about 18 minutes. Baran ~7 min (Slides 1–8), Mustafa ~7 min (Slides 9–16), live demo ~3 min (Slide 17), joint closing 1 min (Slides 18–19).

Slides: `SOX2_Slides_EN.pdf` / `SOX2_Slides_EN.pptx` (the same notes are in the PowerPoint notes pane). The slides use English versions of the figures; the file names below refer to the originals in `outputs/`, which have Turkish labels. All numbers come from `outputs/A_baran/A_summary.txt` and `outputs/B_mustafa/B_summary.txt`.

---

## PART A — BARAN

### Slide 1 — Title
- Project title, both names and student numbers, course name.

**Speaker note (Baran):**
> Hello, we are Baran and Mustafa. In our project we compared the same gene across different species, and we did it in two ways: graphically, with dot plots, and numerically, with alignment algorithms based on dynamic programming. In the first half I will present the data, the basic statistics and the dot plots. In the second half Mustafa will explain the alignment algorithms and how the scoring settings affect the results.

### Slide 2 — Goal and data set
- Question: how similar is the same gene in human, mouse and zebrafish, and which regions are conserved?
- Gene: **SOX2**, a transcription factor important in stem cells and nervous system development. It binds DNA through its **HMG-box** domain.
- Lengths: 317 / 319 / 315 aa and 954 / 960 / 948 nt.
- Control: human **SRY**, a paralog that shares only the HMG-box with SOX2.

**Speaker note (Baran):**
> We chose SOX2 because it is very well conserved in vertebrates and contains a clear DNA-binding domain called the HMG-box. This domain lets us test the question "where is the conserved region?". We downloaded the proteins from UniProt and the DNA from NCBI. For DNA we did not use the whole mRNA, only the coding part, the CDS. That way the DNA and protein comparisons cover the same region. We also added the human SRY protein as a control; Mustafa will use it later.

### Slide 3 — Project structure
- `data/` → `src/` (A: `sequence_stats.py`, `dotplot.py` | B: `alignments.py`, `dp_align.py`) → `outputs/`.
- `python main.py` produces every table and figure.

**Speaker note (Baran):**
> We split the code into two parts. My modules read the sequences, compute statistics and distances, and draw the dot plots. Mustafa's modules do the alignments. The file main.py runs both parts in order and saves all figures and tables in the outputs folder. So the whole project can be reproduced from start to finish with one command.

### Slide 4 — Nucleotide composition and GC content
- Figure: `A1_base_composition_gc.png`.
- GC content: human **65.8%**, mouse **66.0%**, zebrafish **60.0%**.
- Most frequent amino acids in human: S 11.4%, G 11.0%, A 8.2%, P 8.2%.

**Speaker note (Baran):**
> The first analysis is base composition. In the two mammals the GC content of SOX2 is about 66 percent, and in zebrafish it is 60 percent. G and C are joined by three hydrogen bonds, A and T by two, so DNA with a high GC content is more stable. On the protein side, serine, glycine, alanine and proline are very common. They point to flexible, low-complexity regions outside the domain, and we will see these again in the dot plots.

### Slide 5 — Hamming and Levenshtein distance
- Figure: `A2_levenshtein_example_table.png` (CACGTTA → CACTTA, distance 1).

| Pair (protein) | Hamming (first N positions) | Levenshtein |
|---|---|---|
| Human–Mouse | 84.5% | **3.8%** (12 edits) |
| Human–Zebrafish | 88.3% | **12.6%** (40 edits) |

- Message: Hamming cannot see indels, Levenshtein can.

**Speaker note (Baran):**
> We used two distances to measure how different two sequences are. Hamming distance only checks whether the letters at the same position differ. It needs sequences of equal length and cannot see insertions or deletions. Levenshtein uses dynamic programming to find the smallest number of insertions, deletions and substitutions. In the example table, one deletion is enough. The result on real data is striking: for the human and mouse proteins, Hamming reports an 84 percent difference, but Levenshtein only about 4 percent. The reason is a 2 amino acid insertion near the start of the mouse protein. After that point every position is shifted, and Hamming counts most of them as different. So for homologous sequences we need a measure that recognises insertions and deletions.

### Slide 6 — Dot plot and noise filter (DNA)
- Figure: `A3_dotplot_dna_human_vs_mouse.png`.
- Rule: draw a dot if a window of length W has at least T matches.
- Dot density: W=1 → **27.9%**, W=3 → 2.4%, W=5 → 0.31%, W=7 → **0.10%**.

**Speaker note (Baran):**
> In a dot plot we write one sequence on the horizontal axis and the other on the vertical axis, and we put a dot wherever the letters match. DNA has only 4 letters, so in the raw plot on the left almost 28 percent of the cells are filled, mostly by chance, and the plot turns black. To solve this we used a sliding window: instead of single letters we look at a piece of length W and draw a dot only if at least T letters match. As W grows, the dot density falls from 28 percent to 0.1 percent, and what remains is mainly the diagonal that shows the real similarity. In GC-rich DNA, looser thresholds did not reduce the noise, so for DNA we required the whole window to match.

### Slide 7 — Protein dot plot and HMG-box
- Figure: `A3_dotplot_protein_human_vs_zebrafish.png` (dashed box = HMG-box).
- The main diagonal runs from start to end; it is unbroken inside the HMG-box.
- Small dense blocks near positions ~20 and ~145 are repetitive, low-complexity regions.

**Speaker note (Baran):**
> Proteins have 20 different amino acids, so there is less noise, but the filter still helps. Human and zebrafish separated about 430 million years ago, and yet the diagonal is visible from start to end. The red box is the HMG-box domain, and here the line does not break at all. The small dense squares come from glycine and alanine repeats.

### Slide 8 — Repeats and indel shifts
- Left: `A4_dotplot_self_human_protein_repeats.png`. Right: `A5_indel_zoom_protein_human_vs_mouse.png`.
- Near position 19 the diagonal shifts by **+2**: a 2 aa insertion in mouse. In DNA the same place shows a **6 nt** shift.

**Speaker note (Baran):**
> When we compare a sequence with itself, the main diagonal is always complete. The interesting parts are the extra lines and blocks beside it, because they show repeats. In the zoomed plot on the right you see human and mouse: around amino acid 19 the diagonal moves two units to the right. This means the mouse protein has a 2 amino acid insertion. In the DNA there is a 6 nucleotide shift at the same place. Six is a multiple of three, so the reading frame is not broken. Our code finds this shift automatically. That is the end of the graphical analysis. Mustafa will now explain how we measured this similarity numerically.

---

## PART B — MUSTAFA

### Slide 9 — Global and local alignment (concept)
- Needleman–Wunsch (global): aligns end to end; the first row and column hold gap penalties; traceback starts at the **bottom-right corner**.
- Smith–Waterman (local): negative values become 0; traceback starts at the **largest value** and stops at 0.
- Both run in O(n·m) time. Settings: BLOSUM62, gap open −10 / extend −0.5 (EMBOSS needle/water default).

**Speaker note (Mustafa):**
> Now we turn the similarity Baran showed into numbers. There are two main algorithms. Needleman–Wunsch does global alignment: it aligns two sequences from start to end and begins the traceback at the bottom-right corner of the score table. Smith–Waterman does local alignment: it sets negative values to zero, starts from the cell with the highest score and traces back until it reaches zero. So it finds only the most similar region. Both use dynamic programming, and their running time is proportional to the product of the two lengths. The results on the next slides were computed with Biopython's PairwiseAligner. We also have our own implementation, which I will show on slide 16, and it gives the same optimal scores.

### Slide 10 — Global alignment: human vs mouse
- Files: `B1_global_NW_protein_human_vs_mouse.txt`, `B1_global_NW_dna_human_vs_mouse.txt`.
- Protein: identity **96.2%**, similarity 97.5%, **1 gap (2 aa)**, score 1622.5.
- DNA: identity **94.1%**, **1 gap (6 nt)**.

**Speaker note (Mustafa):**
> For human and mouse, which are close relatives, we used global alignment. The proteins are 96 percent identical and the alignment has only one gap, 2 amino acids long. This is exactly the shift Baran saw in the dot plot. In the DNA there is also a single gap of 6 nucleotides at the same place. So the graphical and the numerical method confirm each other.

### Slide 11 — Local alignment and finding the HMG-box
- Human vs zebrafish (SW): identity 86.8%; the alignment covers positions 1–317.
- **Human SOX2 vs human SRY (SW):** the region found is SOX2 **31–200**, which contains **100%** of the HMG-box (41–109).
- The same pair: **25.6%** identity globally, **45.6%** locally.

**Speaker note (Mustafa):**
> The human and zebrafish SOX2 proteins are similar from start to end, so local alignment also took almost the whole sequence. To show the real strength of local alignment we used SRY as a control. SRY belongs to the same family but shares only the HMG-box with SOX2. Smith–Waterman found positions 31 to 200 in SOX2, and this region contains the whole HMG-box. If we align the same two proteins globally, identity drops to 26 percent, because the global method also forces the unrelated ends to align and dilutes the conserved domain. Local alignment leaves those unrelated ends out and goes straight to the region with the domain.

### Slide 12 — BLOSUM62 vs PAM250
- Figure: `B3_matrix_comparison_BLOSUM62_vs_PAM250.png`.
- Identity is almost the same (human–zebrafish 86.8 / 86.8); similarity is higher with PAM250 (91.5 → **95.3**; SOX2–SRY local 63.7 → **70.3**).
- Raw scores are on different scales (W–W: 11 in BLOSUM62, 17 in PAM250).

**Speaker note (Mustafa):**
> Protein alignment needs a scoring matrix, which gives a score to every pair of amino acids. BLOSUM62 was derived from real conserved protein blocks and is the usual choice for close to medium relationships. PAM250 was calculated from closely related sequences and extrapolated to a long evolutionary time. It assumes a distant relationship and is more tolerant of similar amino acid changes. In our results the identity percentages stayed almost the same, but PAM250 raised the similarity percentage, especially for the distant pair, SOX2 and SRY. One warning: the two matrices use different scales, so comparing raw scores is misleading. We should compare the percentages.

### Slide 13 — Linear vs affine gap penalty
- Figure: `B4_gap_model_comparison_linear_vs_affine.png`.
- Human vs zebrafish: linear −1 → **10 gaps**, mean length 1.2; affine −10/−0.5 → **2 gaps**, mean length 2.0.
- Human vs mouse: linear −1 splits the single real indel into 5 pieces; every other setting gives 1 gap.
- Formula: linear = g × L, affine = open + extend × (L − 1).

**Speaker note (Mustafa):**
> The gap penalty is the cost of adding a gap to the alignment. In the linear model every gap character costs the same. In the affine model opening a gap is expensive and extending it is cheap. When the penalty is very small, for example linear minus 1, the algorithm scatters small gaps everywhere: for human and zebrafish we got 10 separate gaps. With the affine model this drops to 2, and the gaps are longer. Affine is more realistic biologically, because one mutation event often inserts or deletes several letters at once. For human and mouse, linear minus 1 also splits one real insertion into 5 pieces, while affine correctly shows it as a single gap.

### Slide 14 — Identity and evolutionary distance
- Figure: `B7_identity_vs_divergence_time.png`.
- Identity with human SOX2 (protein / DNA), divergence times are TimeTree medians:
  mouse ~87 Mya **96.2% / 94.1%** · chicken ~319 Mya **93.4% / 85.3%** · frog ~352 Mya **88.4% / 80.2%** · zebrafish ~429 Mya **86.8% / 81.4%**.
- HMG-box: 100% / 98.6% / 98.6% / 97.1%. Outside the domain: 96.0% / 91.9% / 85.9% / 84.3%.
- Chicken and frog are used only in this analysis (B7).
- Share of DNA differences at the 3rd codon position: human–mouse **88%**, human–zebrafish **72%**.

**Speaker note (Mustafa):**
> We aligned human SOX2 globally with four vertebrates. We added chicken and frog to fill the gap between mouse and zebrafish. The horizontal axis is the time since each species separated from the human line. Mouse separated about 87 million years ago and its protein is 96 percent identical. Chicken is at 93 percent, frog at 88, and zebrafish, which separated about 430 million years ago, at 87. So the older the separation, the lower the protein identity. The yellow line is the HMG-box: it stays between 97 and 100 percent in all four species, almost flat. The decrease comes from outside the domain. We also noticed that DNA identity is always lower than protein identity. In mouse and zebrafish, 72 to 88 percent of the DNA differences are at the third codon position. Because the genetic code is degenerate, these changes usually do not change the amino acid. So natural selection preserves the protein sequence; this is called purifying selection.

### Slide 15 — Conservation profile: HMG-box
- Figure: `B5_conservation_profile_hmgbox.png`.
- Identity inside / outside the HMG-box: mouse **100% / 96%**, zebrafish **97.1% / 84.3%**, SRY **66.7% / 31.7%**.

**Speaker note (Mustafa):**
> This plot shows identity along human SOX2 in windows of 15 amino acids. The yellow area is the HMG-box. The domain is 100 percent identical in mouse and 97 percent in zebrafish, while outside the domain zebrafish drops to 84 percent. With SRY the difference is even clearer: 67 percent inside the domain and 32 percent outside. So the functional region that binds DNA was conserved through evolution, while changes accumulated in the flexible regions outside it.

### Slide 16 — Our own NW/SW implementation
- Files: `src/dp_align.py`, `B6_nw_dp_table_example.png`, `B6_scratch_vs_biopython_validation.csv`.

**Speaker note (Mustafa):**
> We did not want to only run a ready-made library, so the project also includes Needleman–Wunsch and Smith–Waterman written from scratch with NumPy. For the affine gap penalty it uses the Gotoh algorithm with three tables: M keeps the best score ending in a match or mismatch, and X and Y keep the best score ending in a gap in one of the two sequences. For Smith–Waterman, M gets an extra zero option and the traceback starts at the largest cell. The table on the left is the GATTACA example we solved by hand in class; the orange cells are the traceback path. We compared this implementation with Biopython in all 14 settings used in the project, and the optimal scores are exactly the same. Only with the linear minus 1 penalty is the score the same but the alignment different: there is more than one optimal alignment with that score, and the two programs break the tie differently.

### Slide 17 — Live demo (Baran first, then Mustafa)
- Baran: `python demo.py distance CACGTTA CACTTA` → `python demo.py dotplot --type dna -w 1 -t 1` → `python demo.py dotplot --type dna -w 7 -t 7` → `python demo.py dotplot --type protein -w 5 -t 3`
- Mustafa: `python demo.py nw GATTACA GCATGCU` → `python demo.py sw GATTACA GCATGCU` → `python demo.py align --pair sox2-sry --mode local` → `python demo.py align --pair sox2-sry --mode global`
- Before you start: activate `.venv`, set `$env:PYTHONIOENCODING="utf-8"`, use a large terminal font. Close each dot plot window before the next command.
- The program prints its messages in Turkish, so say in English what is on the screen: *mesafe* = distance, *skor* = score, *özdeşlik* = identity, *boşluk* = gap, *kayma* = shift.

**Speaker note (Baran):**
> Now we will run the code live. First I show the Levenshtein table. Then I open the DNA dot plot without a filter: more than a quarter of the matrix is filled. When I set the window to 7, mainly the diagonal is left. In the protein dot plot the program finds the 2 amino acid insertion of the mouse near position 19 by itself.

**Speaker note (Mustafa):**
> I run the GATTACA example we solved by hand in class with our own Needleman–Wunsch code; the table and the traceback path are on the screen. In local mode the same sequences give only the best matching part. Finally, on real data, I align SOX2 and SRY with our own Smith–Waterman: the score is 348, the same as Biopython, and the aligned region contains the HMG-box. In global mode the identity of the same pair drops to 26 percent.

### Slide 18 — Conclusion (Mustafa starts, Baran closes)
- Dot plots and dynamic programming found the same indel and the same conserved region.
- Measures that recognise indels are essential for homologous sequences.
- Close species → global alignment; domain search and distant sequences → local alignment.
- The HMG-box of SOX2 is almost unchanged across the vertebrates we compared.

**Speaker note (Mustafa):**
> To sum up: the graphical method and dynamic programming gave the same answer. Both showed the same insertion in mouse and the same conserved region. Global alignment is the right choice for close species, and local alignment for finding a domain. The gap penalty and the scoring matrix also affect the result directly.

**Speaker note (Baran):**
> The whole project is in Python and can be reproduced with one command. The code, the data and all outputs are in our shared repository. Thank you for listening. We are happy to take your questions.

### Slide 19 — References
- Keep this slide on the screen during the questions.

---

## Possible questions and short answers

**For Baran:**
- *Why is there so much noise at W=1?* DNA has 4 letters, so two random letters match with a probability of about 1/4. The high GC content raises this a little.
- *What happens if W is very large?* The noise disappears, but short similar regions are lost too, so sensitivity drops.
- *What is the complexity of Levenshtein?* Time is O(n·m). Memory can be reduced to O(m) by keeping only two rows, and our code does this.
- *Why the CDS and not the mRNA?* The UTRs are not translated and vary a lot between species. The CDS corresponds directly to the protein.

**For Mustafa:**
- *Where do global and local alignment differ in the table?* In local alignment negative values become 0 and the traceback starts at the largest cell. In global alignment the first row and column hold gap penalties and the traceback starts at the bottom-right corner.
- *Why open −10 and extend −0.5?* These are the defaults of EMBOSS needle and water. They make opening a gap expensive and extending it cheap.
- *Which matrix is better?* BLOSUM62 is the standard choice for close species. PAM250 was designed for distant relationships; it raises similarity but can be too tolerant for close sequences.
- *Why does the SRY local alignment extend to position 200?* The extension penalty is small (−0.5), so the alignment runs past the domain. Most of the identity is still in the HMG-box, as the conservation profile shows.
- *Why is frog DNA less similar to human than zebrafish DNA?* The difference is small (80.2% vs 81.4%). Between distant species the same site can change more than once (saturation), so raw DNA identity no longer separates distances well. Protein identity gives the expected order (88.4% vs 86.8%).
