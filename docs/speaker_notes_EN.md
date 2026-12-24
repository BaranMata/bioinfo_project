# Presentation Plan and Speaker Notes

**Topic:** Comparative DNA and Protein Sequence Alignment Using Dot Plot Matrices and Dynamic Programming Algorithms (Needleman–Wunsch & Smith–Waterman) in Python

**Timing:** 5 minutes per person, including the demo. 10 minutes in total, then 5 minutes of questions. The course rule asks for **at least 10 minutes** including a live demonstration, so do not rush.

| Who | Slides | Content | Time |
|---|---|---|---|
| Baran | 1–5 | Introduction, data, distances, dot plots, indels | 3:20 |
| Baran | 6 | Live demo: distances and dot plots | 1:40 |
| Mustafa | 7–11 | NW / SW, results, our own code, settings, homology | 3:15 |
| Mustafa | 12 | Live demo: NW and SW | 1:25 |
| Mustafa | 13 | Conclusion and thanks | 0:20 |
| — | 14 | References (not presented; can stay on screen during questions) | — |

Slides: `SOX2_Slides_EN.pdf` / `SOX2_Slides_EN.pptx` (the same notes are in the PowerPoint notes pane). Turkish version: `SOX2_Sunum.pdf` / `.pptx` and `sunum_plani_ve_konusma_notlari.md`. All numbers come from `outputs/A_baran/A_summary.txt` and `outputs/B_mustafa/B_summary.txt`.

## Before the presentation (demo set-up)

1. Start the interface in the project folder and leave the browser open:
   ```powershell
   .\.venv\Scripts\python.exe -m streamlit run app.py
   ```
2. The page opens at `http://localhost:8501`. If the text is too small, zoom in with `Ctrl` and `+`.
3. Try all demo steps once, then reload the page (`F5`) to reset the settings.
4. Keep the slides and the browser open and switch with `Alt+Tab`.
5. If the interface does not start, slides 6 and 12 list the expected results; talk through those. Terminal backup: `python demo.py dotplot --type protein -w 5 -t 3` and `python demo.py align --pair sox2-sry --mode local`.

**The interface is in Turkish.** Words to translate while you show it: *Mesafeler* = distances, *Hesapla* = calculate, *Pencere* = window, *Eşik* = threshold, *Nokta sayısı* = number of dots, *Köşegen kayması* = diagonal shift, *Gerçek veri hizalama* = real data alignment, *Hizala* = align, *Skor* = score, *Özdeşlik* = identity, *Boşluk* = gap.

---

## PART A — BARAN (5:00)

### Slide 1 — Title (0:20)

**Speaker note (Baran):**
> Hello, we are Baran and Mustafa. We compared the same gene in different species, and we did it in two ways: graphically with dot plots, and numerically with dynamic programming. I will present the data, the distances and the dot plots. Then Mustafa will explain the alignment algorithms.

### Slide 2 — Data set (0:40)

**Speaker note (Baran):**
> Our gene is SOX2. It is a transcription factor that is important in stem cells and in the development of the nervous system. It binds DNA through a domain called the HMG-box. Our question is: how similar is this gene in human, mouse and zebrafish, and which region is conserved? We took the proteins from UniProt and the DNA from NCBI. For DNA we used only the coding region, the CDS, so DNA and protein cover the same region. SRY is our control. It shares only the HMG-box with SOX2.

### Slide 3 — Distance measures (0:50)

**Speaker note (Baran):**
> We measured the difference between two sequences in two ways. Hamming compares the letters at the same position, so it cannot see insertions or deletions. Levenshtein is the smallest number of insertions, deletions and substitutions that turns one sequence into the other, and we find it with dynamic programming. The result is striking. For the human and mouse proteins, Hamming shows a difference of 84.5 percent, but Levenshtein shows only 3.8 percent. The reason is a two amino acid insertion near the start of the mouse protein. After that point everything is shifted, and Hamming counts most of the shifted letters as different.

### Slide 4 — Dot plot (0:50)

**Speaker note (Baran):**
> In a dot plot we write one sequence along the rows and the other along the columns, and we put a dot where they match. DNA has only four letters, so in the raw plot on the left about 28 percent of the cells are filled, and most of these matches are random. The solution is a sliding window. Instead of single letters we compare pieces of length W, and we draw a dot only if there are at least T matches. With a window of 7 the density falls to 0.1 percent. What remains is the main diagonal, which is the real similarity.

### Slide 5 — Finding indels (0:40)

**Speaker note (Baran):**
> Here we zoom in on the start of the human and mouse proteins. Near amino acid 19 the diagonal moves by two positions. This is exactly the two amino acid insertion from before. In the DNA there is a shift of six nucleotides at the same place. Six is a multiple of three, so the reading frame is kept. Inside the HMG-box the diagonal never breaks, even for zebrafish. Now let me show this live.

### Slide 6 — Live demo, Part A (1:40)

| Step | What to do | Expected result |
|---|---|---|
| 1 | Tab **Mesafeler**. `CACGTTA` and `CACTTA` are already filled in. | Levenshtein 1, Hamming undefined |
| 2 | Button **Hesapla** further down (protein). | Human–Mouse: 84.54% / 3.76% |
| 3 | Tab **Dot plot**, Protein and Fare (mouse). **Pencere W** = 1. | 7,022 dots, 6.94% |
| 4 | **Pencere W** = 5 (T becomes 3 by itself). | 707 dots, 0.70%; in the table position 19, +2 |

**Speaker note (Baran):**
> This interface calls the code we wrote ourselves. Here are two short sequences; in the second one the G is deleted. Levenshtein gives 1. Hamming is undefined because the lengths are different. Now the same calculation on the real data: 84.5 percent against 3.8 percent. Next, the dot plot. With a window of 1 there are about seven thousand dots, and the plot is noisy. I change the window to 5. Now about seven hundred dots are left and the diagonal is clear. The red box is the HMG-box. In the table on the right, our code found the shift by itself: position 19, plus 2. Mustafa will now explain how we measure this similarity with numbers.

---

## PART B — MUSTAFA (5:00)

### Slide 7 — Global and local alignment (0:45)

**Speaker note (Mustafa):**
> Thank you, Baran. We used two algorithms. Both fill a score table, and each cell is the best of three choices: from the diagonal it is a match or a mismatch, from above or from the left it is a gap. Needleman–Wunsch is global. It aligns both sequences from end to end, and the traceback starts at the bottom-right corner. Smith–Waterman is local. It sets negative values to zero, starts at the largest cell and stops at zero. So it finds only the most similar region.

### Slide 8 — Results on real data (0:45)

**Speaker note (Mustafa):**
> At the top is the global result. The human and mouse proteins are 96 percent identical, with a single gap of two amino acids. This is the same place as the shift Baran showed in the dot plot, so the two methods confirm each other. At the bottom is the local result for SOX2 and SRY. Smith–Waterman found the region from 31 to 200, and the whole HMG-box is inside it. The local identity is 45.6 percent. If we align the same pair globally, it falls to 25.6 percent.

### Slide 9 — Our own implementation (0:35)

**Speaker note (Mustafa):**
> We did not only call a library. We wrote both algorithms from scratch with NumPy. For affine gap penalties we used the Gotoh method, which keeps three tables instead of one. Then we compared our results with Biopython: in 14 out of 14 settings the optimal score is the same. We used Biopython for checking and for the batch comparisons, and we took the BLOSUM and PAM tables from it.

### Slide 10 — Scoring settings (0:35)

**Speaker note (Mustafa):**
> The settings change the result. With a linear penalty every gap letter costs the same, and if the cost is small, the algorithm puts many small gaps everywhere. With an affine penalty it is expensive to open a gap but cheap to extend it. For human and zebrafish the number of gaps fell from 10 to 2. This is more realistic, because one mutation can insert several letters at once. For the matrices, identity stayed almost the same, and PAM250 gave a higher similarity.

### Slide 11 — Evolutionary homology (0:35)

**Speaker note (Mustafa):**
> Here we also added chicken and frog. The earlier two species separated, the lower the protein identity: 96 percent for mouse and 87 percent for zebrafish. But the yellow line, the HMG-box, always stays above 97 percent. Most DNA differences are at the third codon position, and they usually do not change the amino acid. So selection protects the protein. Now let me show the algorithms live.

### Slide 12 — Live demo, Part B (1:25)

| Step | What to do | Expected result |
|---|---|---|
| 1 | Tab **NW / SW tablosu**. `GATTACA` and `GCATGCU` are filled in, NW is selected. | Score 0, orange path from corner to corner |
| 2 | Select **SW (lokal)**. | Score 2, only `AT`–`AT` |
| 3 | Tab **Gerçek veri hizalama**. SOX2–SRY and SW are already selected. Click **Hizala**. | 348 = 348, 45.61% |
| 4 | Select **NW (global)** and click **Hizala** again. | 268 = 268, 25.6% |

**Speaker note (Mustafa):**
> I start with a small example. The orange cells are the traceback path. In global alignment it goes from the bottom-right corner back to the start. When I select local, the path becomes short, and only the common piece AT is left. Now the real data: SOX2 and SRY with Smith–Waterman. Our score is 348, and Biopython also gives 348. The identity is 45.6 percent. Now I align the same pair globally: 25.6 percent, because the unrelated ends are aligned too. This is why we chose the local method to search for a domain.

### Slide 13 — Conclusion (0:20)

**Speaker note (Mustafa):**
> To sum up, dot plots and dynamic programming showed the same indel and the same conserved region. Global alignment suits close species, and local alignment suits domain search. The HMG-box of SOX2 has hardly changed during evolution. Thank you for listening. We are happy to take your questions.

### Slide 14 — References

Not presented. Slide 13 or 14 can stay on the screen during the questions.

---

## Possible questions and short answers

**For Baran:**
- *Why is there so much noise at W=1?* DNA has 4 letters, so two random letters match with a probability of about 1/4. The high GC content raises this a little.
- *What happens if W is very large?* The noise disappears, but short similar regions are lost too, so sensitivity drops.
- *What is the complexity of Levenshtein?* Time is O(n·m). Memory can be reduced to O(m) by keeping only two rows, and our code does this.
- *Why the CDS and not the mRNA?* The UTRs are not translated and vary a lot between species. The CDS corresponds directly to the protein.
- *What does the GC content show?* Human 65.8%, mouse 66.0%, zebrafish 60.0%. A G–C pair has 3 hydrogen bonds and an A–T pair has 2, so DNA with more GC is more stable.
- *What do the short sequences in the demo mean?* They are small examples that can be followed by hand. The real results come from the sequences in `data/`.

**For Mustafa:**
- *Where do global and local alignment differ in the table?* In local alignment negative values become 0 and the traceback starts at the largest cell. In global alignment the first row and column hold gap penalties and the traceback starts at the bottom-right corner.
- *Why open −10 and extend −0.5?* These are the defaults of EMBOSS needle and water. They make opening a gap expensive and extending it cheap.
- *Which matrix is better?* BLOSUM62 is the standard choice for close species. PAM250 was designed for distant relationships; it raises similarity but can be too tolerant for close sequences.
- *Why does the SRY local alignment extend to position 200?* The extension penalty is small (−0.5), so the alignment runs past the domain. Most of the identity is still in the HMG-box, as the conservation profile shows.
- *Why is frog DNA less similar to human than zebrafish DNA?* The difference is small (80.2% vs 81.4%). Between distant species the same site can change more than once (saturation), so raw DNA identity no longer separates distances well. Protein identity gives the expected order (88.4% vs 86.8%).
- *Why does your alignment differ from Biopython only at linear −1?* The score is the same (1503). There is more than one optimal alignment with that score, and the two programs break ties in a different order.
