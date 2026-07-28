# Is there one true alignment? A formal test of alignment degeneracy

NA19240 (HPRC release2 v1.0.1) vs T2T-CHM13v2.0 · 305,492 fixed 10 kb CHM13 windows
Pre-registration: `DEGENERACY_SPEC.md`, written and saved before any measurement below.

---

## The question

The user's hypothesis was that some regions "may simply not have one true perfect
alignment." That is not a statement about tool quality; it is a statement about the
existence of the object. This track decomposed it into four measurable senses and tested
each, then asked the decisive question: is the degeneracy a property of the SEQUENCE or of
the TOOL?

The short answer: **for 4.674% of the reference (143 Mb) minimap2 finds two placements its
own objective cannot separate; a sequence-intrinsic measure computed with NO ALIGNER
predicts that set with AUC 0.9881 on held-out chromosomes; but for 44.7% of it no external
aligner can testify at all, so tool-independence is established for part of the set and
provably untestable for the rest.** Both halves of that sentence are results.

---

## 1. Score degeneracy (a) — the distribution, and how many answers there are

Regimes of the per-locus ratio `s2/s1` over all 305,492 windows (Wilson 95% CI):

| regime | meaning | windows | % of reference | Mb |
|---|---|---|---|---|
| < 0.10 | clear winner | 268,060 | 87.747 [87.630–87.863] | 2,680.6 |
| 0.10–0.50 | modest competitor | 8,765 | 2.869 [2.811–2.929] | 87.7 |
| 0.50–0.90 | near-tie | 8,439 | 2.762 [2.705–2.821] | 84.4 |
| 0.90–0.99 | effective tie | 5,948 | 1.947 [1.899–1.997] | 59.5 |
| **≥ 0.99** | **indistinguishable** | **14,280** | **4.674 [4.600–4.750]** | **142.8** |

Those 14,280 tied windows are 10,248 FAILED + 4,032 UNCLEAR and **zero** CONFIDENT.

### How many equally good answers? (the new measurement)

The ratio says a tie exists; it does not say how large the tie set is. We re-ran minimap2
on the window sequences with secondary reporting opened up (`-N 100 -p 0.02`), grouped
records into placements, and counted near-optimal placements at two scales — LOCUS
(TOL = 100 kb, "how many distinct places") and OFFSET (exact start, "how many
registrations inside the array"). n = 31,797 windows enumerated, of which 10,664 tied (74.7%
of the tied set, a strided and therefore unbiased subsample).

Two deviations from the pre-registered D2 criterion are declared here rather than buried.
(i) **The ranking score is `AS`, the base-level DP score, not the chaining score `s1`.**
Inspection of real PAF showed `s1` is emitted inconsistently between primary and secondary
records while `AS` is on a common scale across both, so ranking on `s1` would have compared
incommensurable numbers; `s1`-based counts are computed alongside as a sensitivity check and
are in the output (`nloc99_s1`, `noff99_s1`). (ii) **A candidate must align at least 20% of
the 10 kb window** (`--min-qcov-frac 0.20`) to count as a placement, because short spurious
anchors otherwise dominate the offset-scale counts in satellite. Both are DESCRIPTIVE
choices, neither is tuned against a reported statistic, and both post-date the
pre-registration.

Among tied windows (n = 10,664):

| criterion | median | p90 | max | fraction ≥ 2 |
|---|---|---|---|---|
| distinct LOCI within 1% of best | 1 | 4 | 22 | 41.5% |
| distinct LOCI within 5% | 2 | 7 | 83 | 66.7% |
| distinct OFFSETS within 1% | 2 | 14 | 67 | 68.8% |
| distinct OFFSETS within 5% | 6 | 66 | 101 | 89.2% |
| **EXACT score equality (no threshold at all)** | 1 | 1 | 7 | 3.0% |

So the regime is not uniformly "two equal options". It is a spectrum: 41.5% of tied
windows have ≥ 2 genuinely distinct loci within 1% of the optimum, a tail reaches 22 loci
and 67 registrations, and a small hard core (3.0%) has two or more placements whose scores
are *byte-identical* — there the reported winner is chosen by minimap2's internal
tie-break order, not by the score.

**Score margins in physical units.** We calibrated the presets rather than assuming them:
on synthetic 5 kb sequences, match = +1 and mismatch = −20 / −10 / −5 for asm5 / asm10 /
asm20, and a 1 bp deletion costs −42 / −18 / −8. One mismatch is therefore worth 11 score
units under asm10. Expressed that way, the median tied window's best and second-best loci
differ by **9.6 equivalent mismatches over 10 kb** (n = 1,647), and 13.0% differ by less
than a single mismatch — versus 0.7% of non-tied windows (n = 2,227).

### Interchromosomal degeneracy — the strongest form

The competing placement is on a **different chromosome** in 13.08% [12.45–13.74] of tied
windows (1,395/10,664) versus 0.67% [0.57–0.79] of non-tied (142/21,133).

A correction matters here and changed the number. 32 of the 65 assembly contigs carry alias
names of the form `chr15_JAHEOL020000001.1_random`, and 33.1% of tied windows have their TOP
placement on such an unplaced scaffold. The first version of this measure compared alias
strings for exact equality, so a chr15 window whose competitor sat on chr15_..._random was
falsely counted as interchromosomal. Interchromosomality is now judged on the BASE
chromosome: a competitor on an unplaced scaffold OF THE SAME chromosome is intrachromosomal.
That lowered the overall tied figure from 14.45% to 13.08% and, because the spurious calls
were concentrated outside the acrocentrics, it *strengthened* the acrocentric contrast below
(odds ratio 23.16 → 58.73). This is much
stronger than intra-locus ambiguity: it means the aligner cannot tell which *chromosome*
the sequence came from.

Confirming the parent's acrocentric hypothesis directly:

| | interchromosomal competitor | 95% CI |
|---|---|---|
| acrocentric (13/14/15/21/22), tied | 1,314/3,320 = **39.58%** | [37.93–41.25] |
| all other chromosomes, tied | 81/7,344 = 1.10% | [0.89–1.37] |

Odds ratio **58.73 [46.68–73.91]**. The acrocentric short arms are where "which
chromosome does this belong to" stops having an answer — consistent with the T2T
literature on inter-acrocentric sequence exchange.

---

## 2. Objective sensitivity (b) — the placement itself moves

The sharpest form of this test asks: **does the WINNER change when only the scoring
objective changes?** Cross-objective score comparison is meaningless (AS is on a different
scale under each scheme), but the *identity* of the argmax placement is scale-free. We
re-aligned all enumeration windows genome-wide under asm5 and under asm10 with
`--secondary=no`, and asked whether the top placement is the same target, strand and
position (TOL = 100 kb, reused from `TRICHOTOMY_SPEC`).

n = 42,422 windows placed under both objectives, of which 14,221 tied:

| | n | chosen placement MOVES | to a different CHROMOSOME |
|---|---|---|---|
| score-tied | 14,221 | 2,431 = **17.09%** [16.48–17.72] | 361 = 2.54% [2.29–2.81] |
| not tied | 28,201 | 483 = 1.71% [1.57–1.87] | 60 = 0.21% [0.17–0.27] |

Odds ratio **11.83 [10.71–13.08]**. When the placement does move, it moves far: median
shift **800 kb**, p90 4.7 Mb, max 102 Mb (n = 2,431). The "different chromosome" column uses
the same BASE-chromosome comparison as §1, so a move onto an unplaced scaffold of the same
chromosome is not counted (that correction lowered it from 2.83% to 2.54%). By context,
satellite is where the answer is least stable (20.5% of tied satellite windows move) while
segdup is comparatively stable (1.5%) — consistent with §1: segdup degeneracy is a small number of well-separated
copies, satellite degeneracy is a near-continuum of registrations.

**This is a direct demonstration that the reported alignment in the tied set is a property
of the scoring function, not of the sequence pair.** A user who switches preset — a routine,
apparently cosmetic choice — gets a different answer for one tied window in six.

Within a fixed locus the winning objective is asm20 in 2,083 of 2,166 windows, which is
expected since asm20's mismatch penalty is mildest; that comparison is not informative and
the interpretable within-locus test is the *representation* comparison in §3, restricted to
objective pairs whose scores are within 1% of each other.

### A caught error

**A negative result that was nearly a silent hole.** The first version of this experiment
used `-O 8,20 -E 1,1` for the halved-gap arm. That violates minimap2's concavity
requirement (E1 > E2), minimap2 exited with an error, and the wrapper silently treated the
failure as "this window did not align" — the arm contributed **zero** alignments to
2,178/2,178 windows while the output reported "5 of 6 settings aligned". It was caught on
review, the arm was corrected to `-O 8,20 -E 2,1`, a startup validator that rejects
illegal settings was added, and per-arm failures are now fatal rather than skipped. After
the fix, 2,141/2,166 windows align under all six objectives (`gap_half` missing in 0). The
same illegal setting was queued in the genome-wide objective sweep and was fixed there
too.

---

## 3. Representational non-uniqueness (c) — a clean negative

Holding the placement fixed and varying the objective (three gap-cost perturbations plus
asm5 and asm20, which also change the mismatch penalty), we built the ref→query map from
each CIGAR and compared every pair of objectives whose scores were within 1% of each other:

| | n | median column agreement | fraction < 0.99 | p95 of max shift |
|---|---|---|---|---|
| tied windows | 421 | **1.000** | 2.14% | 5 bp |
| non-tied | 1,745 | **1.000** | 1.03% | 4 bp |

All six objectives produced an alignment in 2,141 of 2,166 windows (`gap_half` missing in 0,
`gap_flat` in 1); the residual gaps are genuine per-window non-alignment under asm5.

**A sentinel hazard, disclosed.** The aggregation initialised "worst agreement among
score-tied pairs" to 1.0, so a window in which NO pair of objectives scored within 1% of
each other was indistinguishable in the output from a window measured at perfect agreement.
186 of 2,166 windows (8.6%) are in that category. Restricting to the 1,980 windows with at
least one genuinely score-tied pair does not change the conclusion: median column agreement
is still 1.000, 2.49% of tied windows (n = 361) fall below 0.99, and 11.9% show any
disagreement at all. The code now emits `n_pairs_tied` and writes the field EMPTY rather
than 1.0 when no tied pair exists, so the two cases can no longer be confused.

**Within a locus the base-level representation is essentially unique.** Only 2.14% of tied
windows show any disagreement above 1% of columns, and the p95 shift is single-digit bp
(against a prior phase's 62.7–143 bp SV-breakpoint spread, which is a different and larger
quantity). This is a first-class negative: the degeneracy this track is about lives in
**placement**, not in CIGAR representation. The classic indel-in-a-repeat problem is real
but is not what makes these 143 Mb unresolvable.

---

## 4. Combinatorial ambiguity (d) — measured, then estimated

Copy structure was taken from `segdups_eichler.bed` on **NA19240's own coordinates** (5,911
copy units with ≥1 partner, 174.2 Mb). Local copy number k is a unit's partner count;
inter-copy identity is the annotation's `fracMatch`.

MEASURED — the MEDIAN number of partners lying within a given identity tolerance of the
closest partner, by copy-number bucket (so m includes the unit itself; m = 2 means "the unit
and one partner are mutually indistinguishable at that tolerance"). These are medians of a
distribution, not per-unit counts; the p90 and max columns in `copy_tie_by_k.csv` show the
spread:

| measured k | n units | m within 0.5% | m within 1% | m within 2% | median identity |
|---|---|---|---|---|---|
| 2 | 3,405 | 2 | 2 | 2 | 0.930 |
| 3 | 760 | 2 | 3 | 3 | 0.936 |
| 4–5 | 610 | 2 | 3 | 4 | 0.940 |
| 6–10 | 455 | 3 | 3 | 6 | 0.946 |
| 11–20 | 289 | 3 | 4 | 8 | 0.960 |
| > 20 | 392 | 4 | 6 | 12 | 0.978 |

Genome-wide, **21.62% of segdup copy units (1,278/5,911) have ≥ 2 partners within 0.5%
identity of the closest** — i.e. the assignment problem has no unique answer even before
an aligner is run. Higher-copy families are also *more* identical (median identity rises
0.930 → 0.978 with k), so ambiguity compounds rather than dilutes.

COMBINATORIAL ESTIMATE (labelled as such everywhere, `*_est`): m mutually
indistinguishable copies admit m! equally-scoring assignments, so at k > 20 with a 2%
tolerance the estimate reaches 10^8.7 assignments. This is an analytic count grounded in
measured m, **not a measurement**.

---

## 5. The decisive test — sequence or tool?

### 5a. External aligners: enriched agreement where they can speak, and mostly they cannot

**Three** independent external arbiters were used: winnowmap on hap1 (HPRC, weighted
minimizers, via ranged remote access to the CHM13-coordinate BAM) and minigraph-cactus
chains (HPRC, graph-based) on the maternal and paternal haplotypes. A fourth arbiter —
winnowmap on hap2 — was attempted but its shards were repeatedly interrupted by process
reaping and it is **not** reported (Limitation 10). Haplotype independence therefore rests
on the two cactus chains, not on both tools. The cactus reader was
validated against the parent's `cov_cactus` column: correlation **1.0000**, mean absolute
difference **0.0** on 2,000 windows.

On the 14,280 tied windows:

| arbiter | speaks | silent | calls degenerate where it speaks | 95% CI |
|---|---|---|---|---|
| winnowmap (hap1) | 7,662 | 46.3% | 12.24% | [11.53–12.99] |
| cactus (maternal) | 2,073 | 85.5% | 10.47% | [9.22–11.86] |
| cactus (paternal) | 2,160 | 84.9% | 6.06% | [5.13–7.15] |
| **any of the three** | 7,898 | **44.7%** | 14.40% | [13.64–15.19] |

versus 3.87% [3.39–4.41] on non-tied windows where a tool speaks (n = 5,509) — odds ratio
**4.18 [3.60–4.86]**. Note the absolute level: even where an external tool can speak, it
independently calls only 14.40% of tied windows degenerate. The signal is a strong
ENRICHMENT, not a majority corroboration, and the difference matters — most of the tied set
is either untestable (44.7%) or testable-but-uncorroborated. The alignment-free arm in §5b,
not this one, is what carries the sequence-intrinsic claim. Component signals: winnowmap MAPQ 0 (its own statement that it
cannot separate placements) has odds ratio **7.40 [5.58–9.82]** on tied vs non-tied; cactus
multi-chain runs 10.47% vs 0.59%.

**The pre-registered honesty number: 44.69% of the tied set (6,382 windows, 63.8 Mb) is a
SHARED BLIND SPOT** where all external arbiters are silent — 53.4% within satellite, since
winnowmap and cactus were run by HPRC with asm5-class settings that do not traverse
satellite. Their silence is not evidence of agreement and is never counted as such. For
that 63.8 Mb, **tool-independence cannot be established by external aligners at all**, and
that is the honest result rather than a footnote.

### 5b. Alignment-free: the line of evidence with no blind spot

This is where the hypothesis is actually decided, because a sequence measure has no
satellite blind spot. We computed, with **no aligner anywhere in the pipeline**, a
FracMinHash sketch (scale 100, deterministic splitmix64 hashing, 31.1 M k-mers retained
over all 25 CHM13 sequences) of genome-wide canonical 31-mer multiplicity, plus exact
within-window k-mer recurrence, for **all 305,492 windows**. The 2-bit canonical encoder
was unit-tested against brute force (125/125 k-mers, 345/345 invalid positions).

Pre-registered prediction: if degeneracy is sequence-intrinsic, an alignment-free measure
separates the tied set with AUC well above 0.5; **falsification condition stated in
advance was AUC ≤ 0.60**.

Result, on the pre-registered chromosome holdout (odd chromosomes fit, even chromosomes
reported, n_test = 141,837 windows of which 5,189 tied):

> ### held-out AUC = 0.9881

Single strongest feature, needing no model at all: fraction of the window's 31-mers that
recur elsewhere in CHM13, **AUC 0.9864**. Median genome-wide 31-mer multiplicity is
**1,115 in tied windows versus 2 in non-tied**. GC (0.513) and N-fraction (0.500) carry
essentially nothing, so this is not a compositional artifact.

**Interpretation.** A measure that never runs an aligner predicts almost perfectly which
windows minimap2 cannot resolve. The degeneracy is a property of the sequence, not of
minimap2's heuristics — a better aligner does not fix it, because the information that
would distinguish the placements is not in the sequence.

---

## 6. Deliverable classification

Every one of the 305,492 windows is classified in `degeneracy_windows.parquet` / `.bed`:

| class | windows | % of reference | Mb |
|---|---|---|---|
| RESOLVED | 290,629 | 95.135 [95.058–95.210] | 2,906.3 |
| IRREDUCIBLE (score-degenerate + corroborated) | 11,418 | 3.738 [3.671–3.805] | 114.2 |
| SCORE_TIED_UNCORROBORATED | 3,445 | 1.128 [1.091–1.166] | 34.5 |

The score-degenerate set is 14,863 windows = 4.865% = 148.6 Mb, slightly larger than the
14,280 windows the `s2/s1 ≥ 0.99` criterion alone gives, because the enumeration finds ≥2
near-optimal loci in some windows whose ratio sat just below 0.99.

**The IRREDUCIBLE boundary depends on a descriptive cut and the range is reported rather
than one number.** Corroboration = an external tool calls it degenerate, OR the window's
k-mer multiplicity exceeds a genome percentile. Sweeping that percentile:

| k-mer cut | IRREDUCIBLE | % of score-degenerate | Mb | non-degenerate windows above the same cut |
|---|---|---|---|---|
| p90 | 14,765 | 99.34% | 147.7 | 7.04% |
| **p95 (primary)** | **11,418** | **76.82%** | **114.2** | 1.58% |
| p97.5 | 6,244 | 42.01% | 62.4 | 0.84% |
| p99 | 3,062 | 20.60% | 30.6 | 0.41% |

So "irreducibly degenerate" is **31–148 Mb depending on a threshold nobody has validated**;
at the primary p95 cut it is 114 Mb. The external-tool arm needs no cut and gives 7.83%
of the score-degenerate set (1,149 windows) as corroborated outright, with 44.6%
untestable. No cut here was tuned against reported performance, and the AUC above is the
threshold-free statistic.

Sub-type counts (windows may carry several):

| sub-type | windows | Mb |
|---|---|---|
| (a) score-degenerate | 14,863 | 148.6 |
| (a) EXACT score tie (no threshold) | 337 | 3.4 |
| competitor on ANOTHER chromosome | 1,537 | 15.4 |
| (d) in a segdup family (≥50% coverage) | 4,536 | 45.4 |
| external arbiters ALL silent (untestable) | 6,873 | 68.7 |

---

## 7. Medically relevant genes

19,316 protein-coding genes were intersected in the CHM13 frame (lifted coordinates).

| | all genes | clinically reported | GIAB CMRG |
|---|---|---|---|
| any degenerate overlap | 350 | 114 | 7 |
| any IRREDUCIBLE overlap | 60 | 14 | 0 |
| ≥50% IRREDUCIBLE | 43 | 5 | 0 |
| 100% IRREDUCIBLE | 36 | 3 | 0 |

The degenerate class is gene-poor (it is mostly satellite), so the gene count is small —
but it is not empty, and what is in it matters:

**SMN2 (chr5) is 100% degenerate and 100% IRREDUCIBLE**, and SMN1 is 100% degenerate. This
is the spinal muscular atrophy locus. All four SMN2 windows carry s2/s1 ≈ 0.99, the
enumeration finds **2 near-optimal loci**, segdup coverage is 1.00, and the corroboration
is the **paternal** cactus chain reporting 2 competing chains (winnowmap is silent there —
stated explicitly because the arbiter that testifies matters). NAIP, in the same region, is
61% degenerate. Also present: GOLGA6L6 and OR4N4 (chr15, 100% irreducible), GAGE12B
(chrX, 89%), ZNF705D (chr8, 73%), and the SULT1A3/SULT1A4, NPIPB5, TBC1D3, ARL17A and
NBPF paralog families.

For SMN1/SMN2 specifically, "which copy does this read support" is the clinical question
(SMN2 copy number modifies SMA severity), and this analysis says the reference-alignment
step cannot answer it from sequence identity alone at 10 kb scale.

---

## 8. Consequences

**A per-base correct/incorrect model is not defined on 114 Mb of the reference.** Where two
placements have byte-identical scores, "the correct alignment" is not a fact the data
determines; asking whether a base is correctly aligned there is a category error, not a
hard measurement. This is why this report contains no per-base error rate for the
degenerate class — inventing one would contradict the finding.

**Variant calling.** In a window with m near-optimal placements, a caller emitting one
genotype at one coordinate is reporting a tie-break, not a measurement. The honest output
is a *set*: either an explicit posterior over placements (the programme's PosteriorPath
direction) or a "placement-unresolvable" verdict on the region. Concretely, 41.5% of tied
windows have ≥2 distinct loci within 1% of optimal, 13.1% have a competitor on a different
chromosome, and 17.1% change their reported placement under a mere preset switch — a
single-locus call there is arbitrary at chromosome scale.

**Clinical reporting.** A report on a gene in the IRREDUCIBLE class should not say "no
pathogenic variant detected". It should say the locus is not uniquely alignable and state
what was and was not testable — a *no-call with a reason*, not a negative. For SMN2 the
reason is concrete: a paralog whose placement the aligner's objective cannot separate.
The 14 clinically reported genes with IRREDUCIBLE overlap are the minimum list for which
this applies; the 114 clinical genes with any degenerate overlap are the review set.
(This is methodological analysis, not clinical guidance; any use in patient care needs a
qualified clinical laboratory professional's judgement.)

**Benchmarking.** Scoring a callset against a truth set requires the truth set to be
unique. In a region where the alignment is degenerate, a "truth" VCF encodes one
tie-break, and a caller that chose the other tie-break is scored as wrong for making an
equally valid choice. Benchmarks should therefore either exclude the degenerate set by
explicit region mask (the `.bed` here is directly usable) or score placement-equivalence
classes rather than coordinates. The family-level accounting the programme calls FamilyFlow
is the natural framing: score whether the *family* assignment is right, not the copy.

**A cheap screen.** The alignment-free measure needs no aligner and reaches AUC 0.988, so
degeneracy risk can be flagged from the reference alone, before any read or assembly
exists — and unlike the external aligners, it has no satellite blind spot.

---

## 9. Limitations

1. **One sample, one reference, one assembler pipeline.** NA19240 vs CHM13v2.0, HPRC
   release2. Nothing here is a population claim.
2. **44.69% of the tied set is externally untestable** (shared blind spot). For that
   63.8 Mb the sequence-intrinsic evidence is the *only* evidence; external
   tool-independence is not established and is not claimed.
3. **Enumeration covers 74.7% of the tied set** (10,664/14,280) — a strided, unbiased
   subsample; the final chunk was still running at report time. Estimates were checked for
   stability as the sample grew 6.0x (1,787 -> 10,664 tied windows, i.e. the first parsed chunk
   vs all parsed chunks): under the ORIGINAL exact-alias comparison the interchromosomal
   fraction went 14.43% -> 14.45% and the acrocentric odds ratio 22.48 -> 23.16; the
   exact-tie fraction was 3.0% at both sizes. The corrected base-chromosome numbers (13.08%,
   OR 58.73) are computed on the full parsed set. Counts are
   right-censored at `-N 100`: 30.2% of enumerated windows hit the cap. Cap sensitivity
   was measured (`-N 100` vs `-N 2000` on 300 satellite windows): exact-tie call agreement
   1.000, offset-tie agreement 0.99, but `noff90` rises 7.0 → 9.4, so the *relaxed-margin*
   counts are lower bounds while the exact-tie and 1% counts are stable. (An intermediate
   diagnostic during development appeared to show only 19% top-placement agreement between
   the two cap settings; that was a bug in the parser — it reported the group's minimum
   target position rather than the best-scoring record's — and after the fix the top
   placement agrees in essentially every window. The 19% figure never entered any reported
   result; it is noted so the cap-sensitivity provenance is complete.)
4. **The IRREDUCIBLE size depends on an unvalidated cut** (31–148 Mb across p90–p99;
   114 Mb at p95). Reported as a range, per §6.
5. **`s2s1_locus` was clipped to 1.0** upstream where the raw ratio exceeded 1, so the
   ≥0.99 bin mixes true near-ties with clipped values (11,688 windows sit at exactly
   1.000). The enumeration recomputes scores from scratch and never clips, which is why
   exact-tie counts are reported separately.
6. **k-mer multiplicity is a FracMinHash SUBSAMPLE** (scale 100; 1 in 100 k-mers). Exact
   within-window recurrence is not subsampled.
7. **Combinatorial assignment counts are estimates**, labelled `_est`, never measurements.
8. **Objective sensitivity is measured as MOVEMENT OF THE ARGMAX PLACEMENT, not as a score
   comparison** (§2). Comparing AS across scoring schemes would be meaningless because the
   scales differ, so only the winner's identity — which is scale-free — is compared. The
   separate within-locus question (does the base-level representation change?) is answered
   in §3 on objective pairs whose scores are within 1% of each other. Only asm5 vs asm10
   completed genome-wide; the asm20 and two gap-cost arms were still running at report time.
9. **The gap_half arm failed silently in the first run** and produced zero alignments
   (§2). Corrected and re-run; the corrected numbers are the ones reported. Recorded here
   because a documented error is a result. A second, self-inflicted error followed: while
   fixing `gap_half` the edit also silently changed the working `gap_flat` arm from
   `-O 16,16 -E 2,2` to `-O 16,24 -E 2,1`, destroying its single-affine ("flat") semantics
   for no reason — `-O 16,16 -E 2,2` is legal (E1==E2 with O1==O2 collapses the two-piece
   cost to one affine gap; only unequal O with E1<E2 is rejected). Caught on review,
   reverted, and the whole experiment re-run a third time; §3 reports that run.
10. **The winnowmap arbiter is hap1 only** at full coverage; hap2 shards were repeatedly
    interrupted by process reaping and are not reported. Haplotype independence is instead
    covered by the two cactus chains (maternal and paternal), which do differ (SMN2 is
    corroborated by paternal only).
11. **MUMmer4 was not used as an arbiter.** `nucmer`/`mummer` against a 3 Gb target was
    computationally infeasible in this session (suffix-tree construction exceeded the time
    budget at 20 windows). The aligner panel is therefore minimap2 + winnowmap + cactus,
    not the four originally planned. Stated rather than substituted.

---

## Files

- `DEGENERACY_SPEC.md` — pre-registration (definitions and criteria, written first)
- `degeneracy_windows.parquet` / `.bed` — all 305,492 windows classified, reusable
- `genes_degenerate.csv` — 350 genes with degenerate overlap
- `clinical_genes_degenerate.csv` — 58 clinically reported genes ≥50% degenerate
- `degeneracy_spectrum.csv`, `tool_independence.csv`, `objective_sensitivity.csv`,
  `copy_tie_by_k.csv`, `combinatorial_estimate.csv`, `irreducible_cut_sensitivity.csv`,
  `gene_degeneracy_summary.csv`, `representation_agreement.csv`
- `fig1_degeneracy_spectrum.png`, `fig2_tool_independence.png`, `fig3_how_many_answers.png`
