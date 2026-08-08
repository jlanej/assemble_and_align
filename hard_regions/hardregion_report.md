# The structure of unalignable DNA

### A dot-plot classification of every hard-to-align region in the human reference, with fitted and tested generative models

*2026-08-07*

---

## Summary

A high-quality de novo assembly of a healthy human genome cannot be confidently aligned to about one
basepair in seven of the human reference. This report characterises **all** of that sequence — 1,341
contiguous regions totalling **414.4 Mb**, which is 100% of it, with no convenience sampling and no
unattributed remainder — using self-comparison geometry (dot plots) rather than alignment, and then
asks, for each structural class, what sequence-generating process could produce it. Models are
**fitted, simulated, and tested against held-out geometric descriptors** that were not used for
fitting, each against an order-destroying null.

Six results carry the report.

**1. Hard sequence is not one phenomenon; it is two, with opposite signatures.** 295.2 Mb is
*ambiguity-driven* — the placement is genuinely contested (98% of windows ambiguous). 115.8 Mb is
*instability-driven* — the placement is covered, unambiguous and colinear, and the alignment is
pristine, yet the call changes when aligner settings change (99% of windows unstable, 2% ambiguous).
These require different explanations and different fixes, and a single "hard region" flag conflates
them.

**2. For the instability-driven branch, there is no sequence to explain.** Thirteen of 14
geometric descriptors show no difference between instability-block sequence and matched
confidently-aligned unique sequence after Holm correction (the single survivor has median 2e-05
against 0 in controls — a difference too small to be mechanistically meaningful), and a random forest
given all descriptors separates them at AUC 0.686 (median of 12 seeds, range
0.662–0.729). The honest generative model for 115.8 Mb
of "hard to align" reference is **that no sequence-generating model is warranted** — the hardness is
a property of the measurement, not of the DNA.

**3. Where the sequence does explain the hardness, a tandem-amplification model with an explicit
register process reproduces it completely.** On homogenised higher-order-repeat satellite arrays
(96.9 Mb, 47 regions) the model reproduces **all 8** held-out two-dimensional dot-plot descriptors
while being fitted only to one-dimensional composition and period statistics, beating an
order-destroying null by **53.9×** and the next-best mechanism by 4.7×.

**4. The register sub-process is load-bearing, and ablation proves it.** Setting the register step to
zero with every other fitted parameter held fixed degrades the held-out score 4.8-fold (0.227 → 1.100)
and collapses simulated register excess from 0.413 to 0.010 against a real value of 0.517.

**5. Three failure mechanisms, not one, and satellite is the only context showing all three.**
Coverage failure, placement ambiguity and call instability are distinct and separable. Satellite
exceeds 30% on all three (62% uncovered, 93% ambiguous, 64% unstable); segmental duplications are
96% ambiguous but only 4% uncovered; unique sequence is 99% unstable and 3% ambiguous.

**6. Two independent partitions of the same regions agree on the mechanism split and disagree on the
detail — and both are reported.** Two labelling schemes built from different descriptor sets reach an
adjusted Rand index of only **0.218** on fine classes, but 79.3% agreement once collapsed to
periodic / block / instability, and the instability class nests in one direction only (7 regions, 4.7 Mb, are
instability under one scheme and periodic under the other). The tandem
verdict survives relabelling but weakens (53.9× and 8/8 descriptors under one scheme,
3.6× and 6/8 under the other), and a segmental-duplication model wins **0 of 12** class × labelling
cells while beating the null in 4 of them.

![Synthesis]({{artifact:33da7feb-5a11-498b-9d6c-00804bcb767f}})

*Figure 1. Hard-to-align human sequence in six measurements.*
**(a)** The 414.4 Mb corpus splits into two mechanistically distinct super-classes.
**(b)** Their criterion profiles are near-mirror images: ambiguity-driven regions are 98% ambiguous
and 7% unstable; instability-driven regions are 2% ambiguous and 99% unstable (mean fraction of
non-confident windows per region; n = 1,228 and n = 31 regions).
**(c)** Held-out error (mean absolute z across descriptors not used for fitting) for the winning
model per class, against an order-destroying composition-matched null (grey). Labels give the number
of 8 held-out descriptors reproduced within |z| < 2.
**(d)** Register ablation on homogenised HOR arrays: the fitted model reproduces the real register
excess of 0.516; removing the register step collapses it to 0.010.
**(e)** Coverage failure, ambiguity and instability decomposed across all five annotation contexts,
with n shown per context (41,449 non-confident windows in total). "Centromeric" is the mutually
exclusive context label, not the broader cenSat-annotated set used in the centromere section.
**(f)** Model verdicts under two independent partitions of the same 1,341 regions.

---

## 1. What this report measures, and how

### 1.1 Definitions used throughout

This report is self-contained; every term it uses is defined here.

**The reference** is T2T-CHM13v2.0, the first complete human genome assembly, including centromeres
and acrocentric short arms that earlier references represented as gaps or models.

**The query** is NA19240, a Yoruban genome assembled de novo from long reads by the Human Pangenome
Reference Consortium (release 2, v1.0.1), both haplotypes independently. NA19240 is female, so chrY
exists in the reference but cannot be replicated from this assembly; chrY results are labelled where
they appear.

**A hard window** is a 10 kb window of the reference that is *not confidently alignable* from that
assembly. That phrase is the load-bearing definition of this report, so it is given operationally
here, with every numeric threshold, rather than described in words.

Windows are **fixed and non-overlapping** on the reference: n = 305,492 spanning chr1–chr22 and chrX
(3,054.92 Mb). Fixed windows are a deliberate choice. If the unit of analysis were the aligner's own
alignment blocks, the aligner would be defining the objects on which it is then scored, and a tool
emitting one enormous block would score as trivially coherent. Fixed windows break that circularity,
at the cost of splitting some real alignment boundaries mid-window.

**Two alignment geometries are used and must not be conflated.** Coverage, colinearity and stability
are measured from **whole-contig** alignments (each assembly contig aligned entire, so one record is a
chain spanning up to tens of Mb). Ambiguity is measured from a **second, separate alignment** in which
each 10 kb reference window is itself the query (`-N 50 -p 0.1`), so that the reported primary and
best-secondary chain scores belong to *that locus*. This distinction is not pedantry: minimap2 emits
one secondary-score tag per query *chain*, so in whole-contig geometry a single value is shared across
a mean of ~3 alignment blocks at reference loci that may be tens of Mb apart, and its median over
primary records saturates at 1.000 (n = 8,701). In windowed geometry the median is 0.0061
(n = 305,426). **The two geometries differ 164-fold in median ambiguity**, and only the windowed value
is used.

A window is classified by evaluating four failure criteria first, then four confidence criteria. **A
window is FAILED if any of F1–F4 fires; otherwise CONFIDENT if all of C1–C4 hold; otherwise UNCLEAR.**
Failure is evaluated first because the two sets are **not nested**: 144 windows satisfy all four
confidence criteria *and* a failure criterion, and are classified FAILED. In every one of those 144 the
trigger is F4 — presence-unstable — with median coverage 1.000: the window aligns fully under the modal
setting yet vanishes entirely under others, so no single run's output can be trusted about it. F2 and F3
are also compatible with high coverage (2,660 and 56 windows respectively at coverage ≥ 0.90), though
they are not what drives these particular conflicts. A window claimed twice, or claimed only sometimes,
is worse understood than one claimed once but partially, and the precedence rule encodes that.

| | criterion | field | threshold |
|---|---|---|---|
| **F1** | no placement | `aligned_frac` | < 0.10 |
| **F2** | contradictory | `n_qnames`, `max_qsep` | ≥ 2 primary alignments on different query sequences, or query loci > 1 Mb apart, each covering ≥ 20% of the window |
| **F3** | shattered | `n_blocks`, `median_blocklen` | ≥ 5 primary blocks with median block length < 2 kb |
| **F4** | presence unstable | `presence_disagree_frac` | aligned in some settings, absent (`aligned_frac` < 0.10) in others, for ≥ 25% of settings |
| **C1** | coverage | `aligned_frac` | ≥ 0.90 (interval **union** of primary blocks, never a sum) |
| **C2** | unambiguous | `s2s1_locus` | ≤ 0.50 (max over overlapping primaries, clipped to 1) |
| **C3** | colinear | `n_qnames`, `n_strands` | single query sequence, single strand, monotone offsets |
| **C4** | stable | `stable_frac` | ≥ 0.90 of settings that aligned the window share the modal placement within TOL = 100 kb |

**Every threshold above is descriptive, not validated.** Each was chosen a priori from the meaning of
the quantity; none was tuned against an outcome, and none has been validated against an external
hardness label — because no such label exists for this question. That is a limitation of the whole
enterprise and is stated here rather than buried.

**The settings sweep** comprises **8 independent** minimap2 settings spanning the asm5/asm10/asm20
divergence presets and variations in z-drop and chaining bandwidth. A ninth setting was dropped after
verification that it was byte-identical to another in its primary block set, so all stability
denominators are 8. Separate indices were built per preset: a prebuilt index silently overrides
command-line seeding parameters, and asm20 uses w = 10 while asm5 and asm10 use w = 19, so index reuse
would have run one preset under another's seeding.

**Resulting classification** (n = 305,492 windows, Wilson 95% intervals):

| class | windows | fraction | Wilson 95% | Mb |
|---|---|---|---|---|
| CONFIDENT | 264,043 | 86.43% | 86.31–86.55 | 2,640.4 |
| UNCLEAR | 24,760 | 8.10% | 8.01–8.20 | 247.6 |
| FAILED | 16,689 | 5.46% | 5.38–5.54 | 166.9 |

**A hard region** is a maximal run of contiguous hard (non-CONFIDENT) windows. There are 1,341,
totalling 414.5 Mb — **247.6 Mb of it UNCLEAR (59.7%) and 166.9 Mb FAILED (40.3%)**. (The
region-merged span is quoted as 414.4 Mb elsewhere in this report; the 0.1 Mb difference is rounding
of the two components, not a discrepancy in the underlying window counts, which sum exactly to 41,449.) Of these, 334
regions are ≥ 100 kb and cover 387.9 Mb (93.6% of hard sequence), analysed at base resolution; the
remaining 1,007 are analysed at coarser resolution so the survey covers the whole corpus.

### 1.1a How robust is "hard"? Two very different answers

The two components of the corpus do **not** have the same evidential status, and every downstream
number inherits whichever one it rests on.

**The FAILED fraction is invariant.** Sweeping the stability tolerance TOL across two orders of
magnitude — 10 kb, 50 kb, 100 kb, 500 kb, 1 Mb — leaves FAILED at **0.0546 in all five cases**,
identical, not merely similar. TOL enters the FAILED definition nowhere (F1–F3 do not use it, and F4
tests presence rather than placement coordinates), so this is a verification that the implementation
matches the definition. "5.46% of the reference fails to align" can be quoted without hedging.

**The UNCLEAR fraction is conditional on TOL.** Across the same sweep CONFIDENT moves 0.3707 → 0.9012
and UNCLEAR moves 0.5747 → 0.0441 — a **13-fold** range. At TOL = 10 kb most of the genome is UNCLEAR;
at TOL = 500 kb almost none is. The value plateaus above 500 kb, as expected once tolerance exceeds
plausible projection error, but only after the answer has moved most of the way. **"8.10% is unclear"
is a claim conditional on TOL = 100 kb** and must carry that condition.

**Haplotype reproducibility separates them again.** Running the classification independently on the
two haplotypes of the same individual — both genuine human sequence of comparable quality, so a
locus-driven class ought to reproduce — gives overall concordance 92.36% (Cohen κ = 0.670,
n = 305,492), but by class: CONFIDENT **97.47%** (n = 265,014), FAILED **74.08%** (n = 14,544),
UNCLEAR **50.46%** (n = 25,934) — a coin flip.

That average conceals the structure that matters most for this report. Stratifying UNCLEAR by which
criterion it violated:

| route into UNCLEAR | n | reproduces across haplotypes |
|---|---|---|
| ambiguity only (C2 violated, C4 satisfied) | 12,624 | **78.45%** [77.72–79.15] |
| both violated | 2,503 | 48.78% [46.83–50.74] |
| instability only (C4 violated, C2 satisfied) | 10,608 | **17.87%** [17.16–18.61] |

**Ambiguity is a reproducible property of the reference locus; instability under a settings sweep is
substantially a property of the individual assembly.** This was not designed in — C2 and C4 are simply
two of four confidence criteria — and it is the strongest independent evidence that they are separate
axes rather than two symptoms of one condition. It also directly bounds §2: the instability-driven
super-class described there sits **97.0%** on the instability-only route (n = 11,535 UNCLEAR windows
in that super-class), i.e. almost entirely on the route that reproduces least.

**Coordinate conventions.** Region tables are BED-style, 0-based half-open. Sequence extraction uses
1-based inclusive coordinates. The conversion is applied explicitly at every extraction point.

### 1.1b What the criteria do, and what the classification deliberately does not claim

**Which criteria actually fire.** Of the 16,689 FAILED windows: presence-unstable 9,783 (58.62%),
no-placement 8,959 (53.68%), contradictory 3,075 (18.43%), shattered 143 (0.86%). One criterion fires
in 11,434 windows, two in 5,239, three in 16, four in none. Of the 24,760 UNCLEAR windows: stability
violated 14,764 (59.63%), ambiguity 13,112 (52.96%), coverage 953 (3.85%), colinearity 746 (3.01%).

**UNCLEAR is almost never partial coverage.** The coverage criterion fires in only 3.85% of UNCLEAR
windows. The middle class is not "partially aligned sequence" — it is sequence that aligns fully but
cannot be pinned to one place, or cannot be pinned to the same place twice.

**The two axes are close to mutually exclusive.** Ambiguity and instability co-occur in 3,263 UNCLEAR
windows where independence predicts 7,818 (lift 0.417, Fisher OR 0.0042). Given the marginals the
arithmetic minimum overlap is 3,116, so the observed overlap sits **1.5% of the way** from maximal
disjointness toward nesting. They are alternative routes into UNCLEAR, not two symptoms of one
condition — which the haplotype test of §1.1a confirms by an independent route.

**UNCLEAR is context-dependent in a way FAILED is not.** Cramér's V for the criterion-pattern ×
context table is **0.533** for UNCLEAR (χ² = 28,113, n = 24,760) against **0.124** for FAILED
(χ² = 1,022, n = 16,689). In unique sequence 98.17% of UNCLEAR windows violate stability and 1.34%
violate ambiguity (n = 11,046); in segmental duplications the pattern inverts almost exactly — 96.88%
ambiguity, 15.24% stability (n = 5,354). "UNCLEAR" as a single category conflates two populations.

**Precedence is verified, not assumed.** Zero of the 264,043 CONFIDENT windows satisfy any failure
criterion, and all 264,043 satisfy all four confidence criteria — the precedence rule is applied
consistently in the released table, and the 144 windows satisfying both sets are all FAILED as it
requires. The maximum ambiguity ratio among
CONFIDENT windows is exactly 0.5000, the threshold.

**Two implementation choices materially change the result, and are specified here so they are not repeated.** Keying placement stability
on a hard 100 kb coordinate bucket rather than a tolerance inflated UNCLEAR from 8.10% to **32.63%** —
a factor of four — because linear reference-to-query interpolation accumulates indel drift and a small
drift flips a bucket boundary, scoring unanimous agreement as disagreement. And computing coverage as
a sum of overlapping block spans rather than an interval union produced coverage above 1.0 in exactly
the duplicated windows where the classification matters most.

**One threshold's stated rationale was wrong even though the number was kept.** The ambiguity cut of
0.50 was originally justified as minimap2's primary/secondary boundary. That is false: the documented
default reporting ratio is **0.8, not 0.5**, and mean MAPQ declines smoothly across the range
(59.9 at ≤ 0.1, 53.4 at 0.5, 30.9 at 0.9, 1.6 at 1.0) with **no discontinuity at 0.5 or anywhere
else**. Measured after the fact, the cut does separate MAPQ sharply — 99.57% of records at ≤ 0.50
carry MAPQ 60 (n = 70,023) versus 24.43% above it (n = 7,989) — but the threshold is kept at its
pre-registered 0.50 and remains descriptive. Testing 0.8 on this data and reporting the winner would
be threshold tuning.

**A negative result about aligner presets.** minimap2's divergence presets govern *segmentation*, not
alignability: asm5 → asm20 changes median alignment block length **5.11-fold** (4,690 → 23,962 bp) but
changes union reference coverage by **+0.48 percentage points**. A pipeline reporting "coverage
improved with asm20" is probably reporting a segmentation artefact. Relatedly, widening the chaining
bandwidth *reduced* union reference coverage by 120 Mb — a looser setting is not monotonically more
permissive.

**Attributing failure to biology versus method, and the bin that must not be redistributed.** A window
can lack alignment because the sequence is genuinely absent or highly divergent in this individual, or
because the aligner could not place sequence that is present. Separating these requires evidence
external to this alignment, so two independent alignments produced by other groups were used as
arbiters (minigraph-cactus chains and winnowmap BAMs). Of the 16,689 FAILED windows:

| bin | rule | windows | fraction | Mb |
|---|---|---|---|---|
| method failure | FAILED here, covered by an external arbiter | 6,947 | 41.63% [40.88–42.38] | 69.5 |
| biological absence | FAILED here and covered by neither, where the arbiters can see | 236 | 1.41% [1.24–1.60] | 2.4 |
| cannot attribute | arbiter evidence split, or inside a shared blind spot | 9,506 | 56.96% [56.21–57.71] | 95.1 |

**The largest bin is acknowledged ignorance, and that is the honest result.** Both external arbiters
were produced with asm5-class settings that do not traverse satellite. Where both are blank in
satellite, their silence is a shared blind spot of the arbiters, not evidence that the sequence is
absent: two tools that cannot see a region agreeing they see nothing there is one piece of evidence
about the tools and none about the genome. Redistributing this bin proportionally would convert 95.1 Mb
of ignorance into a fabricated finding and inflate biological absence from 2.4 Mb to roughly 56 Mb.
Closing it requires an arbiter that actually traverses satellite, not a reanalysis of the same files.
The arbiters are also not oracles: they agree with **each other** (Cohen κ = 0.698) no better than
either agrees with the classification here (κ = 0.646 and 0.608).

**Difficulty and score-degeneracy are related but dissociable.** Windows whose best and second-best
placements are score-indistinguishable (ratio ≥ 0.99) number 14,280 = 4.674% = 142.8 Mb. None are
CONFIDENT, but **that is definitional, not a finding** — the ambiguity criterion caps CONFIDENT at
0.50. The informative quantity is the conditional one: P(indistinguishable | not confident) is 34.45%
genome-wide (n = 41,449) and ranges from **6.94%** [6.24–7.71] on chr8 (n = 4,599) to **67.15%**
[64.99–69.24] on chr13 (n = 1,872). chr17 and chr8 are among the hardest chromosomes yet among the
least degenerate; across 23 chromosomes difficulty and degeneracy correlate only moderately
(Spearman ρ = 0.738, p = 0.0001). Hard-because-contested and hard-because-unstable are different
failures with different remedies.

**A limit on the inter-chromosomal claim.** Among score-indistinguishable windows the primary
placement lands on a contig anchored to a *different* chromosome in 27.50% [25.54–29.56] of
acrocentric windows (n = 1,898) versus 1.07% [0.84–1.36] elsewhere (n = 6,097), odds ratio 35.2
[27.0–45.9]. But minimap2's secondary-score tag **carries no coordinate**, so the competing chain's
location is not observed. What is measured is where the *primary* lands; inferring that the competitor
sits on the partner chromosome is an interpretation, not a measurement, and establishing it directly
requires retaining secondary alignment coordinates.

**What is deliberately not claimed.** No threshold is validated against an external hardness label.
The classification measures *alignment reliability*, not *assembly correctness* — a confidently
aligned window can contain an assembly error that happens to align cleanly, and nothing here would
detect it. It is one individual, one reference, one primary aligner: the fractions are not population
estimates. Windows are fixed at 10 kb and that axis was not swept. chrY is absent throughout, as the
assembly is from a female individual. All proportion intervals are **Wilson score** intervals; the
label is stated because Wilson and Clopper-Pearson differ and the label must match the computation.

### 1.2 Dot plots, and the two scales used

A **dot plot** compares a sequence against itself (or against another sequence) and marks every
position where a *k*-mer matches. Three match classes are distinguished: forward, reverse-complement,
and palindromic. A pure tandem repeat produces evenly spaced diagonals; an inverted repeat produces
an anti-diagonal; a segmental duplication produces a few large off-diagonal blocks; a transposon
field produces many small dispersed matches; unique sequence produces only the main diagonal. The
dot plot is therefore a direct read-out of generating process, and it requires no aligner — which
matters here, because the object of study is precisely where aligners fail.

Two scales are used. At base resolution, exact *k* = 31 matching (measured: 31,088 matches in 0.04 s
on 20 kb of satellite) is used up to ~100 kb. Above that, a coarse-grained self-similarity matrix is
used: the sequence is tiled, each tile's canonical 12-mer set is computed, and the Jaccard similarity
of every tile pair is rendered as a heat map (validated to 3 × 10⁻⁸ against a naive implementation).

**A validated estimator matters more than it sounds.** Subsampling each tile's *k*-mer set to a fixed
size independently per tile is a *biased* Jaccard estimator: on two copies of identical sequence,
whose true Jaccard is 1.0, it returns 0.1298, matching the closed form m/(2S−m) = 0.1295. Every
similarity in this report uses either the exact set or a consistent bottom-*m* sketch, and the
estimator was verified on identical sequence first.

![Synthetic validation]({{artifact:c846285f-292d-46ca-be85-4fcd9b7a0bf4}})

*Figure 2. The reader's key: known structures and their signatures.* Synthetic sequences with
known generating processes, rendered by both methods used in this report. This panel is the
interpretation key for every later figure, and it doubles as the validation that the descriptors can
recover structure that is known by construction.

---

## 2. Hard sequence is two phenomena

### 2.1 The split, and how it was found

The four criteria of §1.1 decompose *why* a window fails. Tabulating them across all 41,449
non-confident windows by annotation context gives the result that reorganised this whole analysis:

| annotation context | n windows | not covered | ambiguous | not colinear | unstable |
|---|---|---|---|---|---|
| satellite | 18,279 | 0.619 | 0.934 | 0.093 | 0.636 |
| centromeric | 5,872 | 0.111 | 0.971 | 0.167 | 0.338 |
| segdup | 5,866 | 0.040 | 0.963 | 0.070 | 0.185 |
| mixed_repeat | 290 | 0.062 | 0.138 | 0.059 | 0.821 |
| unique | 11,142 | 0.011 | 0.016 | 0.005 | 0.974 |

Fractions are of non-confident windows in that context; n sums to 41,449, all non-confident
windows. "Centromeric" here is the mutually exclusive context label, meaning cenSat-annotated sequence
*not* already labelled satellite; §5 reports centromere statistics over the broader cenSat-annotated
set (n = 24,153 non-confident windows, not covered 0.496, ambiguous 0.943, not colinear 0.111,
unstable 0.564), which is a superset and therefore gives different values. The two are not
interchangeable and are kept distinct throughout.

Unique-context hard sequence has the *inverse* profile of everything else. Twelve unique-context
regions of ≥ 1 Mb, totalling **115.0 Mb**, are dominated by instability in every case (unstable
fraction 0.966–1.000) with negligible ambiguity (0.000–0.096). The largest is chr8:57.59–86.97 Mb,
29.38 Mb across 2,938 windows. Of these, 2,913 fail stability, and **2,846 (96.9%) fail stability
*and nothing else*** — the remaining 67 stability failures are also ambiguous. Across the whole block only
1 window fails coverage, 0 fail colinearity, 0 are contradictory and 0 are shattered.

### 2.2 Ruling out the obvious explanations

A 29 Mb block where every window fails exactly one criterion invites the suspicion of an artefact,
and several candidate artefacts were tested and eliminated.

**Not a whole-contig effect.** Median per-contig stability is 1.0000 for all 25 contigs carrying
≥ 200 unique-context windows, and no contig has more than half its unique windows unstable. The
instability is confined to contiguous multi-megabase blocks *inside* otherwise-stable contigs.

**Not an alignment-quality difference.** Comparing the chr8 block against the stable unique-context
windows of the same contig (n = 2,938 vs n = 8,864): median divergence 0.00130 vs 0.00160, median
block count 1 vs 1, modal strand count 1 vs 1, median maximum query separation 0 vs 0, median
presence-disagreement 0.0000 vs 0.0000, median aligned fraction 1.0000 vs 1.0000. By every available
metric the instability block is indistinguishable from confidently-aligned sequence, and on
divergence it is marginally *cleaner*.

**Not a sequence-content difference.** Of fourteen geometric descriptors computed on 1 Mb probes from
the instability blocks and on matched control probes from confidently-aligned unique sequence on the
same chromosomes, thirteen show no significant difference after Holm correction. A random forest under
region-grouped cross-validation, given every descriptor, reaches AUC 0.686
(median of 12 seeds, range 0.662–0.729) — better than chance, but
far from the near-separation that any of the repeat classes achieves.

**What it is instead: spatially locked, not sequence-driven.** Between *adjacent* 10 kb windows, the
per-window stability value changes in **0.39%** of steps inside the twelve instability blocks of
≥ 1 Mb (45 changes over 11,485 adjacent pairs), versus **69.7%** inside the eight largest satellite hard
regions (5,464 over 7,844) — a 178-fold difference. A property of local sequence changes as the sequence
changes; this does not. Stability values are also quantised — 0.375, 0.5, 0.625, 0.75, 0.875, 1.0 —
and one value is held constant across megabases: 2,112 of the chr8 block's 2,938 windows sit at
exactly 0.625, i.e. 5 of 8 settings agreeing. A per-window sequence property does not produce a
constant 5/8 over 29 Mb; a per-setting behaviour over a contiguous block does.

One caveat on that quantisation, established by direct check: it does **not** generalise genome-wide.
Of 21,511 windows with a non-trivial agreeing-setting fraction, only 13,990 (65.0%) have denominator
8; 1,668 have denominator 7 and 5,853 have others. The clean k/8 pattern is a property of the large
blocks, not of the whole genome.

![Ordinary]({{artifact:3c087107-4c21-49ed-bf3d-d7e9b63d7dcb}})

*Figure 3. The most consequential panel in this report: 29 Mb of "unalignable" reference that looks completely ordinary.* Self-comparison geometry of an instability-driven block beside a satellite
hard region at the same scale. The instability block shows a clean single diagonal — the signature of
unique, non-repetitive, perfectly ordinary sequence — yet none of it is confidently alignable.

### 2.3 What remains open

The cause of the instability super-class is **not settled by this report**, and it should not be
reported as settled. Three candidates remain, in order of the support they currently have:

**(1) A setting × block interaction.** A consistent subset of aligner settings places the whole block
differently while still producing clean colinear alignments. The spatial locking, the constant k/8
value, and the absence of any sequence signal all point this way.

**(2) A large-scale structural difference** (inversion, large indel, divergent haplotype block)
between this genome and the reference, where settings resolve the boundary differently but the
interior aligns cleanly either way. Testable by examining block *boundaries* and by asking whether
the same blocks are unstable on the other haplotype.

**(3) A sequence property no available descriptor captures.** Disfavoured by the AUC 0.686 result,
but not excluded.

**An independent line of evidence bears directly on this and favours (1) or (2) over (3).** Running the
whole classification on the *other* haplotype of the same individual asks whether a class is a property
of the reference locus or of the particular assembly. Windows that reach UNCLEAR by the instability
route reproduce across haplotypes only **17.87%** of the time [17.16–18.61], n = 10,608, against
**78.45%** [77.72–79.15] for windows that reach it by the ambiguity route (n = 12,624). The
instability-driven super-class described here sits **97.0%** on that low-reproducibility route
(n = 11,535 UNCLEAR windows within it). Whatever these blocks are, they are substantially a property of
*this assembly* rather than of the reference locus — which is what candidates (1) and (2) both predict
and candidate (3) does not.

The consequence is the same under (1) and (2) and is worth stating plainly: **a substantial share of
what is currently counted as "not confidently alignable" human reference may be a property of how we
measure alignability rather than of the genome.** Distinguishing these is the single highest-value
follow-up this work identifies.

---

## 3. Eight geometric classes

### 3.1 Where the number eight comes from

The count is not a single clustering result, and reporting it as one would misrepresent it. The eight
classes tabulated below are **six clustered plus two assigned from criterion flags**, and the two
halves have different evidential status.

**The clustered six** (1,228 regions, 295.2 Mb) are nested *inside the ambiguity-driven branch*: k-means
on 12 standardised geometric descriptors, with the cluster count selected by silhouette on one random
half of the regions and reported on the held-out half, so the count is not tuned on the numbers
reported for it. These are HOMOGENISED_HOR_ARRAY, HSAT3_UNCOVERED, HETEROGENEOUS_SATELLITE,
MOSAIC_TRANSITION, DISPERSED_PARALOGY and GRADED_DECAY_SHORT_PERIOD.

**The two flag-assigned classes** (113 regions, 119.2 Mb) are not clustered and must not be read as
cluster discoveries. INSTABILITY_NO_SEQUENCE_SIGNAL is defined by its criterion profile — covered,
unambiguous, colinear, unstable — because *unsupervised geometry does not recover it*: clustering all
non-artefact regions into two groups on geometry alone gives ARI **−0.009** against the flag split,
below chance. MIXED_UNATTRIBUTED is an explicit bin for regions matching neither super-class cleanly
(median coverage failure 1.00 with ambiguity 0.00 and instability 0.00); it is retained as its own
class and **never redistributed** into the others.

**The eight are not the only defensible eight.** A second, independent partition of the same 1,341
regions leads with bootstrap stability rather than silhouette and produces a different set. There, k
was chosen as *the largest k at which no class dissolves under resampling*, giving **k = 5** clustered
classes (minimum Jaccard stability 0.740, mean 0.816; ARI 0.806 [0.523, 1.000], 120 resamples; at
k = 6 a class falls to 0.489, at k = 7 to 0.340) plus three rule-assigned classes — the same
instability branch, a model-filled-rDNA artefact class excluded a priori, and an UNCLASSIFIED bin of
434 small regions that yield fewer than the 8 tiles the off-diagonal statistics require. That
partition also totals eight, by a different route.

The two agree at ARI **0.218** — 79.3% at the coarse mechanism level. **Treat the mechanism split as
robust and the eight-class detail as one reasonable resolution among several**; §4.3 reports which
model verdicts survive relabelling under the alternative partition. Both selection criteria are
released in `cluster_selection.csv`, including the fact that neither standard criterion resolves a
number on its own: mean silhouette peaks at k = 2 (0.330) and is then flat from k = 4 to k = 12
(0.270–0.311), and Gaussian-mixture BIC is still falling at the edge of the search range (k = 12,
BIC −3,721).

**One consequence of the difference matters for §6.** The alternative partition excludes the five
rDNA-bearing regions a priori as an artefact class; the partition tabulated here does not, and those
five regions sit inside MOSAIC_TRANSITION (4) and HETEROGENEOUS_SATELLITE (1). Model fitting excluded
model-filled sequence in both cases, but the class megabases below include it.

### 3.2 The classes

| class | n regions | Mb | ambiguous | unstable |
|---|---|---|---|---|
| Instability, no sequence signal | 31 | 115.79 | 0.00 | 1.00 |
| Mosaic transition | 202 | 111.43 | 1.00 | 0.00 |
| Homogenised HOR array | 47 | 96.88 | 1.00 | 0.10 |
| Heterogeneous satellite | 82 | 29.84 | 1.00 | 0.00 |
| Dispersed paralogy | 861 | 28.30 | 1.00 | 0.00 |
| HSat3, uncovered | 21 | 28.29 | 0.82 | 0.11 |
| Mixed / unattributed | 82 | 3.44 | 0.00 | 0.00 |
| Graded decay, short period | 15 | 0.41 | 1.00 | 0.00 |

The "mixed / unattributed" bin is retained explicitly at 3.44 Mb rather than redistributed. Its
regions are 100% coverage failures with neither ambiguity nor instability — sequence absent from the
assembly altogether.

![Atlas]({{artifact:598b0380-d56a-4192-9b2b-ee9f3a385271}})

*Figure 4. The atlas: eight classes, three exemplars each, at two rendering scales.* Exemplars are
the region closest to each class centroid plus the two extremes, selected by a rule fixed before any
panel was inspected. Each panel carries its coordinates, scale, method and *k* or tile size, and the
descriptor values that placed it in its class. Row 7 — instability without sequence signal — is the
contrast that matters: an empty diagonal where the other rows show structure.

![Karyogram]({{artifact:4103aac9-53a8-4072-b6f5-53c887ba53c9}})

*Figure 5. Where the classes are.* Hard regions coloured by class on a chromosome-ideogram layout.
The periodic classes are pericentromeric and acrocentric; dispersed paralogy is scattered; the
instability blocks are large, interstitial and confined to a handful of chromosome arms.

![Descriptor space]({{artifact:e78a96d2-b323-4fc0-8e49-56da68f9f442}})

*Figure 6. Descriptor-space embedding with exemplar thumbnails placed at their coordinates.* The
classes occupy distinguishable regions of descriptor space, and the instability class sits with
ordinary unique sequence rather than with any repeat class.

---

## 3a. The same two mechanisms, in named clinical genes

The classes above are defined on coordinates. This section asks whether they are visible in genes a
clinician would recognise, using exact 31-mer dot plots of the reference sequence itself — no aligner
involved. Coordinates are T2T-CHM13v2.0; region tables are BED 0-based half-open and sequence
extraction is 1-based inclusive, converted explicitly.

![Clinical gallery]({{artifact:07aed901-cd3b-49c7-9551-58352c053ca6}})

*Figure 7. Two mechanisms of hard-to-align sequence in 12 named clinical genes. Each panel plots the
locus against its own ±1 Mb neighbourhood, exact 31-mer matching. The boxed number is the longest
colinear 31-mer run lying ≥ 20 kb away from the locus itself — the competing template a read-placer
must choose between. N-fraction is 0.000 for every locus plotted.*

**A purely sequence-based statistic separates the two super-classes perfectly.** The longest
off-locus colinear 31-mer run is **≥ 26,567 bp for all 7 ambiguity-driven clinical loci** (SMN1, SMN2,
NAIP, NCF1, OPN1MW, FCGR3B, PMS2; AMY1A is 59,969 bp) and **≤ 3,287 bp for all 3 confident controls**
(CFTR 3,287, BRCA2 1,060, SCN1A 0). The gap is 8-fold with no overlap. This is measured on the
reference alone — the alignment outcome is not an input to it.

**BRCA1 is the panel that makes the instability class concrete.** All 13 of its 10 kb windows are
non-confident, yet 0% are ambiguous, 100% are unstable, and its median secondary/primary chain-score
ratio is **0.033** — the best placement is essentially unrivalled. Its longest off-locus colinear run
is **2,578 bp, smaller than confident control CFTR's 3,287 bp**. A canonical clinical gene, in unique
sequence, whose dot plot is cleaner than a gene that aligns perfectly — and which nonetheless cannot
be confidently aligned. Whatever makes BRCA1 hard here is not in the sequence, which is the central
claim of §2 arriving at a locus that matters.

![Paralogue pairs]({{artifact:d21478b8-54f5-4374-8a7d-40715f5dd9cd}})

*Figure 8. What alignment ambiguity actually looks like: cross dot plots of each gene against its
paralogue. Identities are whole-gene-body figures from minimap2 primary alignments with 95%
percentile bootstrap over 1 kb blocks (B = 2,000).*

A near-solid diagonal between **two different genomic loci** is the ambiguity: the aligner is choosing
between two nearly identical templates, and the score ratio reflects it. SMN1 × SMN2 identity
**99.87%** [99.78–99.95] with med s2/s1 0.996; NCF1 × NCF1B **99.44%** [99.31–99.58]; PMS2 × PMS2CL
**97.72%** [96.03–98.96]; RHD × RHCE **94.14%** [90.19–97.29]; and the inter-chromosomal pair
HYDIN (chr16) × HYDIN2 (chr1) **95.85%** [92.14–98.44]. The negative control behaves correctly:
BRCA1 × BRCA2, two unrelated clinical genes, shows no diagonal, and minimap2 returns no alignment
record between the gene bodies at all.

**An unanticipated observation, reported because it was not predicted.** Three of the four
intra-chromosomal pairs are **inverted** duplications rather than direct ones: SMN1/SMN2, PMS2/PMS2CL
and RHD/RHCE are dominated by reverse-complement matches (SMN1 × SMN2: 28,201 reverse against 390
forward 31-mer matches), placing the paralogue on the anti-diagonal. Only NCF1/NCF1B is a direct
duplication. This was not part of the design and is stated as an observation on 4 pairs, not a
general claim about human paralogues.

![Scale ladder]({{artifact:8acb8ba6-538a-4de0-90c5-daea9ab1b04b}})

*Figure 9. Hierarchy made visible: the chr17 alpha-satellite higher-order-repeat array
(chr17:23,892,420–27,486,939, 3.59 Mb) at three scales. Self-similarity is nested at 171 bp (the
monomer, with harmonics measured at 342, 513, 685 and 856 bp), 2,715 bp (the higher-order repeat
unit), and 3.59 Mb (the array). The 100 kb rung exceeded the exact-matching implementation's
2,000,000-match cap and is drawn with coarse 2 kb-tile 12-mer Jaccard, stated on the panel.*

This array was screened for model-fill before being used: it is assembled sequence, not a software
model-fill, by the shift-identity test described in §6.1.

**Two loci did not behave as a first-pass rule expected, and both are reported.** STRC
(chr15:41,406,921–41,426,159) is 100% non-confident with neither ambiguity nor instability recorded;
all three of its windows are FAILED rather than UNCLEAR, so the confidence criteria those fields
report were never evaluated for it — a reminder that the C-criteria are only defined on windows that
are not already FAILED. PMS2's ambiguous fraction of 0.40 equals its non-confident fraction of 0.40: **100% of PMS2's non-confident windows are
ambiguous**.

---

## 4. Generative models: fitted, simulated, tested

### 4.1 The standard applied

A verbal story about a mechanism is not a model. For each class, six candidate processes were written
as code taking a small parameter vector and emitting a DNA string; fitted to real regions of the
class; **simulated**; and scored by computing the *same* descriptors on simulated sequence and
comparing them to the real values. The score reported is **held-out error**: the mean absolute z
across descriptors that were *not* used for fitting, evaluated on regions that were *not* used for
fitting. Every model competes against an **order-destroying null** — a first-order Markov process
matching composition but destroying order — which any real model must beat.

The six candidates: **tandem amplification with unequal exchange** (a unit consensus, block
duplication of whole units, per-copy substitution, and a register process); **replication slippage**
(a short motif expanded with length-dependent mutation); **segmental duplication by interspersed
copying** (few large blocks copied and independently diverged); **transposon accumulation** (repeated
insertion from a family with a length distribution); **inverted-repeat formation** (a spacer flanked
by inverted copies); and the **null**.

### 4.2 Results

| class | Mb | winning model | held-out error | vs null | descriptors met | fails to reproduce |
|---|---|---|---|---|---|---|
| Homogenised HOR array | 96.9 | tandem + unequal exchange | **0.210** | **53.9×** | **8 of 8** | — |
| Heterogeneous satellite | 29.8 | tandem + unequal exchange | 0.463 | 3.1× | 7 of 8 | register excess |
| Mosaic transition | 111.4 | tandem + unequal exchange | 0.491 | 2.5× | 8 of 8 | — |
| Dispersed paralogy | 28.3 | replication slippage | 0.635 | 1.6× | 7 of 8 | mean match run |
| Graded decay, short period | 0.4 | replication slippage | 1.247 | 1.7× | 6 of 8 | off-diagonal p95, decay slope |
| HSat3, uncovered | 28.3 | replication slippage | 1.992 | 2.7× | 5 of 8 | off-diagonal mean & p95, register |

**The strongest result is the HOR array.** A model fitted only to one-dimensional statistics
reproduces all eight two-dimensional dot-plot descriptors of 96.9 Mb of satellite, at
53.9× the null and 4.7× the next-best mechanism. The descriptors it reproduces are not the
ones it was shown.

**The register process is necessary, and ablation proves it.** Setting the register step to zero with
all other fitted parameters fixed degrades the held-out score from 0.227 to 1.100 — 4.8-fold — and
collapses simulated register excess from 0.413 to 0.010 against a real value of 0.517. On
heterogeneous satellite the same ablation degrades 0.460 → 1.882. Without a register process the
model produces a tandem array whose distant copies are *in* phase, which is not what the genome
contains.

**Class specificity is real, not an artefact of loose descriptors.** Across the full 6 × 6 matrix of
model × class, mean held-out error is 0.85 on a model's own class and 15.05 off-class — an 18-fold
gap. A model that won everywhere would indicate insensitive descriptors; these do not.

**Three models win nothing, and that is reported rather than buried.** The segmental-duplication
model wins no class and actually *loses to the null* on the segdup-dominated dispersed-paralogy class
(2.36 vs 1.011); at the 150 kb probe length used, its megabase-scale signature is invisible, which is
a limitation of the probe design rather than a refutation of the mechanism. Transposon accumulation
wins nothing (best relative showing 0.98 on mosaic transition, still behind tandem's 0.491) and is
worse than the null on 3 of 6 classes. Inverted-repeat formation is the worst model overall (43,810
on HOR arrays, reproducing 0 of 8 descriptors on HSat3) despite separating cleanly on synthetic
controls — so the machinery works, and the mechanism simply is not what generates these regions.

**Where the null is nearly as good, that is stated.** On dispersed paralogy the winning margin is
only 1.6× and the null itself reproduces 6 of 8 held-out descriptors. For that class the evidence
that any specific mechanism is at work is weak, and the report does not claim otherwise.

![Real vs simulated]({{artifact:22965ab8-adfa-4e2f-8e48-880772660c33}})

*Figure 10. Real and SIMULATED sequence rendered identically.* Top row: real regions. Middle row:
sequence SIMULATED from the fitted winning model for that class. Bottom row: sequence SIMULATED from
the order-destroying null. Same colour scale throughout. The model matches the HOR array closely and
visibly under-produces HSat3 texture — the failure is shown, not hidden.

![Model comparison]({{artifact:825246bb-d12a-433f-825b-f952459bb0a7}})

*Figure 11. Held-out model comparison across all six candidate processes and all classes.*

### 4.3 The labelling-robustness test

Two labelling schemes were built independently from different descriptor sets over the same 1,341
regions. They agree on the mechanism split and disagree on the detail, and both are reported:

- Adjusted Rand index between the full partitions: **0.218**. These are genuinely different
  partitions, not relabellings.
- Collapsed to periodic / block / instability over the 874 regions and 366.8 Mb where both are
  defined: ARI 0.390, **agreement 79.3%**.
- The instability class nests **in one direction only**: all 31 regions the geometry-first scheme calls
  instability are also instability in the descriptor-clustered scheme, which calls 48. The reverse does
  not hold — **7 regions (4.7 Mb) are instability under the descriptor-clustered scheme but periodic
  under the geometry-first one** (5 HSat3, 2 heterogeneous satellite). Those 7 regions are the
  honest boundary of the mechanism split: they carry real periodic structure *and* an
  instability-dominated criterion profile, so which branch they belong to depends on whether sequence
  geometry or failure mode is given precedence.
- The confusion mass is periodic-versus-block: 32.1 Mb that one scheme calls periodic, the other
  calls aperiodic/block.

Refitting every model under the second scheme:

| verdict | geometry-first labelling | descriptor-clustered labelling |
|---|---|---|
| Tandem wins α-satellite arrays | 53.9× null, 8 of 8 | 3.6× null, 6 of 8 |
| Slippage wins short-period dispersed | 1.6× null, 7 of 8 | 5.4× null, 8 of 8 |
| Segmental-duplication model wins | never | never (0 of 12 cells) |
| No sequence model for instability | holds (115.8 Mb) | holds (123.8 Mb) |

The tandem verdict **survives but weakens** under relabelling. The instability verdict and the
segmental-duplication negative are robust to it. A verdict that changes under an equally defensible
partition of the same data is worth knowing, and stating it is more useful than presenting either
number alone.

![Labelling robustness]({{artifact:96bbc8b9-af77-46ac-90cf-6cca851aead1}})

*Figure 12. Model verdicts under two independent partitions of the same regions.*

---

## 5. Centromeres

### 5.1 The monomer lattice holds, with four exceptions

Alpha-satellite is built from a ~170 bp monomer, and higher-order repeats (HORs) are tandem arrays of
a unit containing an integer number of monomers. Measuring HOR periods across all 24 chromosomes
(254 probes, 244 lattice-conforming) and fitting the implied monomer independently per
chromosome gives **170.059 bp**, 95% t-CI [169.956, 170.162], n = 20 conforming
chromosomes; over all 24 it is 170.137 bp [169.98, 170.295]. An independent
measurement from 54 HOR probes across the wider corpus gives 170.304 bp, 95% bootstrap CI
[170.137, 170.492] over 2,000 resamples.

**Every one of these intervals excludes the canonical 171 bp.** The 171 bp figure is a rounding of a
consensus length; the spacing that actually generates the lattice is close to 170.0–170.3 bp. Note
also that restricting the estimate to integer periods gives a biased 170.454 bp — sub-basepair
refinement is required, and using integer steps when the true period is non-integer leaves a residual
that accumulates linearly and can masquerade as directed drift.

**Four chromosomes do not fit the lattice**, and the exceptions are more informative than further
confirmations: chr14,chr18,chr22,chrX. chrX is the largest deviation — implied monomer
171.417 bp, its 2,057 bp period deviating 16.9 bp from 12 × 170.008. chr14 and chr22 both
deviate +0.5 bp consistently across probes, and chr18 by −0.347 bp (Holm-corrected p = 0.0006).

### 5.2 A reported gradient is largely an edge-definition artefact

Centromeric arrays are said to be more homogeneous at their centres than their edges. Measured with
array edges drawn at the annotated HOR boundary, the interior-minus-edge homogeneity difference is
**+0.0743**, 95% t-CI [+0.0377, +0.1109], n = 24 arrays. Padding the array by
±40% so that edge windows include flanking non-satellite inflates the same statistic to
**+0.4425** [+0.3870, +0.4979] — while mean edge purity falls from 0.9904 to 0.0587.

The gradient is real but small; most of the effect size reported under a padded edge definition is
dilution of the edge windows by non-satellite sequence, not a homogeneity gradient within the array.
This is a case where the measurement convention, not the biology, carries the result.

### 5.3 Layered structure

Older, more diverged HOR layers flank the active array: mean within-layer identity 0.791 for HOR
versus 0.416 for monomeric flanking sequence across n = 24 arrays, a difference of 0.375 with
Hedges' g = 3.71.  The active array sits at
a structurally distinguishable position within the wider satellite block (165.3 Mb of satellite,
of which 65.4 Mb is active HOR and 70.8 Mb is HOR of any age).

![Centromere architecture]({{artifact:83a7e9e7-81be-4399-ab71-cc7e9188453e}})

*Figure 13. Centromeric architecture across all chromosomes*, showing the active HOR array, its
period and monomer count, the flanking monomeric satellite, and the transition between them.

![Centromere model validation]({{artifact:f8afca0b-5241-456e-a37a-e7aa5110f430}})

*Figure 14. A centromere-specific generative model, fitted per chromosome, simulated, and tested on held-out descriptors.* Chromosomes where the model fits and where it does not are both shown;
heterogeneity between centromeres is a result, not noise.

---

## 6. The artefact that would have corrupted everything

### 6.1 Model-filled sequence in a finished reference

The ribosomal DNA (rDNA) arrays of T2T-CHM13v2.0 are **modelled, not assembled**: consecutive repeat
units are bit-for-bit identical. This is 9.93 Mb of the reference, concentrated on exactly the five
acrocentric short arms that are most interesting for questions about interchromosomal sharing. A
perfect tandem trivially produces perfect structure, so any generative model fitted to it would be
fitting a software artefact.

**Two intuitive screens fail.** Random probe pairs find zero bit-identical pairs even inside a
known-modelled region, because random probes are essentially never separated by an exact multiple of
the ~47 kb unit. Hashing windows on a fixed stride also fails: a 1 kb stride never lands on a
46,970 bp period.

**What works** is a shift-identity profile — for a candidate period *p*, the fraction of bases where
s[i] = s[i+p] — combined with a **period-size condition**. Identity above 0.95 at a period greater
than 10 kb indicates model-fill. The period condition is essential: without it the screen wrongly
discards chr19 alpha-satellite, which reaches 0.918 identity at period 340 bp = 2 × 170 and is real
dimeric HOR.

**Screen performance:** detection on 5/5 verified modelled arrays at shift identity exactly
1.000000, with 0 false positives across 214 real-satellite probes. The five verified arrays and
their units: chr13 46,970 bp, chr14 44,272, chr15 42,527, chr21 44,787,
chr22 43,376. The screen fired on 55 of 63 rDNA windows and recovered the published unit
length exactly on 3 of 5 at the probed offset — a documented partial limitation, not a clean pass.

All model-filled sequence was excluded before any model fitting, and the excluded set is reported as
its own artefactual class rather than dropped silently.

![Modelled screen]({{artifact:212e4d80-2a73-4fbb-8cbe-6d0933cca1c4}})

*Figure 15. The modelled-sequence screen.* Shift-identity profiles for verified model-filled arrays
and for real satellite controls, showing why the period-size condition is required.

### 6.2 A published-style conclusion that does not survive the exclusion

The five acrocentric chromosomes (13, 14, 15, 21, 22) share short-arm sequence, and the classical
expectation — from nucleolar organiser biology — is that 13 pairs with 21 and 14 with 22.

**8.7 Mb** of acrocentric short-arm sequence is model-filled and was excluded — 13.2% of the
66.07 Mb of short arm, leaving 57.34 Mb retained. (The 9.93 Mb quoted above is the total rDNA
annotation across the reference; 8.7 Mb of it falls in the short-arm intervals analysed here.) All flagged intervals fall entirely inside the annotated rDNA (overlap
fraction 1.000), so the screen did not spill into real sequence.

**On the retained 57.34 Mb, the nucleolar-organiser pairing is not recovered.** The two expected pairs
have mean best-tile Jaccard **0.4064** (n = 2) against **0.3333** for the other eight pairs,
ranking 1st and 4th of 10 possible pairings, p = 0.0889 against an exact permutation floor of
0.0222 — with only 10 possible pairings, no result could have reached conventional significance.
This is a **negative result**, and it matters because the same comparison *without* the rDNA exclusion
does appear to recover the pairing. The apparent recovery is driven by identical model-filled sequence
on precisely those chromosomes.

What the retained sequence does show: 26.19 Mb (45.7% of 5,734 tiles) is shared with another
acrocentric at 12-mer Jaccard ≥ 0.5, maximum between-chromosome tile Jaccard 0.9677, and the sharing
is **block-structured like segmental duplication rather than periodic like satellite**.

![Acrocentric sharing]({{artifact:89217728-de1d-4ce2-825e-f7b9dfca04d3}})

*Figure 16. Acrocentric short-arm sharing after excluding model-filled rDNA*, with the excluded
intervals marked.

---

## 7. Limitations

These are results, not disclaimers, and several of them bound the conclusions above.

**One query genome.** Everything rests on a single assembly (NA19240, both haplotypes) against a
single reference. Whether the same 414.4 Mb is hard in a second genome from a different population is
untested and is the cheapest decisive follow-up available: if the hard set is the same, it is a
property of the reference and ships as a static track; if it is not, it must be computed per genome.

**59.7% of the corpus rests on a tolerance-conditional class.** Of the 414.4 Mb, 247.6 Mb is UNCLEAR
and 166.9 Mb is FAILED. The FAILED fraction is invariant across a 100-fold sweep of the stability
tolerance; the UNCLEAR fraction moves 13-fold across the same sweep and reproduces across haplotypes
only 50.46% of the time. Class-level Mb figures that are UNCLEAR-dominated therefore carry that
condition: dispersed paralogy (97.5% UNCLEAR), graded decay (100%), and the instability super-class
(99.6%) are the most exposed; HSat3 (15.4%), homogenised HOR (25.9%) and heterogeneous satellite
(29.5%) rest largely on the invariant FAILED component.

**No threshold in the classification is validated against an external label.** All eight criteria use
descriptive cuts chosen a priori from the meaning of the quantity. None was tuned against an outcome,
but none has been shown to be the right cut either, because no external per-locus hardness truth
exists for this question.

**The named-locus panels use fixed geometry, and two panels are coarse.** Every panel in the clinical
gallery uses a fixed 60 kb window centred on the gene midpoint against a fixed ±1 Mb neighbourhood, so
that axes mean the same thing across panels. Loci larger than 60 kb are therefore shown in part, not
whole: AMY1A (229 kb), CFTR (429 kb), HYDIN (429 kb), HYDIN2 (442 kb), BRCA1 (126 kb), SCN1A (165 kb).
The HYDIN × HYDIN2 cross panel (429 × 442 kb) and the 100 kb rung of the scale ladder both exceed the
exact-matching implementation's 2,000,000-match cap and are drawn with coarse 2 kb-tile 12-mer
Jaccard, stated on each panel. The off-locus colinear-run statistic depends on four fixed parameters
(diagonal band 200 bp, maximum gap 1 kb, minimum run 1 kb, off-locus threshold 20 kb), set before the
statistic was computed and not varied afterwards. Satellite family annotation uses cenSat v2.0; a
fetch of v2.1 failed and the substitution is recorded on the figure and in the provenance table.

**The dot plots show the reference, not the query.** They display why a locus is hard to align *to* —
what competing templates exist in the reference — while the confident/unclear/failed status annotating
each panel is a property of aligning the NA19240 assembly to it. The two are complementary, not the
same measurement, and the panels are not evidence about the query haplotypes.

**"Hard" means contested, not wrong.** Every label here measures disagreement — between settings,
between placements, between tools. Nothing in this report demonstrates that any specific alignment is
*incorrect*. Establishing per-locus correctness requires orthogonal experimental validation.

**The instability super-class is unexplained.** 115.8 Mb (123.8 Mb under the alternative labelling) is
characterised but not mechanistically explained; §2.3 states the candidates and the tests.

**Fine classes are labelling-dependent.** ARI 0.218 between two defensible partitions. Treat the
three-way mechanism split as robust and the eight-class detail as one reasonable resolution among
several.

**Probe coverage is partial, and overlapping probes must not be double-counted.** Model fitting and
descriptor measurement use 1,561 probes of 150 kb. Their lengths sum to 332.9 Mb, but
44 regions carry overlapping probes, so **unique** sequence probed is 305.3 Mb —
73.7% of hard sequence, not the 80.3% the raw sum implies. The classification in §3 covers
all 414.4 Mb; the *model fits* rest on this 73.7%.

**Probe length bounds the segmental-duplication test.** At 150 kb probes the megabase-scale signature
of interspersed copying is invisible, so that model's failure to win anywhere is partly a property of
the experiment.

**Two mechanistically different models may be indistinguishable on these descriptors.** Where that
occurs it is reported as a limit of the method rather than resolved by preference.

**Descriptor sensitivity is not uniform.** On dispersed paralogy the null reproduces 6 of 8 held-out
descriptors, so that class provides weak evidence for any mechanism.

**The centromere gradient depends on edge definition**, as §5.2 quantifies; the same is true of the
irreducible-fraction estimate, which moves with the *k*-mer multiplicity cut and should always be
reported as a range rather than a point.

---

## 7a. A mathematical characterisation, and one result

The classification above is empirical: thresholds on aligner outputs. This section asks a different
question — whether the difficulty has a *structural* description that does not depend on any aligner —
and reports one such result.

### 7a.1 Indistinguishability is intransitive, so no coordinate system can be faithful

Reference coordinates presume that "the same sequence" is an equivalence relation. If window w is
indistinguishable from locus A, and w is indistinguishable from locus B, then a coordinate assignment
that puts w somewhere sensible requires A and B to be near each other too. **That requirement fails
measurably.**

Taking 60 windows drawn from the 13.9 Mb that are ambiguous both locally (≥ 2 near-optimal offsets)
and across chromosomes, and defining w ~ A as canonical 21-mer Jaccard ≥ t:

| threshold | triples with both edges | intransitive | fraction | bootstrap 95% (B = 300) |
|---|---|---|---|---|
| J ≥ 0.30 | 597 | 144 | **24.12%** | 12.05–38.64% |
| J ≥ 0.50 | 240 | 69 | **28.75%** | 12.16–55.00% |
| J ≥ 0.70 | 29 | 11 | 37.93% | 0–100% (too sparse to claim) |

Two controls establish that this is a property of the sequence rather than of the measure. First, the
underlying Jaccard **distance** d = 1 − J is a true metric, and it behaves like one: the triangle
inequality is violated in **0 of 102,660** ordered triples. The intransitivity is not a
measurement artefact — a metric distance can perfectly well produce a non-transitive thresholded
relation, and here it does. Second, 60 confident-unique control windows produce **0 triples with both
edges at any threshold**, so the effect is not an artefact of the sampling procedure: in ordinary
sequence the relation is vacuously transitive because no two windows are similar at all.

A concrete instance: chr14:2,260 kb is 21-mer Jaccard 0.520 to chr13:8,340 kb and 0.528 to
chr22:5,690 kb, while those two are 0.231 to each other. No assignment of chr14:2,260 kb to a single
reference position is faithful to both of its relationships.

![Intransitivity]({{artifact:89665437-66a8-4f7b-8c1b-c8a18579a882}})

*Figure 17. Sequence indistinguishability is not an equivalence relation. **(a)** A measured
intransitive triple across three acrocentric short arms. **(b)** Intransitive fraction with 300-resample
bootstrap intervals, against a confident-unique control that produces no similar pairs at all.
**(c)** The Jaccard distance is metric — zero triangle-inequality violations — so the intransitivity is
a property of thresholding a genuine metric, not of a broken measure.*

**Why this is more than a curiosity.** It reframes what the 8.10% UNCLEAR fraction is. If
indistinguishability were transitive, ambiguous regions would decompose into equivalence classes and a
coordinate system could name the class instead of the position — which is essentially what a pangenome
graph node does. Intransitivity means the classes do not exist: the similarity structure is a graph
with no clean quotient, and any attempt to collapse it loses information no matter how the collapse is
chosen. This predicts that graph-based references will improve matters in the ambiguity-driven regions
without ever fully resolving them, and it says where the residual will sit.

**What would falsify it.** Three things, none of which this measurement rules out. (i) A larger sample:
n = 60 windows, and the t = 0.70 row is too sparse to interpret. (ii) A different similarity notion —
alignment identity rather than k-mer Jaccard, or a longer k — might restore transitivity, and the
intransitivity rate should be reported as a function of both. (iii) The effect is measured on
acrocentric-enriched windows and may be a property of that region class rather than of hard sequence
generally; the same test on segmental duplications and on satellite separately would settle it.

### 7a.2 Relation to prior work

Non-transitive similarity is not a new observation in sequence analysis, and the report would be wrong
to present it as one. In protein sequence-similarity networks it is an established and *named* tool:
non-transitive triplets — a gene similar to two genes that are not similar to each other — are the
standard signature of a **composite** or fused gene, where the middle node carries partial homology to
two unrelated components. MosaicFinder (Bioinformatics, 2013) built gene-fusion detection on exactly
this pattern, and a 2019 survey applied it to more than one million genes across all three domains of
life, viruses and plasmids, identifying 221,043 composite genes (18.57%). The evolutionary-homology
literature makes the same point conceptually: homology relations are argued to be intransitive
because strict transitivity would forbid evolutionary novelty (J Exp Zool B, 2015).

What that literature establishes is that intransitivity exists in sequence space and that it is
*informative* — it marks a specific evolutionary event. Three things here are different:

1. **The unit is a genomic locus, not a gene.** The composite-gene work asks whether a protein-coding
   sequence is a fusion of two ancestral parts. The measurement here is over fixed 10 kb windows of
   reference sequence with no gene model, so intransitivity indicates competing *placements* rather
   than a fused coding history.
2. **The consequence drawn is about coordinates, not evolution.** Intransitivity is used here as an
   obstruction argument: if indistinguishability were transitive, ambiguous regions would decompose
   into equivalence classes and a coordinate system could name the class instead of the position.
   That the classes do not exist is a statement about the representation, not the phylogeny.
3. **The substrate is satellite and segmental duplication.** A search for non-transitive or
   intransitive similarity intersected with satellite DNA, centromere, tandem repeat or segmental
   duplication returns **0** records; intersected with read mapping, alignment ambiguity, multi-mapping
   or mappability, also **0**; intersected with reference genome, coordinate or pangenome, 3 records,
   none of them on this subject. Against the same query syntax, the sequence-similarity-network
   baseline returns the two composite-gene papers above, so the searches are working.

The honest summary is that the *phenomenon* is known and the *tooling* exists, while its application
to alignment ambiguity in repetitive reference sequence appears not to have been made. Two consequences
follow for how this result should be read. It is less novel than an isolated measurement would suggest
— which is worth knowing before investing in it. And it is better supported than an isolated
measurement would suggest, because a pattern independently established as real and informative in
protein networks is more credible when it reappears in a different substrate at a different scale.

The searches above cover published, indexed titles and abstracts in one database. They cannot see
differently-worded work, preprints, or mathematics and computer-science venues that this database does
not index, so a null count bounds the literature rather than proving priority.

### 7a.3 A negative result on competitor multiplicity

An obvious extension of the ambiguity axis is to count *how many* places compete, not merely whether
one does. Among the 10,664 windows whose best and second-best placements are score-indistinguishable,
the number of near-optimal loci ranges from 1 to 22 (mean 2.14). It carries **no** additional
information about outcome: predicting FAILED versus UNCLEAR within that set gives AUC **0.501** for
locus count and 0.455 for offset count — chance — against 0.628 for the scalar score ratio itself and
**0.773** for k-mer multiplicity in the query. The discriminating quantity is copy number in the
sequence, not competitor count in the reference. Reported because it is the natural first idea and it
does not work.

---

## 8. What follows

Ordered by value per unit cost.

1. **Settle the instability super-class.** Identify which aligner settings disagree across the twelve
   large blocks and whether it is a consistent subset; check block boundaries for structural
   signatures; test whether the same blocks are unstable on the other haplotype. Cheap, decisive, and
   it determines whether ~116 Mb of "unalignable" reference is a measurement artefact.
2. **Replicate the corpus on a second genome** from a different population. Decides whether hardness
   is a reference property or a per-genome one.
3. **Re-test the segmental-duplication model at megabase probe length**, where its signature is
   visible. The current negative is confounded with probe design.
4. **Publish the modelled-sequence screen as a routine QC step.** It is cheap, it has 5/5 detection
   and 0/214 false positives here, and it changed a conclusion in §6.2. Any analysis of satellite or
   acrocentric sequence in a modelled reference that does not screen for bit-identical recurrence is
   at risk.
5. **Carry the register process into representation.** The ablation in §4.2 shows register is what
   makes satellite structure what it is; alignment representations that cannot express phase cannot
   represent these loci faithfully.

---

## 9. Methods summary

**Corpus.** T2T-CHM13v2.0 chr1–chr22 and chrX windowed into 305,492 fixed non-overlapping 10 kb bins.
NA19240 (HPRC release 2 v1.0.1), both haplotypes, aligned with minimap2 2.31 under 8 independent
settings, whole-contig geometry. A **second** alignment used each window as its own query with
`-N 50 -p 0.1` for the ambiguity axis only; whole-contig secondary-score ratios are chain-scale, not
locus-scale, and must not be substituted (median 1.000 vs 0.0061, a 164-fold difference). Per window
per setting: interval-**union** coverage of primary blocks (never a sum — summing overlapping blocks
yields coverage above 1.0 in exactly the duplicated windows where the classification matters),
`n_blocks`, `median_blocklen`, `n_qnames`, `n_strands`, `max_qsep`. Placement stability computed with
tolerance-based agreement at TOL = 100 kb (same query sequence, same strand, projected positions within
tolerance), not coordinate bucketing — hard bucketing scores unanimous agreement as disagreement when
interpolation drift crosses a bucket edge. Separate minimap2 index per preset: a prebuilt index
silently overrides `-k`/`-w`, and asm20 is w = 10 against w = 19 for asm5/asm10. Failure criteria
F1–F4 evaluated before confidence criteria C1–C4; thresholds in §1.1. Contiguous non-confident windows
merged into 1,341 regions (414.4 Mb; 247.6 Mb UNCLEAR, 166.9 Mb FAILED). 334 regions ≥ 100 kb
(387.9 Mb, 93.6%) analysed at base resolution, the remaining 1,007 at coarse resolution. BED
coordinates 0-based half-open; sequence extraction 1-based inclusive.

**Sensitivity and reproducibility.** TOL swept over {10, 50, 100, 500, 1000} kb: FAILED invariant at
0.0546 in all five; CONFIDENT 0.3707 → 0.9012 and UNCLEAR 0.5747 → 0.0441. Sweep breadth 3 presets
versus 8 settings: CONFIDENT 0.8675 → 0.8643, UNCLEAR 0.0849 → 0.0810, FAILED 0.0476 → 0.0546. Whole
classification re-run independently on the second haplotype: concordance 92.36%, κ = 0.670; by class
CONFIDENT 97.47%, FAILED 74.08%, UNCLEAR 50.46%; by UNCLEAR route, ambiguity-only 78.45% versus
instability-only 17.87%.

**Descriptors.** Computed from self-comparison geometry with no aligner: fundamental period (smallest
period within tolerance of maximum identity, verified at 1 bp resolution and checked against
harmonics), identity at period, harmonic levels, off-diagonal match fraction, forward/reverse-complement
ratio, palindrome fraction, separation-similarity profile, block structure, GC, homopolymer content,
N-fraction, modelled-array screen result, and criterion profile. Validated on synthetic sequences of
known structure before use.

**Similarity estimation.** Exact *k* = 31 matching to ~100 kb; coarse-grained tile × tile canonical
12-mer Jaccard above that, validated to 3 × 10⁻⁸ against a naive implementation. Fixed-cardinality
per-tile subsampling was tested and rejected as a biased estimator (returns 0.1298 on identical
sequence, matching the closed form 0.1295); consistent bottom-*m* sketching used where sketching was
needed, verified on identical sequence.

**Model fitting and testing.** Six candidate processes implemented as parameterised generators, fitted
per class, simulated in replicate, and scored by mean absolute z of held-out descriptors on held-out
regions against a first-order Markov order-destroying null. Register ablation performed by setting the
register step to zero with all other fitted parameters fixed. Cross-class transfer evaluated over the
full model × class matrix.

**Intervals.** Wilson intervals for proportions; bootstrap CIs for fitted parameters with the resample
count stated; t-intervals for means of per-chromosome measurements. Holm correction for multiple
descriptor comparisons.

**Artefact control.** Shift-identity screen with a >10 kb period condition applied to every analysed
region; model-filled sequence excluded from all fitting and reported separately; N-fraction reported
per region.

---

## 10. Data and code

| file | contents |
|---|---|
| `region_taxonomy.csv` | all 1,341 regions with class, confidence, superclass and descriptors |
| `region_taxonomy_atlas.csv` | the second, independent labelling of the same regions |
| `hard_regions.csv` | the corpus: contiguous hard regions with criterion counts |
| `descriptors.py` | descriptor computation |
| `generative_models.py` | the six candidate generative processes |
| `model_comparison.csv` | held-out verdicts, per class |
| `model_comparison_relabelled.csv` | the same verdicts under the second labelling |
| `register_ablation.csv` | the register ablation experiment |
| `centromere_architecture.csv` | per-chromosome centromeric architecture |
| `hor_period_lattice.csv` | HOR periods and lattice conformance |
| `gradients.csv` | homogeneity gradient under both edge definitions |
| `acrocentric_sharing.csv` | short-arm sharing after rDNA exclusion |
| `modelled_screen.csv` | screen results and verified units |
| `descriptor_validation.csv` | descriptor recovery on synthetic known structures |
| `cluster_selection.csv` | class-count selection criterion curves |
