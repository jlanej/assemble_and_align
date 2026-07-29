# The geometry of unalignable DNA: a structural description of the human genome's irreducible regions

*T2T-CHM13v2.0 and NA19240 (HPRC release 2, both haplotypes) · self-comparison only, no aligner used anywhere*
*2026-07-28 · all intervals bootstrap or Wilson 95%*

---

## Summary

Earlier phases of this programme described the genome's hardest regions **extrinsically** — by how
alignment tools fail on them. This one describes them **intrinsically**: what the sequence *is*,
geometrically and mathematically. Self-comparison needs no aligner, so nothing here inherits the
circularity that constrained every prior measurement.

**1. They are not fractal.** The hypothesis was worth testing and it fails cleanly. Against
pre-registered criteria a discrete repeat hierarchy beats a power law by median ΔBIC =
677,312, winning 36/48 sub-windows while the power law wins 0/48. The box-counting
dimension is non-integer (1.128, 95% CI [1.106, 1.152]) but its log-log fit reaches only
R² = 0.957 against a pre-registered floor of 0.99, and the dimension **moves with fit range**
(0.998 (narrow) / 1.128 (prereg) / 1.282 (upper)). A fractal has one exponent; this has one per scale.

**2. The right model is an integer lattice.** The characteristic scales are a 170.008 bp monomer
(95% CI [169.857, 170.189], n = 42 independently measured HOR periods) plus a higher-order repeat of *exactly*
n monomers, n ∈ {2, 4, 5, 6, 8, 15, 16} across the eight arrays measured (two arrays share n = 16), deviating from n × 170 by at most
21 bp. The monomer estimate **excludes the canonical 171 bp**. A second estimator — per-array
harmonic-lag regression on the same offset ladders — gives 169.99 bp and also excludes it, and
forcing m = 171 inflates residual RMS from 5.14 to 11.9 bp. The two estimators are *not* independent:
both read the same measured periods, so the second is a consistency check on the fitting, not
corroboration from independent data. Confirming this against an orthogonal measurement — annotated
monomer boundaries, or a different assembly's arrays — is the outstanding test.

**3. Similarity barely decays with separation — and the contrast, not the flatness, is the
signature.** Median decay exponent across 8 arrays is -0.0157 (range -0.059 to +0.002) over
1.9 decades. Be precise about this: the slopes are *small*, not statistically zero —
0/8 regions have a CI containing zero (Wilcoxon p = 0.0156). Unique controls are flat too,
at Jaccard 0.00084. What distinguishes these arrays is flatness **at high similarity**:
0.542 vs 0.00084, a 646-fold gap. Segmental duplications dissociate cleanly — they decay
8.61× faster (0.1351 vs 0.0157, Mann-Whitney p = 0.024) at 112× lower similarity.

**4. What looks like divergence is phase drift.** At separations ≥ 500 kb, base identity measured
at an exact multiple of the repeat unit is 0.2622 — near the ~0.25 expected of unrelated
sequence. After a phase shift of **less than one repeat unit** (median 1,280 bp) it is
0.9669. Megabase-separated satellite is near-identical; only the register slips. After
register correction the residual decay is -0.0191 per decade and 7/7 regions have a CI
containing zero — *now* it is genuinely flat.

![Structural synthesis]({{artifact:b407419f-3e41-4ac6-b768-f94340d77512}})

---

## 1. Methods, and the artefact that nearly wrecked them

Everything here is **alignment-free**. Two primitives:

**Exact k-mer dot plots** for base resolution, using the implementation in the user's
`long_read_visualization` repository unmodified (forward / reverse-complement / palindrome
classification following wotplot, Fedarko 2023, *JOSS* 8(92):6012). Fast enough for panels up to
~100 kb; k = 31 is too specific for megabase structure because monomers diverge.

**Coarse-grained self-similarity** for megabase scale: tile the sequence, take the canonical
k-mer set per tile, compute the tile × tile Jaccard matrix by sparse incidence-matrix product.
This *is* a coarse-grained dot plot and it scales — 1780 × 1780 in 1.3 s, validated against a
naive implementation to 3 × 10⁻⁸.

### 1.1 The modelled-array artefact, and two screens that fail

**The largest contiguous irreducible satellite run in T2T-CHM13 is not assembled sequence.**
chr13:5.78–9.34 Mb is **94.66%** modelled [91.82–96.56%, 337/356 windows]: consecutive
46,970 bp units are **bit-for-bit identical** (Hamming distance 0 over all 46,970 bases; 67 of 75
probes identical across 3.1 Mb). Real satellite never does this. CHM13's rDNA arrays were modelled
rather than assembled, and the acrocentric short arms carry them.

Genome-wide, 0.389% of windows [0.368–0.412%] — 11.9 Mb — contain 10 kb recurring
bit-identically within ±250 kb. **9.35% of IRREDUCIBLE windows are modelled** [8.83–9.90%,
1,068/11,418], versus 0.033% of RESOLVED windows — a ~280× enrichment in exactly the class this
programme cares about.

This region was my pilot and it seeded all four tracks. Two intuitive screens **failed** to catch
it, worth recording because both look sufficient:

1. *Random probe pairs* — 40 probes × 780 pairs per region found **zero** bit-identical pairs even
   in the known-modelled region, because random probes are essentially never separated by an exact
   multiple of the ~47 kb unit.
2. *Hashing windows on a fixed stride* — a 1 kb stride never lands on a 46,970 bp period either.

What works is a **shift-identity profile** — for candidate period p, the fraction of bases with
s[i] = s[i+p] — plus a **period-size condition**: near-perfect identity at a *large* period
(> 10 kb) marks a modelled array, whereas high identity at a 171 bp multiple is real, homogenised
alpha-satellite HOR and must not be excluded. Without that condition the screen wrongly discards
chr19, which reaches 0.913 identity at period 340 bp (= 2 × 170) — dimeric HOR, genuine biology.

### 1.2 A correction to my own contribution

I controlled the tile-size confound with a fixed-cardinality Jaccard, subsampling each tile to
m = 200 k-mers, and reported that the scaling "reversed". **That estimator is biased.** Drawing m
codes independently from each tile returns 0.1298 on two copies of *identical* sequence whose true
Jaccard is 1.0 — matching the closed form m/(2S−m) = 0.1295 exactly. The reversal was the
estimator's artefact. Under a consistent sketch the residual slope is 0.085, and the
separation result reproduces. My screen also misclassified chr15p as assembled; it is modelled at
period 42,527, which my 10 bp sweep grid missed. Both errors were caught by the tracks, not by me.

---

## 2. Six geometric motifs describe these regions without any alignment

![Motif gallery]({{artifact:24724031-4034-4b99-9d3d-481a88897be8}})

All 179 surveyed regions fall into one of six classes, each with an operational definition
computable directly from the self-similarity matrix. Frequencies among the 121 irreducible
regions, Wilson 95%:

| motif | operational definition | frequency |
|---|---|---|
| homogenised plateau | J > 0.6 in > 25% of pairs, no decay | 41/121 = 0.339 [0.261, 0.427] |
| uniform moderate | J > 0.3 widespread, plateau < 25% | 37/121 = 0.306 [0.231, 0.393] |
| flat nonrepetitive | mean J < 0.01 | 29/121 = 0.240 [0.172, 0.323] |
| graded decay | ρ(J, distance) ≤ −0.30 | 8/121 = 0.066 [0.034, 0.125] |
| banded dispersed | J > 0.3 rare, > 50% of mass in bands | 4/121 = 0.033 [0.013, 0.082] |
| inverted repeat | reverse-complement J > 0.3 in ≥ 1% of pairs | 2/121 = 0.017 [0.005, 0.058] |

**The alignment-free taxonomy recovers the alignment-derived one.** Bias-corrected Cramér's V =
0.694 against degeneracy class (χ² = 90.7, n = 179); V = 0.548 against context
(AMI = 0.523). As a binary structured-vs-flat call: sensitivity 0.760
[0.677–0.828], **specificity 1.000** [0.938–1.000], Fisher exact
p = 1.7e-25. Restricted to satellite context the correspondence is exact: 86/86 structured
vs 58/58 controls flat.

One figure in the repository, `structure/geometry/fig3_scale_ladder.png`, uses the chr13 pilot as
its worked example and therefore visualises the rDNA model rather than satellite biology. It is
retained with a prominent artefact banner rather than deleted, because the contrast between it
and the artefact-free arrays in `fig1_scaling.png` is instructive. Its panel e/f titles also
overlap. Two further figure footnotes describe their k-mer sets as "canonical" when the maps were
built from non-canonical k-mers; the motif calls are unaffected because every comparison uses the
same convention throughout.

Motif calls are robust to the k-mer length: κ = 0.785 between k = 20 and k = 31 (85.5% agreement).

That is the phase's central conceptual result. **The structural description is the deeper one**;
alignment behaviour is a consequence of it, not the other way round.

---

## 3. The acrocentric result, seen directly

![Acrocentric cross-comparison]({{artifact:289fec61-78cd-4899-99f9-da77f7978f71}})

The prior phase found that 39.6% of tied acrocentric windows have their competing placement on a
*different chromosome* (odds ratio 58.7). Here is the sequence-level reason: **all 10 acrocentric
short-arm pairs share near-identical megabase blocks**, maximum between-arm 10 kb tile Jaccard
0.979. That survives excluding modelled zones (10/10 pairs retain a J > 0.60 tile pair after
removing them, and only 9.2% of contributing tiles lie in modelled zones), and the observed
sharing exceeds a shuffled null by ~250,000×. Control pairs above J = 0.3: 0.

**The geometry recovers classical cytogenetics unprompted.** Pairs 13–21 and 14–22 — the pairings
known from nucleolar organiser and satellite-DNA cytogenetics — give mean r = 0.6083 (n = 6
pair-assembly observations) versus 0.0216 for the other 8 pairs (n = 24); difference +0.587,
Mann-Whitney p = 1.7e-06. The dominant period is *identical* within literature pairs in
5/6 and in 0/24 of the other pairs. chr14 and chr22 carry the same 1364 bp 8-monomer unit in
CHM13 **and both NA19240 haplotypes**.

Nothing in this analysis was told which chromosomes are acrocentric, or that 13–21 and 14–22 are
a classical pairing. It fell out of tile-level sequence self-similarity.

---

## 4. Comparative structure and mechanism

![Mechanism]({{artifact:387db537-3e9c-462c-97b4-1357f506ff2e}})

**Architecture is chromosome-specific and survives crossing between individuals.** Full-spectrum
correlation for the same array in different genomes is r = 0.7155 (n = 28 pairs) versus
0.0927 for different chromosomes within CHM13 (n = 91): difference +0.623, Cohen's d = 2.82,
Mann-Whitney p = 4.5e-13. A chr7 array in one person resembles a chr7 array in another far
more than it resembles a chr5 array in the same genome.

**Period is conserved while length varies.** Median CV of HOR period across the trio is 0.0000 —
*exactly* identical in all three assemblies for 9 of 14 chromosomes — while median CV of array
length is 0.1445, with lengths differing up to 2.33-fold. This is copy-number variation on a
fixed architecture. Reported as **partial support**: the paired Wilcoxon does not reach
significance (p = 0.148, n = 14) and the pre-registered CV(length) > 0.15 threshold was narrowly
missed at 0.145.

**Candidate new observation — arrays are most homogeneous at their centre.** Interior minus edge
homogeneity is +0.3001 [0.2339, 0.3672], n = 42 arrays, Wilcoxon p = 3.18e-12,
interior higher in 40/42. A symmetric quadratic beats a monotone linear model with negative
curvature in 34/42 arrays (median R² 0.70 vs 0.14).

The obvious alternative is edge dilution — array margins containing non-satellite sequence — and
it is **excluded**: mean alpha-satellite coverage is ≥ 96% in every decile including both edges,
and on the strict ≥ 99%-alpha subset the effect persists at +0.2672
[0.1943, 0.3432], n = 40. Spearman distance-from-centre vs homogeneity is
-0.462, still -0.399 after regressing out coverage.

A centre-high gradient is what unequal crossing over and gene conversion predict if exchange is
most frequent in array interiors and edges exchange with flanking unique sequence. It is
inconsistent with uniform whole-array homogenisation, which predicts a flat profile.

---

## 5. Does the structural description predict anything? Mostly no — with one exception that matters

This is the hard test: a beautiful mathematical description earns its place only if it explains
something the existing descriptions do not. It was pre-registered, fit on odd chromosomes and
tested on even, and the expected outcome was a null. It is a null.

**Primary result — within-window geometry adds nothing.** Combined structural + k-mer features
reach AUC 0.9932 versus 0.9926 for k-mer multiplicity alone: ΔAUC **+0.00053**
[-0.00032, +0.00143], DeLong p = 0.237, n = 141,837 held-out windows with 3,973 positive.
Structural features *alone* are worse than both incumbents (0.9677 vs 0.9806 for
annotation alone). And they cost **39.6× one alignment run** in CPU (4.44× wall-clock)
against 2.14× for k-mers and 0.0036× for annotation.

The null **survives the artefact audit**: excluding all modelled windows from fit and test,
ΔAUC = +0.00015 [-0.00072, +0.00117]. So it is not an artefact of the rDNA models, and no
structural feature is merely a modelled-array detector.

**The exception — structure wins decisively where it crosses chromosomes.** On predicting whether
a window's competing placement is *interchromosomal*, adding cross-chromosome structural sharing
to k-mer multiplicity raises AUC 0.8422 → 0.9055: ΔAUC **+0.06328**
[+0.05373, +0.07307], DeLong p = 1.8e-37, n = 12,487. The carrying feature is `c2_frac_offchrom`
— the share-weighted fraction of a window's 31-mer content found on *other* chromosomes.

It also helps on two related tasks: not-CONFIDENT +0.02730 [+0.02519, +0.02940] and
IRREDUCIBLE-vs-score-tied +0.01275 [+0.00969, +0.01594]. Both CIs exclude zero.

The pattern is coherent and worth stating plainly. **A k-mer count already knows how repetitive a
window is; what it cannot know is *where else* that content lives.** Geometry within a window is
redundant with multiplicity. Geometry *between* chromosomes is not.

---

## 6. What this means

**For the programme.** The structural description does not replace the k-mer predictor for triage —
it is 18× more expensive for no gain. Its value is explanatory, plus one deployable piece: a
cross-chromosome sharing feature that should go into FamilyFlow, since knowing a locus competes
*with another chromosome* is exactly what copy-number-constrained assignment needs.

**For representation.** These regions have a compact description: a monomer length, an integer
HOR multiple, an array length, a homogeneity profile, and a phase. That is five numbers, not a
coordinate interval. A variant inside such an array is better reported as a change to one of those
parameters — a copy count, a unit variant, a phase shift — than as a position on a linear
reference that the sequence does not honour. The phase-drift result makes this concrete: two
megabase-separated copies are 97% identical but register-shifted, so a coordinate-based
representation records a difference that is not a sequence difference.

**Novelty, stated conservatively.** The monomer/HOR hierarchy, acrocentric sharing, and
homogenisation are established biology and are cited as such in the accompanying baseline
document. Three findings are, on the retrieved literature, candidate new observations: the
**centre-high homogeneity gradient** with edge dilution excluded; the **register-drift
decomposition** showing apparent distance decay is phase, not divergence; and the **170.008 bp
realised monomer spacing** whose CI excludes the canonical 171 bp. Each is stated with the
falsification test that was run against it.

## 7. Limitations

Two genomes only; NA19240 and CHM13 do not span human diversity, and structural differences
between them cannot always be separated from assembly artefact. The register-drift result is
measured on one array class. The centre-high gradient is a correlation with position, not a
demonstrated mechanism. The self-similarity statistic depends on k, though motif calls are robust
(κ = 0.785 between k = 20 and 31). And the modelled-array problem means any published statistic
over T2T-CHM13 satellite that did not screen for bit-identical recurrence is contaminated at the
level quantified in §1.1 — including, until corrected, several of mine.

---

*Data: T2T-CHM13v2.0 (UCSC hs1); NA19240 HPRC release 2 v1.0.1 both haplotypes. Dot plots use the
exact-k-mer implementation from `long_read_visualization`, unmodified.*
