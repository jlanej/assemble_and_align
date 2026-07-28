# The good, the unclear and the failed: where assembly-to-reference alignment breaks, and why

*NA19240 (Yoruban, HPRC release 2 v1.0.1, both haplotypes) → T2T-CHM13v2.0 · 305,492 × 10 kb windows*
*2026-07-28 · all proportions with Wilson 95% intervals*

---

## Summary

Three questions were asked of a real de novo assembly aligned to a complete reference: what
exactly do "unclear" and "failed" mean, where in the genome do they fall, and — the question
that turned out to matter most — do those regions have a single true alignment at all.

The answer to the last one is no, for a measurable fraction of the genome. **4.67%
of the reference (14,280 windows, 142.8 Mb) has a best and a
second-best placement whose chaining scores are indistinguishable** (s2/s1 ≥ 0.99). Not one of
those windows is CONFIDENT. And the degeneracy is a property of the **sequence**, not of the
aligner: a measure computed with no aligner anywhere — canonical 31-mer multiplicity — predicts
the tied set with held-out AUC **0.9881** on chromosomes never used for fitting, against a
pre-registered falsification threshold of ≤ 0.60.

That reframes the engineering problem. In these regions a better aligner cannot find the right
answer, because there is no unique right answer to find. The honest output is a set of
placements with a posterior, or an explicit "unresolvable" verdict — not a single alignment
carrying a confidence score.

![Degeneracy synthesis]({{artifact:72f1a2ba-ca5c-464e-9233-c053c7e1ca09}})

---

## 1. What the three classes mean

Full specification in `METHODS_trichotomy.md`; this is the short form. Every window is scored on
three axes, each computed from quantities the aligner itself emits:

| axis | field | question |
|---|---|---|
| coverage | summed aligned bp / window bp | is there a placement at all? |
| ambiguity | `s2/s1`, max over overlapping primaries | is the placement unique? |
| coherence | colinearity + placement stability across settings | is the placement self-consistent? |

**FAILED** fires if any of four criteria trip: no placement (F1), contradictory placements
claiming the same window (F2), shattered into incoherent fragments (F3), or presence itself
unstable across settings (F4). **CONFIDENT** requires all four of: ≥ 90% covered (C1),
`s2/s1` ≤ 0.50 (C2), colinear (C3), stable across settings (C4). **UNCLEAR is the residual** —
deliberately not defined by its own thresholds, so that "is UNCLEAR merely milder FAILED?"
remains an empirical question rather than a definitional one.

FAILED is evaluated first. No threshold in the classification is validated against external
truth; all are descriptive, chosen a priori from the meaning of the quantity. That is a
limitation and it is stated here rather than in a footnote.

### The result that governs how much to trust the rest

Sweeping the placement-stability tolerance from 10 kb to 1 Mb: **the FAILED fraction does not
move at all** (0.0546 at every tolerance), while the CONFIDENT/UNCLEAR boundary moves from
0.3707 to 0.9012. FAILED is a robust claim about the genome. The CONFIDENT/UNCLEAR line is a
choice, and any statement resting on it inherits that fragility.

---

## 2. Where failure is, and what kind

![Karyogram]({{artifact:09157d37-36dc-47ef-bc88-77bfc41c5b20}})

The interactive version — `karyogram_na19240.html`, 4.52 MB, canvas-rendered, **zero external
references** so it works offline from a `file://` URL indefinitely — lets you toggle class, cause
and the s2/s1 degeneracy view, and click any region for its full evidence row. I verified it
carries no `http` references at all and that its embedded record count matches the source table.

**FAILED and UNCLEAR are different regimes, not a severity gradient.** FAILED is 85.45%
satellite. UNCLEAR is 44.61% unique sequence and 21.62% segmental duplication, with segdups
carrying an odds ratio of 8.72 [7.94–9.57] of landing in UNCLEAR rather than FAILED.

**And UNCLEAR is itself two populations under one label.** The criterion-pattern × context
association is Cramér's V = 0.532 for UNCLEAR (χ² = 28,033, 44 df, n = 24,741)
versus 0.123 for FAILED. In unique sequence, 98.17% of UNCLEAR windows violate stability
and 1.34% violate ambiguity (n = 11,046); in segmental duplications the pattern inverts to
96.88% ambiguity and 15.24% stability (n = 5,354).

That split explains the earlier "coin flip" finding. UNCLEAR reproduced between haplotypes only
50.46% of the time — but decomposed by route, reproducibility is **78.45%** [0.7772-0.7915]
for ambiguity-driven windows (n = 12,624) and **17.87%** [0.1716-0.1861] for
instability-driven ones (n = 10,608), surviving context stratification (Mantel-Haenszel
OR 3.78). **Ambiguity is a reproducible property of the reference locus; instability is
substantially a property of the individual assembly.** Those need different fixes, and lumping
them into one "hard region" flag guarantees the wrong one gets applied.

The criteria are also genuinely non-redundant rather than four noisy views of one severity:
F1 and F2 are logically exclusive and observed so (0 of 16,689 co-occurrences against a
feasible 3,075), and C2/C4 within UNCLEAR are near-maximally disjoint (co-occurrence
3,263 where independence predicts 7,818; lift 0.42).

---

## 3. What the failures look like

![Good, unclear, failed]({{artifact:cb28b4a8-0490-4443-81ab-6df74ef89731}})

This figure changed how I describe the problem, because it began as a straightforward triptych
and the data refused it.

**For the ambiguity-driven failures, the failure is invisible in the best alignment.** Dot-plotting
each window against its best-scoring assembly interval does *not* separate CONFIDENT from
UNCLEAR: the CONFIDENT control
and the ambiguity-driven UNCLEAR exemplar both put 0.00% of their exact k = 31 matches off the
main diagonal. Both look perfect. The mechanism only becomes visible when the **runner-up** is
drawn — hence the 2 × 3 best/second-best design rather than a 1 × 3 triptych. (12 exemplars in
total, selection rule fixed before any plot was inspected.)

This does **not** hold for the satellite failures: panel c shows 61.07% of its matches off the
main diagonal in the best alignment alone. Satellite failure is visible without a runner-up;
segdup-driven ambiguity is not. That distinction is the same UNCLEAR/FAILED split as §2, seen
at base resolution. The figure's own title states the claim unqualified, which overstates it —
read it as applying to panels a/b/d/e, not to c/f.

Panel **d** is the point of the whole figure: for the CONFIDENT window there is *no second
placement to draw* — one alignment record in the entire assembly. For the UNCLEAR and FAILED
windows the runner-up scores **99.89%** and **99.99%** of the best. A clean-looking best alignment
is not evidence of a unique one.

**Negative result, pre-stated as a test and answered against the hypothesis:** the four FAILED
criteria do **not** have visually distinct dot-plot signatures. Sequence context explains more of
the off-diagonal fraction (Kruskal–Wallis η² = 0.642) than criterion does (η² = 0.466, n = 320
windows, 40 sampled per criterion, seeded). Within satellite windows, F1/F3/F4 are pairwise
indistinguishable. A dot plot diagnoses *why the sequence is hard*, not *which criterion tripped* —
worth knowing before anyone builds a visual triage tool on the opposite premise.

The acrocentric exemplar is the vivid one. At chr22:15,410,000–15,420,000 there are
101 near-optimal placements — 83 on chr22 and 18 on **chr14** — with the best off-chromosome
competitor at 0.9977 of the best score and only 1.99% divergent. "Which chromosome does this
sequence belong to" has no unique answer here. Independently sampled: **67%**
[62.76-70.98] of tied acrocentric short-arm windows have a near-equal competitor on a
different chromosome (335/500) versus 2.2% [1.23-3.90] of tied metacentric windows and
0% [0.00-1.26] of CONFIDENT controls — odds ratio 90.3 [48.26-168.78], n = 1,000.

---

## 4. Is there one true alignment?

Four kinds of degeneracy were pre-registered in `DEGENERACY_SPEC.md` before measurement, each
with its own falsification criterion.

**Score degeneracy — yes, and not a knife-edge.** Of 10,664 tied windows enumerated
(74.7% of the tied set), **41.5%** have ≥ 2 distinct near-optimal loci within 1% of the
optimum (max 22), **68.8%** have ≥ 2 distinct offsets (max 67), and **3%** have
placements whose scores are **byte-identical** — a threshold-free criterion, where the reported
winner is minimap2's internal tie-break rather than the score. "Two equal options" understates it;
some loci have dozens.

**Objective sensitivity — the scoring function decides the answer.** Changing only the preset
(asm5 vs asm10) moves the chosen top placement in **17.09%** [16.48-17.72] of tied windows
versus 1.71% of non-tied (OR 11.83 [10.71-13.08]). When it moves, median shift
**800 kb**, p90 4.7 Mb, max 102 Mb, and 2.54% move to a different chromosome.

**Interchromosomal degeneracy.** The competing placement is on a *different chromosome* in
**39.58%** [37.93-41.25] of tied acrocentric windows versus 1.10% elsewhere —
odds ratio **58.7** [46.68-73.91]. This survived a correction that *strengthened* it:
32 of 65 assembly contigs carry `chr15_..._random`-style names, and an initial exact-string
comparison miscounted same-chromosome scaffold competitors as interchromosomal. Judging on the
base chromosome lowered the overall figure (14.45% → 13.08%) and raised the acrocentric
odds ratio (23.16 → 58.73), because the spurious calls sat outside the acrocentrics.

**Combinatorial ambiguity — measured, not estimated.** 21.62% of segmental-duplication copy
units (1,278/5,911, on NA19240's own coordinates) have ≥ 2 partners within 0.5% identity
of the closest, so copy assignment has no unique answer before any aligner runs. Higher-copy
families are *more* identical (median inter-copy identity 0.930 at 2 copies rising to
0.978 above 20 copies), so the ambiguity compounds rather than averaging out.

**Representational non-uniqueness — a clean negative.** Holding placement fixed and varying the
objective across six settings, 1,980 probe windows possess at least one score-tied objective pair,
of which 361 are themselves in the tied set. Among those 361 tied windows, only **2.49%**
(≈ 9 windows) fall below 0.99 column agreement — against 1.03% of the 1,619
non-tied valid windows — with p95 maximum shift 5 bp.

The aggregate median column agreement of 1.000 should **not** be quoted on its own: 186 probe
windows have no near-tied objective pair at all, and the aggregation initialiser wrote those as
perfect agreement, so the pooled median is partly a sentinel value rather than a measurement. The
restricted figures above are the measurement. Either way the conclusion is the same and it is a
negative: **the degeneracy lives in placement, not in CIGAR representation.** The classic
indel-in-a-repeat problem is real but small — placement is what matters.

### The decisive test, and the limit on it

If degeneracy were a minimap2 artefact, better algorithms would fix it. It is not. An
alignment-free measure — canonical 31-mer multiplicity, FracMinHash sketch, no aligner anywhere in
the pipeline — predicts the tied set with held-out **AUC 0.9881** (fit on odd chromosomes,
tested on even, n = 141,837), against a pre-registered falsification threshold of
≤ 0.60. Best single feature alone: 0.9864. Median genome-wide 31-mer multiplicity is
**1,115 in tied windows versus 2 in non-tied**. GC content and N-fraction give 0.513 and 0.500,
so this is not a compositional artefact.

**The honesty number.** 44.69% of the tied set (6,382 windows, 63.8 Mb) is a **shared blind
spot** where every external arbiter is silent — winnowmap and minigraph-cactus were run with
asm5-class settings that do not traverse satellite. Tool-independence is provably untestable there
and is **not** claimed. Where an external tool can speak, it agrees: 14.40%
[13.64-15.19] of tied windows called degenerate versus 3.87% of non-tied
(OR 4.18 [3.60-4.86]); winnowmap MAPQ0 odds ratio 7.40 [5.58-9.82].

Final classification of all 305,492 windows: **RESOLVED 95.135%** (290,629),
**IRREDUCIBLE 3.738%** [3.671-3.805] (11,418 windows = 114.2 Mb), score-tied but
externally untestable 1.128% (3,445 = 34.5 Mb). The irreducible figure depends on where
the k-mer-multiplicity cut sits — 148 Mb at the 90th percentile, 114 Mb at the 95th, 31 Mb at the
99th — so **the range is the result, not a point estimate**.

---

## 5. Which genes, and what a report should say

| criterion | all genes | clinically reported | GIAB CMRG |
|---|---|---|---|
| any degenerate overlap | 350 | 114 | 7 |
| any irreducible | 60 | 14 | 0 |
| ≥ 50% irreducible | 43 | 5 | 0 |
| 100% irreducible | 36 | 3 | 0 |

**The result a clinical reader will remember: *SMN2* is 100% degenerate and 100% irreducible, and
*SMN1* is 100% degenerate.** That is the spinal muscular atrophy locus, where the clinical question
is literally a copy count of two near-identical paralogues. All four *SMN2* windows sit at
s2/s1 ≈ 0.99 with 2 enumerated near-optimal loci and segmental-duplication coverage 1.00. The
corroborating external arbiter there is the paternal minigraph-cactus chain, which reports 2
competing chains; winnowmap is silent.

This is a coherence check on the method, not a coincidence: the locus the field already knows is
hardest is the one the measurement flags hardest, and it was reached without using any curated
hardness list. Note the converse, too — only 7 GIAB CMRG genes overlap the degenerate class and
**zero** are irreducible, consistent with the earlier finding that CMRG is a curation-priority
list rather than a hardness ranking.

### What follows, concretely

**For variant calling.** In an irreducible region a caller emitting one genotype with one quality
score is asserting something the data cannot support. The defensible output is a set of candidate
placements with a posterior over them, or an explicit no-call with a reason code. A caller that
silently picks minimap2's tie-break — which is what happens today in the 3% of tied windows
with byte-identical scores — is reporting an implementation detail as biology.

**For clinical reporting.** "No pathogenic variant detected" and "this region has no unique
alignment" are different statements and should never be rendered identically. A report touching any
of the 14 clinically reported genes overlapping the irreducible class needs the second
sentence. For *SMN1*/*SMN2* specifically, orthogonal assays already exist and this measurement says
why they remain necessary.

**For benchmarking.** Scoring a callset against a truth set inside an irreducible region measures
agreement with whichever tool built the truth set, not correctness. The 63.8 Mb shared blind
spot is exactly where that circularity is undetectable, because no independent arbiter can speak.
Benchmarks should publish their degeneracy stratification and report inside and outside it
separately.

**For the programme's proposed methods.** This phase changes their priority. *PosteriorPath*
(marginalising over alignment paths rather than reporting one) and *FamilyFlow* (copy-number-
constrained assignment across paralogue families) are the two that address irreducibility directly,
and the segdup measurement — 21.62% of copy units with ≥ 2 equally close partners — is exactly
*FamilyFlow*'s target. Conversely, effort aimed at representational normalisation has a small
ceiling here: p95 shift 5 bp means there is little left to win.

And the cheap operational win stands: because degeneracy is sequence-intrinsic and predictable at
AUC 0.9881 with **no aligner**, a degeneracy track can be precomputed once per reference and
shipped. Every consumer then gets the flag for free.

---

## 6. Limitations

- **One sample, one assembler, one reference pair.** Nothing here separates properties of NA19240
  from properties of hifiasm-class assembly or of CHM13 as a target. The obvious next experiment is
  a second HPRC sample from a different population: if the irreducible set is *the same* 114 Mb, it
  is a property of the reference and can ship as a static track; if not, it must be computed per
  genome. That is cheap and decisive.
- **"Zero CONFIDENT windows are tied" is partly definitional.** CONFIDENT requires s2/s1 ≤ 0.50 and
  tied means ≥ 0.99, so the disjointness is guaranteed by construction. The informative content is
  the *distribution* — that the tied mass is concentrated rather than smeared — not the emptiness of
  the intersection.
- **No threshold in the classification is validated** against external truth. All are descriptive.
- **The contested-placement labels are not error labels.** Every measurement here says tools
  disagree, or that scores tie. None demonstrates that a particular alignment is *wrong*. Per-locus
  ground truth for assembly correctness still requires orthogonal experimental validation, and that
  remains Phase 1 of the roadmap.
- **44.69% of the tied set is externally untestable** and is reported as its own class rather
  than being folded into either the corroborated or the refuted side.
- **Enumeration is censored.** 30.2% of enumerated windows hit the secondary-alignment cap, so
  counts of near-optimal placements are lower bounds.
- **74.7% of the tied set was enumerated**, not all of it; the remainder is characterised only
  by its s2/s1 value.

---

## 7. Reproducing this

```
METHODS_trichotomy.md     the classification, to reimplementation grade
DEGENERACY_SPEC.md        the four degeneracy definitions, pre-registered
karyogram_na19240.html    interactive genome browser, offline, no dependencies
degeneracy_windows.parquet every window classified RESOLVED / IRREDUCIBLE / untestable
dotplot_regions.csv       exemplar coordinates with provenance for each interval
failure_anatomy.csv       criterion co-occurrence by context and chromosome
```

Dot plots use the exact-k-mer implementation from the user's `long_read_visualization`
repository (forward / reverse-complement / palindrome classification following wotplot,
Fedarko 2023, *JOSS* 8(92):6012), validated on five behavioural tests before use and left
unmodified.
