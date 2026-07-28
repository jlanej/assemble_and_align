# NA19240 → T2T-CHM13: where assembly alignment works, where it is unclear, and where it fails

*A real de novo assembly stress-test of the calibrated-confidence programme.*

**Assembly:** NA19240 (Yoruban, 1000G YRI trio child), HPRC release2 v1.0.1, both haplotypes
**Reference:** T2T-CHM13v2.0
**Scale:** 305,492 × 10 kb windows · 3.055 Gb · 8 effective minimap2 settings + MUMmer4 + HPRC winnowmap + HPRC minigraph-cactus
**Date:** 2026-07-28

---

## Why this experiment

The preceding programme had one structural weakness, stated plainly in its own report: **no assembly was ever built.** Prototype 1 *predicted* locus difficulty and validated against reference-to-reference placement ambiguity. Prototype 2 measured *representation instability* with the sequence held identical and contig structure excluded by construction. Neither had ever watched a real assembly fail.

This experiment supplies the missing substrate. A real de novo assembly brings everything the earlier designs excluded — real contig breaks, real assembly error, real haplotype structure, and real population divergence. NA19240 was chosen deliberately: CHM13 is of predominantly European-like haplotype origin, so a Yoruban genome carries genuinely elevated divergence, and reference bias becomes part of the phenomenon under study rather than a nuisance to control away.

![NA19240 synthesis]({{artifact:50de126c-6fbe-414a-8732-96030fb116e9}})

**Figure 1.** Six-panel synthesis. (A) The trichotomy genome-wide. (B) UNCLEAR and FAILED are compositionally distinct regimes. (C) Haplotype reproducibility of each class. (D) The a-priori score tested prospectively. (E) Calibration survives within an aligner and collapses across aligners. (F) Reference-free prediction, cost versus information.

---

## 1. The headline answer: 86 / 8 / 5

Alignment of NA19240 to T2T-CHM13 is **CONFIDENT over 86.43%** of the reference [Wilson 95% 86.31–86.55], **UNCLEAR over 8.10%** [8.01–8.20], and **FAILED over 5.46%** [5.38–5.54] of 305,492 windows — 2,640.4 Mb / 247.6 Mb / 166.9 Mb respectively. Classes were defined operationally *before* outcomes were computed and the specification was pre-registered as an artifact.

I verified every one of these figures independently by recounting the delivered BED: 264,043 / 24,760 / 16,689 windows, Wilson intervals recomputed from scratch, all matching to the reported precision.

**Roughly one basepair in seven of the human reference is not confidently alignable from a high-quality, near-T2T assembly of a healthy individual.** That is the number worth carrying away.

### 1.1 UNCLEAR is a different regime, not milder failure

The design question was whether UNCLEAR is simply "less extreme FAILED". It is not, and the composition proves it:

| Class | unique | segdup | satellite | centromeric |
|---|---|---|---|---|
| CONFIDENT | 90.87% | 1.14% | 0.62% | 5.57% |
| UNCLEAR | 44.61% | **21.62%** | 16.23% | 16.41% |
| FAILED | 0.58% | 3.07% | **85.45%** | 10.84% |

Segmental duplication's share of UNCLEAR (21.62%) **exceeds its share of both CONFIDENT and FAILED** — the composition is not a monotone interpolation. Segdups carry an odds ratio of **8.72** [Woolf 95% 7.94–9.57] of being UNCLEAR rather than FAILED (χ²=20,829, 4 df, p<1e-300, n=41,449). Of segdup windows, 60.24% are UNCLEAR [59.22–61.25] but only 5.76% FAILED [5.30–6.26] (n=8,888).

**FAILED is a satellite regime; UNCLEAR is a paralog-ambiguity regime.** They have different causes and need different remedies — a single "hard region" flag conflates them.

### 1.2 More than half the failure cannot be attributed

Of FAILED windows, only **1.41%** [1.25–1.60] are confidently genuine biological absence or divergence (2.4 Mb), **41.63%** [40.88–42.38] are confidently method failure (69.5 Mb), and **56.96%** [56.21–57.71] — 95.1 Mb — **cannot be attributed either way**. Both external arbiters were produced with asm5-class settings that do not traverse satellite, so their silence there is a shared blind spot rather than independent evidence.

This is the honest state of the art: for the majority of failed sequence, we cannot currently say whether the genome differs or the aligner gave up.

---

## 2. Holding the genome constant: the haplotype control

The two haplotypes are independently assembled from the same individual, classified on identical symmetric axes. Reproducibility by class:

| Class | Reproduced in the other haplotype | n |
|---|---|---|
| CONFIDENT | **97.47%** [97.41–97.53] | 265,014 |
| FAILED | 74.08% [73.36–74.78] | 14,544 |
| UNCLEAR | **50.46%** [49.85–51.07] | 25,934 |

Overall concordance 92.36%, Cohen κ = 0.670.

**Holding the genome constant, the UNCLEAR call is essentially a coin flip.** The class that most needs a reliable flag is the least reproducible one. 571 windows swap outright between CONFIDENT and FAILED between two assemblies of the same person.

---

## 3. Prospective validation: does the a-priori score survive contact with reality?

This is the test Prototype 1 could not run. Its parameter-free score, computed from GRCh38 annotation with no knowledge of this assembly, was evaluated against real outcomes at 3,385 loci.

| Evaluation | ROC AUC | 95% CI | Top-decile OR |
|---|---|---|---|
| Prototype 1 internal (shares its aligner with its label) | 0.975 | 0.967–0.982 | 297 |
| NA19240, minimap2-derived label | 0.955 | 0.925–0.981 | 40.8 [29.7–56.1] |
| **NA19240, independent minigraph-cactus label** | **0.882** | **0.812–0.959** | 14.6 [10.6–20.0] |

I recomputed these from the delivered per-locus table: weighted AUC 0.9548 and 0.8816, average precision 0.7716 and 0.2438, base rates 0.0374 and 0.0121 — reproducing the reported values.

**The honest external number is 0.882.** Discrimination survives; the effect size does not survive intact — the top-decile odds ratio falls from 297 to between 15 and 41 depending on whose label you trust.

### 3.1 The central negative: calibration does not survive a change of method

| | Overall ECE | ECE, non-trivial loci |
|---|---|---|
| minimap2 label (same method as training) | 0.003 | **0.026** |
| minigraph-cactus label (independent method) | 0.023 | **0.343** |

Against an independently produced alignment of the same assembly, loci predicted at 0.83 are hard 24% of the time and loci predicted at 0.92 are hard 41% of the time. **The ranking transfers across alignment methods; the probability does not.**

This is the same structural lesson Prototype 2 found for ensembles — now demonstrated for an a-priori model. And note what overall ECE does here: 0.023 looks excellent while the restricted figure is 0.343, a **~15× concealment**. The programme's rule that overall ECE must never be reported alone is vindicated on real data.

### 3.2 Read length binds — confirmed prospectively

The span route out-predicts the assignment route against real outcomes on both labels independently (asm_hard 0.970 vs 0.928; cactus 0.910 vs 0.850 — I reproduced all four). Prototype 1's corrected conclusion holds against real assembly data.

### 3.3 A hypothesis that partly failed — and the correction

The track was designed around the expectation that a real assembly would show **more** callset instability than identical reference sequence. **For SNVs it does not; for small indels it does, in the two least-repetitive classes.** The direction depends on variant type, and stating it as a single conclusion would be wrong.

| Class | SNV real | SNV in P2 | Small indel real | Small indel in P2 |
|---|---|---|---|---|
| Easy control | 21.9% (n=20,791) *decrease* | 22.9% | 24.0% [22.9–25.1] **increase** | 20.9% |
| Hard curated | 29.4% (n=26,057) *decrease* | 32.7% | 27.6% [26.6–28.7] **increase** | 24.8% |
| Segdup extreme | 30.9% (n=11,568) *decrease* | 42.3% | 31.8% [29.9–33.7] decrease | 36.1% |
| VNTR extreme | 69.8% (n=20,546) *decrease* | 72.8% | 64.1% [62.8–65.5] decrease | 65.6% |

All eight comparisons have non-overlapping Wilson 95% intervals against the Prototype 2 point estimate. SNV instability falls in every class; small-indel instability **rises by 3.1 and 2.8 points** at easy control and hard curated respectively, and falls in the two repeat-rich classes.

The plausible reading is that a real assembly does contribute indel-level representation noise — plausibly residual consensus error in homopolymers and short tandem repeats, exactly the systematic error class the taxonomy flags — but that this is swamped in repeat-rich loci by the change of reference. The comparison changes reference *and* query together (Prototype 2 aligned to GRCh38, with its own collapsed and falsely-duplicated regions; this aligns to CHM13), and consistent with that the largest SNV drop is at segdup extremes. The confound cannot be separated with this design.

**The honest summary: a real assembly does not destabilise SNV calling relative to identical reference sequence, and does modestly destabilise small-indel calling where the locus is not already repeat-dominated.**

### 3.4 A named prediction that failed, for a good reason

*PCDH11X* was Prototype 1's highest-risk non-chrY locus (calibrated risk 0.921). It resolves **perfectly** (MAPQ 60, s2/s1 = 0.001) — because its risk-driving paralog *PCDH11Y* is absent from this female genome. A mechanistically explained miss, and an argument that risk scores must be conditioned on karyotype.

Contig fragmentation was also **not** the mechanism: 0 of 3,385 loci unplaced, 2 of 140 extractions split across contigs, 0 absent. This near-T2T assembly fails by sequence content, not by drafting.

---

## 4. Reference-free prediction: you can know before you align

Can you predict where alignment will be unreliable **without consulting a reference**? Yes — and with the right signal, for essentially nothing.

| Signal | AUC (held-out chromosomes) | Cost (× one alignment run) |
|---|---|---|
| **Exact 21-mer multiplicity (assembly-derived)** | **0.991** [0.990–0.992] | 2.14× |
| Shipped HPRC annotation (segdup + cenSat + contig) | 0.971 [0.970–0.973] | **0.004×** |
| Haplotype concordance | 0.897 [0.893–0.901] | 0.95× |
| *Baseline:* segdup annotation alone | 0.570 [0.567–0.574] | 0.004× (same source) |
| *Baseline:* Prototype 1 projected genome-wide | 0.470 | not measured |

Costs are measured wall time against a 542.3 s anchor for one default minimap2 run on the same input (full 21-feature reference-free predictor 3.10×; fitting the model on top of precomputed features is a further 0.37×).

Evaluated on **chromosome-level** held-out splits (n=280,513 test bins, 10,663 positive) — not random interval splits, which would leak through spatial correlation.

Three results matter here. **One signal does nearly all the work**: a 2-feature k-mer model equals the 21-feature model on AUC and beats it on PR-AUC (0.820 vs 0.711); no signal group is worth more than 0.011 AUC on top of the others. **The cheapest tier is where the value is** — annotation HPRC already ships reaches 0.971 for **0.004×** an alignment run, i.e. ~600× cheaper than computing k-mer multiplicity (2.14×) for 0.020 less AUC, so a consumer needs to build nothing. And **haplotype concordance, which I expected to be the strongest reference-free signal, ranks third** at 0.95×.

Note what this does to the practical recommendation: the top-ranked signal by AUC costs **more than twice** a full alignment run, so it is not free triage — if you are willing to spend 2.14× you could simply align twice. The deployable result is the annotation tier, not the k-mer tier.

Prototype 1's genome-wide AUC of 0.470 is a **scope** finding, not a quality one: RefSeq-Select gene bodies cover 37.2% of the assembly and contain only 25 positives among 105,203 genic test bins. Restricted to genic bins it reaches 0.972, but with n=25 the interval is 0.911–0.997 and the comparison is weak. A gene-indexed score cannot be evaluated genome-wide.

---

## 5. A contradiction between tracks, examined rather than smoothed

Two tracks reached opposite conclusions on ensemble exchangeability, and this needs to be stated openly.

**Prototype 2 and the clinical track** support the rule: agreement within an exchangeable family is calibrated; across non-exchangeable tools it degrades badly (AUC 0.414 for show-diff).

**The support track found the reverse.** At matched 3-member size, the *cross-tool* ensemble (minimap2 + winnowmap + cactus) reached mean AUC 0.906 while the *within-minimap2* family reached only 0.639 — both well calibrated (max ECE 0.011).

Examining the delivered per-ensemble results resolves much of this:

| Family | Members | Mean AUC | Distinct score values |
|---|---|---|---|
| Within minimap2 | 3 | 0.639 [0.551–0.702] | **2** |
| Within minimap2 | 4 | 0.896 [0.749–0.993] | 4 |
| Cross-tool | 3 | 0.906 [0.821–0.960] | **2** |
| Cross-tool | 4 | 0.941 [0.854–0.983] | 4 |

Two things follow. First, a 3-member ensemble has only 2 voting members, so its score is **degenerate** — binary — and AUC is structurally capped; at 4 members the gap narrows from 0.267 to 0.045. Second, and more importantly, **the two tracks measure different outcomes**: Prototype 2 asked whether a held-out setting *reports the same variant*, while the support track asked whether a held-out member *places a window correctly*. Parameter variants of one aligner agree with each other even when all are wrong — which is exactly why they look good on variant reproduction and bad on placement correctness.

The reconciled statement: **agreement within a parameter family measures reproducibility, not correctness.** For detecting genuine placement error, tool diversity is an asset; for predicting whether a call will survive reprocessing, family agreement is the right instrument. Neither track is wrong; the earlier claim was over-generalised, and this experiment narrows it.

---

## 6. Method findings that will save someone else time

- **minimap2's presets govern segmentation, not alignability.** asm5 → asm20 changes median block length **5.11×** (4,690 → 23,962 bp) but union reference coverage by only **0.48 points** (96.26% → 96.83%). The anticipated asm5 truncation penalty at population divergence did not materialise at genome scale.
- **s2/s1 does not transfer between alignment geometries.** minimap2 emits s2 per *chain*, so with whole-contig queries the median per-record ratio saturates at 1.000 (n=8,701) and carries no per-locus information. Re-running with 10 kb windows as queries recovers it: median 0.0061, 9.38% of windows > 0.5. **The two geometries differ 164× in median ambiguity.** Prototype 1's signal was real but geometry-dependent.
- **A more permissive parameter is not monotonically more permissive.** Widening chaining bandwidth (`-r 100000,1000000`) *lost* 120 Mb of union coverage relative to the asm10 default.
- **Two sweep settings were no-ops.** `-x asm10 -z 200,100` is byte-identical to `-x asm10`, and `-x asm5 -k 19 -w 19` to `-x asm5` — the presets already set those values. Effective design: 8 settings, not 9.
- **No tool is an oracle.** The two externally produced tools agree with each other at κ=0.698 — no better than either agrees with our minimap2 consensus (0.646, 0.608). Cross-family disagreement (MUMmer4, κ=0.379–0.555) exceeds cross-implementation disagreement.
- **Coverage alone is insufficient, demonstrably.** 8,007 windows pass a coverage-only CONFIDENT rule while an external tool calls them FAILED; adding ambiguity and stability axes reclassifies 96.65% of them.

### 6.1 Self-caught errors

The tracks caught and corrected several of their own errors, each of which would have produced publishable-looking wrong numbers. Hard 100 kb bucketing of projected coordinates inflated UNCLEAR to 32.63% versus the correct 8.10%. Linear interpolation of reference position across PAF records gave a median 37 kb error and a **fabricated** minimap2/winnowmap disagreement (0.781 versus 0.975 with exact CIGAR walking). A pre-registered threshold justification was wrong even though the threshold behaved well — minimap2's documented secondary ratio default is 0.8, not 0.5, and measured MAPQ declines smoothly with s2/s1 with no discontinuity.

Most significant: **the support track's primary outcome does not survive a change of alignment mode.** Re-deriving it under Prototype 1's exact flag set (`-c -N50 -p0.05 --secondary=yes`) drops k-mer-only AUC from 0.979 to 0.678 and inflates the base rate from 3.36% to 18.97%. A controlled experiment ruled out query length as the cause, and no sufficient cause was isolated — reported as an open discrepancy rather than resolved by assertion. The track's conclusions rest on the second outcome, which is independent of s2/s1 and unaffected.

---

## 7. What this changes

1. **~14% of the reference is not confidently alignable** from a high-quality assembly of a healthy individual, and more than half of the hard failure cannot be attributed between biology and method.
2. **UNCLEAR and FAILED are distinct regimes** — paralog ambiguity versus satellite — requiring different remedies.
3. **The a-priori score is a usable ranking and not yet a usable probability.** AUC 0.882 against an independent label is a real result; restricted ECE 0.343 against that label means the number must not be reported as a probability across methods.
4. **Reference-free prediction is viable, and the cheap tier is the useful one.** AUC 0.971 from annotation that ships with the assembly, at 0.004× an alignment run. The best-discriminating signal (21-mer multiplicity, AUC 0.991) costs 2.14× — more than aligning twice — so it is not viable as triage; the annotation tier is what makes SupportGate cheap.
5. **Exchangeability is outcome-dependent**, not a property of the tool family alone.

### Limitations

One sample, one assembler — nothing here separates properties of this assembly from properties of the HPRC pipeline, and n=1 gives no population variance. The placement labels measure *contested placement*, not demonstrated error; no orthogonal truth set says these loci are wrong. NA19240 is female, so 17 chrY panel genes including the named ampliconic set were dropped by name rather than reported as passing. The trichotomy thresholds are descriptive, not validated. And the deepest limitation persists: **there is still no per-locus ground truth for assembly correctness** — that requires orthogonal experimental validation, and it remains Phase 1 of the roadmap.
