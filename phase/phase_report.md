# Phase indeterminacy in human satellite arrays: measured, named correctly, and honestly bounded

*T2T-CHM13v2.0 and NA19240 (HPRC release 2, both haplotypes) · 10 cenSat families · self-comparison only, no aligner except where stated*
*2026-07-29 · all intervals bootstrap or Wilson 95%*

---

## Summary

The previous phase found that in one alpha-satellite array, apparent sequence divergence between
megabase-separated copies was largely a **reading-frame offset** rather than real divergence:
identity 0.26 at an exact multiple of the repeat unit, rising to 0.97 after a sub-unit shift. The
open question was whether that generalises across satellite families, and whether a phase
parameter therefore belongs in how these loci are represented.

Four answers, three of them negative, and the negatives are the useful part.

**1. It does not generalise.** Of 10 satellite families (98 screened N-free intervals,
2,203 primary probe pairs), exactly one — alpha-satellite HOR — meets the pre-registered
rule — **both** excess ≥ 0.15 over a composition-matched null **and** rescued identity ≥ 0.70 —
median excess **0.6345** (CI [0.3330, 0.6925]),
rescued identity 0.9305. HSat3, HSat2, monomeric alpha-satellite, bSat and gSat do not
operate. The non-satellite control behaves exactly as pre-registered — excess **0.0000**
[−0.0015, +0.0020] — which is what licenses the rest.

**2. The family label is the wrong variable.** A single binary structural fact — does the
shift-identity profile resolve a **multi-monomer** repeat unit (period ≥ 500 bp)? — explains
interval-level excess better than the 10-level family label, with one tenth the parameters:
R² **0.824** (AIC -181.2) versus 0.481 (AIC -57.2). The rule cuts *through*
families: the 17 qualifying intervals span 5 different families, and HOR's own 4 single-monomer
intervals behave like monomeric alpha-satellite while bSat's long-unit intervals behave like HOR.

**3. It is not drift.** Ten of eleven families show no accumulation with separation — their
confidence intervals on the rate contain zero, including the phase-operating family itself
(HOR -139.5 bp/Mb, CI [-680.9, 389.6]). **One family is an exception and is reported as
such:** HSat1B's family-level CI *excludes* zero (822.8 bp/Mb, CI [23.5, 1244.7]) — but on
n = 3 intervals, **0 of 3 individually significant**, so the family-level interval is driven by
between-interval spread rather than by demonstrated within-array accumulation, and HSat1B does not
pass the rescue rule in the first place. HSat1B aside, "drift" implies a cumulative process and
there is none. The correct name is **phase indeterminacy**.

**4. It buys nothing operationally.** Null on all three pre-registered adoption criteria, and
**zero of 8,781 clinically reported genes** overlap a phase-operating family (Wilson 95%
[0, 0.000437]).

![Phase synthesis]({{artifact:e76b2ce4-d965-4698-bebb-cc1c342ee3cc}})

---

## 1. What is measured, and the three traps that had to be closed first

For two copies of a repeat array separated by distance *d*, place the second probe at an **exact
multiple of the repeat unit** and measure base identity. Then search shifts across ±one unit and
take the best. If identity is low at the exact multiple and high after a sub-unit shift, the
copies are near-identical but out of register.

Three traps make the naive version of this untrustworthy, and each had to be closed.

**Trap 1 — the search is a best-of-N and its power scales with the period.** The search width is
±one repeat unit, and unit lengths span three orders of magnitude across families: 2,034 bp for
alpha-satellite HOR, 5 bp for HSat3. An 11-shift search on HSat3 rescues almost anything. **Every
family-level number here is therefore an excess over a matched null** that applies the identical
search to composition-matched, order-destroyed sequence, plus a second null that compares against a
different interval of the same family. Where the conclusion depends on the null, that is reported.

**Trap 2 — period misspecification manufactures drift.** This one produced a false positive that
was caught and traced. Stepping by an integer number of bases when the true period is non-integer
leaves a residual that accumulates linearly and looks exactly like directed drift. On chr18 the
apparent rate was **967.5 bp/Mb (p = 0.0050)** at the nearest integer period; refining the period
to **2035.077 bp** (CI [2034.415, 2035.555], 24 anchors) collapsed it to 45 bp/Mb. Across
10 long-period arrays the median apparent rate falls from 542.5 bp/Mb [328.8, 2145.0] to
27.5 bp/Mb [12.5, 130.0] (Wilcoxon p = 0.00195). The correction is a **median 1.13 bp**
change in the assumed period. A survey that rounds its periods will report drift that is not there.

**Trap 3 — model-filled reference sequence.** CHM13's rDNA arrays were modelled rather than
assembled, and consecutive units there are bit-for-bit identical, which would manufacture perfect
phase rescue. I verified the screen on all five annotated rDNA arrays myself: each reaches identity
**exactly 1.000000** at its documented unit (chr13 46,970 / chr14 44,272 / chr15 42,527 /
chr21 44,787 / chr22 43,376 bp), against a maximum of 0.1711-scale values in real satellite —
so detection is 5/5 with 0/7 false positives on real arrays. Note the two tracks reported different
sensitivities for their screen variants (5/5 versus 0.25); the 5/5 figure is the one I reproduced
independently and is what the exclusions rest on. A third failure mode was also found: 1 Mb tiles
dilute a localised model-filled run below any fixed threshold and miss 3 of 5 arrays — tile size,
not threshold, is what breaks the screen.

---

## 2. What register drift looks like

![Teaching panel]({{artifact:66c4f499-9a75-4198-8de6-bfa82121ee15}})

The same two sequences, plotted as extracted and after the phase shift. Nothing about the sequence
changes between the panels; only the frame does.

![Phase surface]({{artifact:a90207d8-b369-4e3e-9d4e-d1d07d91a433}})

This is the figure that adjudicates the hypothesis. Identity as a joint function of separation and
phase shift: for alpha-satellite HOR there are bright bands at **arbitrary** phases and the line at
shift 0 — the exact unit multiple — is dark at every separation. Crucially the bands do **not tilt**.
A tilted ridge would be cumulative drift; horizontal-but-scattered bands are indeterminacy. For
monomeric alpha-satellite there are no bands at any phase.

---

## 3. Mechanism: local steps are quantised, the global frame is not

Two tracks appeared to disagree here, and resolving it properly is the most interesting part of
this phase. One measured that register **increments** between adjacent copies fall on the monomer
lattice — fraction on-lattice **1.0000** [1.0000, 1.0000] against a shuffled null of 0.1859,
n = 8 informative intervals / 388 increments, Rayleigh uniformity rejected in all 8. The other
measured that the **marginal** distribution of per-unit phase is statistically indistinguishable
from uniform over the unit: sd(observed)/sd(uniform) = 0.9652 [0.8768, 1.032] for HOR,
CI containing 1.0.

Both are true, and one model produces both: a **whole-monomer random walk of the register on a
circle**. Local steps are quantised to the monomer; after enough steps the wrapped position is
uniform. I confirmed this reproduces both observations (SIMULATED, 200 replicates: on-lattice
fraction 1.000 and sd ratio 0.949, against measured 1.0000 and 0.9652).

The walk may not be a plain unbiased random walk either, though this is the weakest claim in the
phase and is stated as such. The **pooled** detrended mean-squared-displacement exponent for HOR is
1.2124 (95% bootstrap CI 1.1127 to 1.2801), excluding both 1.0 (unbiased walk) and 2.0 (directed
drift). **Per-interval support is much thinner than that interval suggests:** of 12 HOR intervals
only **3** have a genuine bootstrap CI — the other 9 have a single detrended run, giving a
zero-width or undefined interval that must not be counted as evidence. Of those 3, all exclude 2.0
but only 1 also excludes 1.0. So "intermediate rather than unbiased" rests on the pooled estimate
and one interval, and needs more arrays before it is safe to lean on. Directed drift is the
better-supported exclusion — and the register is **piecewise constant**, changing at
0.0561 per HOR unit, roughly one change every 18 units.

What this excludes: **directed drift** (no accumulation, net rate −0.000 monomers per unit);
**higher-order-unit indels** as the dominant step, since increments concentrate at monomer rather
than HOR multiples (0.5742 [0.3469, 0.9429]); and **discrete founder-phase classes**, which the
track rejected on its own model-selection test after finding the mixture BIC was hitting its
component ceiling.

**And it corrects my own conclusion.** From seven probe pairs I concluded the register was
*arbitrary*, because the shifts looked scattered in sign and magnitude. That was an **aliasing
artefact of the bounded search**: wrapped values scatter even when the underlying walk is
structured. Integrated local drift predicts the wrapped shift at **11.32×** the matched null in
HOR. Structured, not arbitrary — and the correction came from the track, not from me.

---

## 4. The boundary, family by family

![Family gallery]({{artifact:fb3ed3d7-6c33-4023-a5f5-f95a601f821c}})

| family | intervals | pairs | unit (bp) | excess over matched null | rescued identity | verdict |
|---|---|---|---|---|---|---|
| hor | 12 | 269 | 1,364 | 0.6345 [0.3330, 0.6925] | 0.9305 | **operates** |
| hsat1B | 3 | 65 | 2,419 | 0.4660 [0.0085, 0.6080] | 0.8305 | no |
| censat | 12 | 253 | 64 | 0.2590 [0.1170, 0.4860] | 0.5395 | partial |
| hsat1A | 11 | 260 | 42 | 0.1810 [0.1470, 0.2035] | 0.5435 | partial |
| hsat3 | 12 | 274 | 5 | 0.1382 [0.1072, 0.1775] | 0.4730 | no |
| dhor | 4 | 89 | 171 | 0.1325 [0.1060, 0.1520] | 0.4350 | no |
| hsat2 | 6 | 136 | 49 | 0.0585 [0.0485, 0.3375] | 0.3672 | no |
| mon | 12 | 255 | 171 | 0.0365 [0.0230, 0.0645] | 0.3320 | no |
| bsat | 12 | 280 | 68 | 0.0250 [0.0125, 0.0942] | 0.3027 | no |
| gsat | 2 | 46 | 187 | 0.0248 [0.0100, 0.0717] | 0.3085 | no |
| ct *(control)* | 12 | 276 | 4 | 0.0000 [-0.0015, 0.0020] | 0.2730 | no |

![Boundary]({{artifact:0ca755ec-934c-4c37-abfd-697b87ec0d19}})

**What predicts membership is unit conservation — not the family, and not the period length.**
Identity at the repeat period correlates with excess at Spearman ρ = **0.763**, *strengthening* to
**0.852** when every family is searched over the same ±25 bp. Period length does the opposite:
ρ falls from 0.52 to 0.263 under the same control, so reporting period length as the
explanation would have been reporting the search-width confound. That matched-width control is the
difference between a real boundary and an artefact of the statistic.

**Two corrections to my own pilot, both from the tracks.** My bSat result (+0.420, which I called
the second-strongest family) was a **period-measurement error**: I took the global argmax of the
shift-identity profile at 1,973 bp, but bSat's fundamental period is 68 bp with 137/205/273 bp
harmonics. I verified it — identity 0.4847 at 68 bp versus 0.4912 at 1,973 bp, close enough that
argmax picked the alias. Properly measured, bSat's family median is 0.0250
[0.0125, 0.0942]. And **the family ranking below HOR is not a result**: only
1 of 10 adjacent gaps excludes zero and full rank-order stability under resampling is
0.0463. HOR is top in 84.1% of resamples; everything below it is unresolved here.

**It replicates in a real assembly.** NA19240, both haplotypes, its own annotation:
199 intervals, 47,848 probe pairs, per-family excess correlating ρ = 0.973 (maternal)
and 0.964 (paternal) with CHM13, 9 of 11 verdicts concordant, and the multi-monomer split holding
at p = 2.2e-12.

![Phase as an angle]({{artifact:7d6afe05-7354-474f-b2d0-f780d089e7f6}})

---

## 5. Does phase-awareness buy anything? No, on all three criteria

Pre-registered before measurement, with a null stated up front as the likely outcome. It is a null.

**Breakpoint disagreements between aligner settings are not phase-locked.** Across
87,437 paired disagreements from 282 alignments over 47 loci (42,595 of at least one
period), the excess fraction at repeat-unit multiples over the analytic chance rate is ≤ **+0.0133**
in every family, against a pre-registered bar of +0.05. The one apparent positive was a
discretisation artefact — comparing a 1-in-5 residue rate against a 1-in-8 rate manufactures an
excess where none exists.

**A phase-aware coordinate is not more reproducible.** Across settings no family's CI excludes
zero (HOR -0.0004); across haplotypes only HOR is positive at
+0.0296 [+0.0003, +0.0503] — an order of magnitude below the bar.

**A phase-structured encoding is not more compact.** It loses to generic 2-bit + xz on
**0 of 64** sequences (Wilson 95% [0, 0.0566]), median
2.611× larger. It does beat *uncompressed* 2-bit on 41/64, so it captures real
structure — a general-purpose compressor simply captures more.

**The granularity result is why.** One phase per array is insufficient: per-base mismatch to the
consensus unit falls from **0.6726** under a single array-wide phase — against
0.75 for unrelated sequence — to **0.1648** only with a *per-unit* phase
(reduction 0.5078 [0.4614, 0.5555], n = 12). A parameter stored once per
repeat unit is not a compact representation; it *is* the sequence. This follows directly from the
random-walk mechanism: a walk has no single offset to store.

**Cost was never the constraint.** Every phase operation costs 0.0001–0.0152 alignment-run units,
well inside the pre-registered 0.1× gate. The proposal fails on effect size, which is the cleaner
way to fail.

![Clinical intersection]({{artifact:4b76c79c-77c2-4859-aa78-94c888a6740d}})

**Clinical reach is zero.** Of 8,781 clinically reported genes, **none** overlap a phase-operating
family (Wilson 95% [0, 0.000437]); only 9 of 19,369 genes in CHM13 coordinates overlap *any* cenSat
family. Phase-awareness would change the reporting of no clinically reported variant currently in
scope. That is the honest headline of this section and it is not buried.

---

## 6. Novelty, positioned against what was already known

This is where the phase needs to be most careful, because the headline is *less* novel than it
looked. The literature search settled it: **HORmon defines a higher-order repeat as a "canonical
(cyclic) order of monomers"** — cyclic, and therefore defined only up to rotation. The existence of
an arbitrary phase between distant copies is *already implicit in the standard definition*, and
StringDecomposer breaks monomer-assignment ties arbitrarily. So "distant copies sit at different
register" is **confirms-known**, not a discovery, and the honest framing is that we quantified a
formal property the field already encodes rather than finding a new phenomenon.

Against that baseline, of six assessed findings: **1 confirms known**, **1 extends known**
(register increments as whole-monomer steps quantifies what the unequal-crossing-over literature
predicts qualitatively), **3 candidate-new**, and **1 rejected by our own test**:

- **The walk is neither drift nor an unbiased random walk** — MSD exponent strictly intermediate
  (HOR 1.2124 (95% bootstrap CI 1.1127 to 1.2801), excluding both 1.0 and 2.0). Estimator validated on
  SIMULATED controls recovering 0.957 for a walk and 2.000 for drift.
- **Apparent directed drift in satellite arrays can be pure arithmetic** — stepping by an integer
  when the period is non-integer produces MSD α → 2. Detrending took monomeric alpha-satellite from
  α = 2.000 to 0.995 with increments confined to two adjacent integers.
- **Phase rescue is graded and tracks whether a long, well-defined higher-order unit exists**, not
  found as a quantitative cross-family comparison in the retrieved literature.
- **Rejected:** discrete founder-phase classes. The mixture model's selected component count kept
  rising as the ceiling was raised — the signature of a continuum, not clusters. Reported as
  rejected rather than quietly dropped.

## 7. Limitations

Two genomes, and NA19240 is female so CHM13's chrY arrays cannot be replicated. Every family-level
number is an excess over a null, and the choice of null matters: HSat3 retains only 49% of its
apparent excess against a cross-copy null rather than a shuffle null, which is why it is called
non-operating despite a nominally non-zero shuffle-null excess. The multi-monomer threshold of
500 bp was **chosen by eye and is reported as exploratory**, not validated. Register is not
recoverable at all in HSat1A or HSat3 (1.31× and 0.94× the matched null) — for those families
a phase parameter would be a fabricated number, and none is emitted. The prior phase's headline
rescued identity of 0.9669 is **array-specific**: pooled over HOR arrays it is 0.9305 and
pooled over all families 0.5671 [0.5554, 0.5787], so the distribution supersedes the single
number. One track's pre-registered prominence formula was degenerate for short periods, returning
NaN for 47 of 157 intervals; it is reported as a specification defect rather than silently patched.

## 8. What I would do next — and what I would not

**Not** build a phase-aware representation. The operational case is closed: null on all three
criteria, zero clinical reach, and a mechanism that requires storing a parameter per repeat unit.

**Worth doing:** the phase statistic is a good *artefact detector*. Identity of exactly 1.000000 at
a large period found all five model-filled rDNA arrays with no false positives on real satellite,
and that screen is cheap (0.0086× one alignment run). Any survey computing statistics over
reference satellite should run it first — the programme's own pilot region was 94.66% model-filled
and two intuitive screens missed it entirely.

The deeper lesson is methodological, and it generalises past satellite DNA. Three separate
false positives in this phase came from the same root cause: **a bounded search, a rounded period,
and a discretisation grid each manufactured structure that was not in the data.** An apparent
967.5 bp/Mb drift vanished on a 1.13 bp period correction; my own "arbitrary register"
conclusion was aliasing; the one positive breakpoint result was a residue-rate mismatch. Each
survived an initial plausibility check and each was caught only by a matched control. In repetitive
sequence the null model is not a formality — it is the measurement.

---

*Data: T2T-CHM13v2.0 (UCSC hs1) with cenSat v2.1 annotation; NA19240 HPRC release 2 v1.0.1, both
haplotypes. Dot plots use the exact-k-mer implementation from `long_read_visualization`, unmodified.
All rDNA and model-filled sequence excluded from every measurement and reported separately.*
