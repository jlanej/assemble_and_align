# Methods: classifying assembly-to-reference alignment into CONFIDENT, UNCLEAR and FAILED

**Scope of this document.** This is the operational specification of the three-class
alignment-reliability classification used in the NA19240 → T2T-CHM13v2.0 experiment. It is
written so that (a) a reader can reimplement the classification exactly, and (b) a sceptical
reviewer can attack it on the merits rather than having to guess what was done. Every threshold
is given with its numeric value and its status: **DESCRIPTIVE** (chosen a priori from the
meaning of the quantity, never tuned against an outcome) or **VALIDATED** (assessed against
held-out or external labels). As of this document, **no threshold in the classification is
VALIDATED**. That is a limitation, and it is stated here rather than in a footnote.

Implementation corrections discovered after the run — including one that changed a headline
number by a factor of four — are integrated into the running text at the point where they bear
on the method, not appended as errata. They are marked **[CORRECTION n]** and correspond to the
numbered post-hoc addendum of the pre-registration.

---

## 1. What is being classified, and in what geometry

**Substrate.** NA19240 (Yoruban, 1000 Genomes/HPRC), HPRC release 2 assembly v1.0.1, **both
haplotypes**, aligned with minimap2 2.31 to T2T-CHM13v2.0. NA19240 is female; chrY is absent
from the assembly and no chrY statement is made anywhere in this work.

**Unit of analysis.** Fixed-width **10 kb windows on the CHM13 reference**, n = 305,492 windows
spanning chr1–chr22 and chrX (23 sequences; 3,054.92 Mb of windowed reference). Windows are
fixed and non-overlapping. This is a deliberate design choice: if the units were the aligner's
own alignment blocks, the aligner would be defining the objects on which it is then scored, and
a tool that emitted one enormous block would score as trivially coherent. Fixed windows break
that circularity at the cost of splitting some real alignment boundaries mid-window.

**Two distinct alignment geometries are used, and confusing them is the single largest error we
made.** They are:

| geometry | query | what one minimap2 record means | used for |
|---|---|---|---|
| **whole-contig** | each assembly contig, entire | one chain covering up to tens of Mb | coverage, block structure, colinearity, stability (axes 1 and 3) |
| **chunked / windowed** | each 10 kb CHM13 window, as its own query | one chain scoring *that locus* | ambiguity (axis 2) only |

**[CORRECTION 1] `s2/s1` is not a per-locus signal in the whole-contig geometry.** minimap2
emits one `s2:i:` tag per *query chain*. Measured on our own run: 65 query contigs carry a mean
of 52.4 distinct `s2` values (max 783) across a mean of 165 alignment blocks each (max 2,945) —
so one `s2` value is shared by roughly three alignment blocks and the same value recurs at
reference loci that may be tens of Mb apart. The statistic is chain-scale, not locus-scale, and
in that geometry its median over primary records is **1.000 (n = 8,701)**: saturated and
therefore uninformative. Attributing it to a 10 kb window is a category error. We therefore ran
a **second alignment**, using the 305,492 CHM13 windows themselves as queries against the
assembly with `-N 50 -p 0.1`, so that each record's `s1`/`s2` are that window's own primary and
best-secondary chain scores. Median per-window ratio in this geometry is **0.0061
(n = 305,426)**, with 9.38% of windows above 0.5. **The two geometries differ 164-fold in median
ambiguity.** Only the chunked value (`s2s1_locus`) is used for the ambiguity axis, and the
whole-contig statistic is reported here solely so that nobody reintroduces it. Ratios > 1 occur
in 4.2% of windows (multiple primaries, each carrying its own `s1`) and are clipped to 1.

An earlier draft of this correction claimed that every block from a contig carries one *global*
`s2`. That overstated the problem — the true structure is ~52 values per contig, not one — and
the corrected measurement is what appears above.

---

## 2. The three axes

Design principle: prefer quantities **the aligner itself emits** over a composite score we
invent. The classification is built on three axes, each answering a different question about a
window.

### Axis 1 — Coverage: *is there a placement at all?*

Field: `aligned_frac`. Geometry: whole-contig.

    aligned_frac = |union of reference intervals of primary alignment blocks ∩ window| / 10,000

**[CORRECTION 2] Coverage must be an interval union, not a sum.** The first aggregator summed
the reference spans of overlapping primary blocks and produced `cov_bp` values exceeding 10,000
bp in a 10 kb window — an impossible coverage above 1.0. It was replaced with a unit-tested
interval-union computation. The discarded multiplicity is not thrown away: it is retained
separately as `cov_bp_sum` and `n_blocks`, and `n_blocks` goes on to do real work in the
coherence axis. Any implementation that sums block spans will inflate coverage in exactly the
segmental-duplication windows where the classification matters most.

Secondary (supplementary alignments and secondary records) are excluded from coverage; only
primary alignments count. A window covered *only* by secondary alignments is, by construction,
a window where the aligner declined to commit — that is a coverage failure, and it should be.

### Axis 2 — Ambiguity: *is the placement unique?*

Field: `s2s1_locus`. Geometry: **chunked only** (see [CORRECTION 1]).

    s2s1_locus = max over primary records overlapping the window of (s2 / s1), clipped to [0, 1]

`s1` is the chaining score of the primary chain, `s2` the chaining score of the best secondary
chain. `s2/s1 → 1` means a competing placement scores almost as well as the winner. Windows for
which minimap2 reports no `s2` are assigned `s2s1_locus = 0` — no competitor was found. This is
an assumption, not a measurement: absence of a reported secondary under `-N 50 -p 0.1` is strong
but not conclusive evidence that no near-equal competitor exists.

The `max` (rather than mean or median) over overlapping records is deliberate and conservative
in the direction of caution: one ambiguous placement in a window is enough to make the window's
interpretation ambiguous.

### Axis 3 — Coherence: *is the placement self-consistent?*

Two sub-parts, both whole-contig geometry.

*Colinearity.* All primary blocks in the window come from a **single** query sequence
(`n_qnames == 1`) and a **single** strand (`n_strands == 1`), and query offsets are monotone in
reference offsets — no inversion or shuffle inside the 10 kb window.

*Stability across a settings sweep.* The same window is aligned under multiple minimap2 settings
and we ask whether the placement is the same each time. `stable_frac` is the fraction of
settings that produced any alignment for the window in which the **modal** placement recurs,
where two placements agree if they share query sequence, share strand, and their projected query
positions fall within a tolerance TOL.

**[CORRECTION 3] Placement stability requires a tolerance, not a hard coordinate bucket — and
getting this wrong was the largest single error in the run.** The first implementation keyed
placement on the projected query coordinate bucketed to 100 kb. This produced
`stable_frac = 0.625` across a large euchromatic region of chr1 that **all eight settings
covered unanimously, on the same contig, within a 47 kb spread**: linear reference→query
interpolation across a long alignment block accumulates indel-induced error, and a small drift
flips a bucket boundary, so unanimous agreement was scored as disagreement. Replacing the hard
bucket with tolerance-based agreement (same query sequence, same strand, projected positions
within TOL) fixed it. **The hard-bucket bug inflated UNCLEAR from 8.10% to 32.63%** — a factor
of four. Both figures are recomputed on the corrected asm20 runs (see [CORRECTION 6]) so they
are directly comparable; the values first noticed were 8.3% / 31.5% on the mis-seeded runs.

TOL = **100 kb**, chosen as approximately twice the observed cross-setting projection spread.
**DESCRIPTIVE.** Section 6 shows what the classification does across TOL from 10 kb to 1 Mb, and
the answer is not reassuring for one of the three classes.

**The settings sweep.** Nine settings were run; **eight are independent**. `-x asm10 -z 200,100`
is byte-identical to `-x asm10` in its primary block set, verified by set equality — the preset
already sets `-z200,100`. Reporting nine would overstate the sweep's breadth, so all stability
denominators use 8. Separately, and counter-intuitively, `-r 100000,1000000` *reduced* union
reference coverage by 120 Mb relative to the default `-r`: widening the chaining bandwidth is
not monotonically permissive, and anyone assuming that a looser setting can only add alignment
should check. **[CORRECTION 7]**

**[CORRECTION 6] asm20 does not share seeding parameters with asm5/asm10, and a shared index
silently invalidated the first asm20 runs.** The sweep initially reused a single minimap2 index
built with `-x asm10` across all three presets, on the written assumption that asm5/10/20 all
use k=19 w=19. That assumption is **false**, verified by reading the resolved parameters back
out of minimap2 itself: asm5 k=19 **w=19**, asm10 k=19 **w=19**, asm20 k=19 **w=10**. A prebuilt
`.mmi` silently overrides command-line `-k`/`-w` with no warning, so the first `asm20` and
`asm20_z10` runs were executed with asm10 seeding and were not the preset they were labelled as.
asm20 is precisely the arm a divergent-sample design says should matter most, so this mattered
in principle. **Measured effect: immaterial to every conclusion.** The asm5→asm20 median
block-length ratio moved 5.10× → 5.11×; the union-coverage change moved +0.57 → +0.48 percentage
points; the trichotomy moved CONFIDENT 0.8635 → 0.8643, UNCLEAR 0.0830 → 0.0810, FAILED
0.0535 → 0.0546, with **1,313 of 305,492 windows (0.43%) changing class**. All reported numbers,
tables and figures come from the corrected runs; the mis-seeded PAFs are retained for audit as
`paf/mm_asm20_w19bug.*.paf`. The general lesson — verify a tool's resolved parameters rather
than trusting your reading of its documentation — is why this document quotes measured
parameter values rather than preset names.

---

## 3. Class definitions

### FAILED — any one of four positive criteria

| id | field | criterion | threshold status |
|---|---|---|---|
| **F1** `no_placement` | `aligned_frac` | `< 0.10` | DESCRIPTIVE — symmetric complement of the 0.90 CONFIDENT cut |
| **F2** `contradictory` | `n_qnames`, `max_qsep`, per-block coverage | ≥ 2 primary alignments mapping to query loci separated by **> 1 Mb** or to **different query sequences**, each covering **≥ 20%** of the window | DESCRIPTIVE — the window is claimed *twice*, not merely split |
| **F3** `shattered` | `n_blocks`, `median_blocklen` | **≥ 5** distinct primary blocks with median block length **< 2 kb** | DESCRIPTIVE — a 10 kb window resolved into ≥5 sub-2-kb pieces is noise, not a placement |
| **F4** `presence_unstable` | `presence_disagree_frac` | window aligned in some settings and absent (`aligned_frac < 0.10`) in others, with disagreeing fraction **≥ 25%** of settings | DESCRIPTIVE |

F2's two-part structure matters. A window split into two adjacent blocks 3 kb apart on the same
contig is normal indel churn and is *not* F2. A window whose sequence is claimed by two contigs,
or by loci 40 Mb apart, with each claim covering a fifth of the window, is a genuine
contradiction: at most one can be right. The `max_qsep = inf` values in the table encode
"different query sequences", where separation is undefined rather than large.

F4 is a *method* failure by our accounting even where its ultimate cause is biological
divergence. If a window's very presence depends on which divergence preset you chose, no single
run's output can be trusted about it. This is the documented asm5 divergence-truncation mode.

### CONFIDENT — all four positive criteria

| id | field | criterion | threshold status |
|---|---|---|---|
| **C1** `coverage` | `aligned_frac` | `≥ 0.90` | DESCRIPTIVE — admits normal indel churn, excludes mostly-unaligned windows |
| **C2** `unambiguous` | `s2s1_locus` | `≤ 0.50` | DESCRIPTIVE — see [CORRECTION 5]; the *rationale* originally given was wrong |
| **C3** `colinear` | `n_qnames`, `n_strands`, monotonicity | single query sequence, single strand, monotone offsets | structural, no numeric cut |
| **C4** `stable` | `stable_frac` | `≥ 0.90` of settings that aligned the window share the modal placement within TOL = 100 kb | DESCRIPTIVE |

**[CORRECTION 5] The stated justification for the `s2/s1 ≤ 0.50` cut was wrong, though the cut
itself behaves well.** The pre-registration justified 0.50 as "minimap2's conventional
primary/secondary boundary" and "the value at which minimap2 begins to discount MAPQ". Both
claims were written from assumption rather than measurement, and the first is **false**:
minimap2's documented default secondary-to-primary reporting ratio (`-p`) is **0.8**, not 0.5.
The second claim does not survive measurement either. In the chunked geometry (one query = one
locus, n = 78,012 primary records carrying both scores), mean MAPQ declines **smoothly and
monotonically** with s2/s1 — 59.9 at ≤ 0.1, 53.4 at 0.5, 30.9 at 0.9, 1.6 at 1.0 — with **no
discontinuity at 0.5 or anywhere else**. There is no "discount point" to appeal to.

What *is* true, measured after the fact: the 0.50 cut does separate MAPQ sharply — 99.57% of
records at s2/s1 ≤ 0.50 carry MAPQ 60 (n = 70,023) versus 24.43% above it (n = 7,989). The
threshold is **kept at its pre-registered value of 0.50 and remains DESCRIPTIVE**. It was not
moved to fit that measurement, and this paragraph corrects the *rationale*, not the number. A
reviewer is entitled to ask whether 0.8 would have been the better cut; we did not test it,
because testing it on this data and then reporting the winner would be threshold tuning.

### UNCLEAR — the residual, and why that is a feature

UNCLEAR is **everything that is neither FAILED nor CONFIDENT**: a placement exists, but one
confidence condition is violated without any failure threshold being reached. Concretely,
partial coverage (0.10 ≤ `aligned_frac` < 0.90), a near-equal competitor
(`s2s1_locus` > 0.50), non-colinearity, or setting-dependent placement below F4's threshold.

UNCLEAR is a residual **deliberately**, so that CONFIDENT and FAILED each carry positive,
independently checkable criteria. This is what makes the downstream question — *is UNCLEAR just
milder FAILED, or a different regime?* — a real empirical test instead of a definitional
artefact. Had UNCLEAR been given its own positive criteria on the same axes, any answer would
have been baked in by construction. Because it was not, the finding that UNCLEAR is
**44.61% unique + 21.62% segmental-duplication sequence** while FAILED is **85.45% satellite**,
with a segdup odds ratio of **8.72 [7.94–9.57]** of being UNCLEAR rather than FAILED
(χ² = 20,829, 4 df, p < 1e-300, n = 41,449), is a measurement about the genome and not a
restatement of our definitions.

### Precedence

**FAILED is evaluated before CONFIDENT.** A window meeting both a FAILED criterion and all four
CONFIDENT criteria is FAILED. This is not hypothetical: it happens via F2 and F3, both of which
are compatible with `aligned_frac = 1.00`. The very first window of chr1 in the primary table is
such a case — `aligned_frac = 0.8899`, three blocks from three query contigs, F2 fires, and the
window is FAILED despite substantial coverage. A window claimed twice with full coverage is
worse understood, not better, than a window claimed once with partial coverage, and the
precedence rule encodes that. Verified in the released table: **zero** CONFIDENT windows satisfy
any FAILED criterion, and **all** CONFIDENT windows satisfy all four C criteria (n = 264,043).

### Resulting class fractions (maternal 8-setting primary arm, n = 305,492)

| class | windows | fraction | Wilson 95% | Mb |
|---|---|---|---|---|
| CONFIDENT | 264,043 | 86.43% | 86.31–86.55 | 2,640.4 |
| UNCLEAR | 24,760 | 8.10% | 8.01–8.20 | 247.6 |
| FAILED | 16,689 | 5.46% | 5.38–5.54 | 166.9 |

All proportion intervals in this work are **Wilson score intervals** at 95%. This is stated
explicitly because a previous phase of this programme was caught labelling a Clopper-Pearson
interval "Wilson"; the two differ, and the label must match the computation.

---

## 4. Biology versus method: the cause partition, and the bin that must not be redistributed

A window can lack alignment because the sequence is genuinely absent or extremely divergent in
NA19240 — real biology, correct aligner behaviour — or because the aligner could not place
sequence that is present. Separating these requires evidence **external to our own minimap2
run**. We use two independent external alignments produced by other groups: the HPRC-shipped
**minigraph-cactus** chains and the HPRC **winnowmap** BAMs.

| bin | rule | FAILED windows | fraction | Wilson 95% | Mb |
|---|---|---|---|---|---|
| **METHOD_FAILURE** | FAILED for us, but covered by cactus and/or winnowmap | 6,947 | 41.63% | 40.88–42.38 | 69.5 |
| **BIOLOGICAL_ABSENCE** | FAILED for us **and** no cactus coverage **and** no winnowmap coverage, in a context where those tools *can* see | 236 | 1.41% | 1.25–1.60 | 2.4 |
| **AMBIGUOUS_CAUSE** | external evidence split, out of scope, or inside a shared blind spot | 9,506 | 56.96% | 56.21–57.71 | 95.1 |

**[CORRECTION 4] Why AMBIGUOUS_CAUSE is the largest bin, and why it must never be
redistributed.** winnowmap and minigraph-cactus were both produced with asm5-class settings that
**do not traverse satellite**. In satellite and centromeric windows where both external tools
are blank, their silence is a **shared blind spot of the arbiters**, not independent evidence
that the sequence is absent. Two tools that cannot see a region agreeing that they see nothing
there is one piece of evidence about the tools and zero pieces of evidence about the genome.
Those windows are assigned AMBIGUOUS_CAUSE. This moves **9,506 of 16,689 FAILED windows
(56.96%) out of "biological absence" and into "cannot attribute"** — and it is the entire reason
only 1.41% of FAILED is called biological absence.

The temptation to redistribute AMBIGUOUS_CAUSE proportionally, or to assign it to biology on the
grounds that satellite "is probably just satellite", must be resisted. Doing so would convert
95.1 Mb of *acknowledged ignorance* into a fabricated finding, and would inflate
BIOLOGICAL_ABSENCE from 2.4 Mb to something like 56 Mb on the strength of an arbiter limitation.
**The fraction of FAILED that lands in AMBIGUOUS_CAUSE is a reported headline number, not a
rounding error.** A documented limitation is a result; a silently substituted proxy is
misconduct.

This also sets a ceiling on what the cause partition can ever claim with these arbiters. Closing
the AMBIGUOUS_CAUSE bin requires an arbiter that actually traverses satellite — a
satellite-capable aligner or a graph-based method run at appropriate divergence settings — not a
reanalysis of the same two external files.

**No tool is an oracle, including the arbiters.** Three tools agree on 96.67% of CONFIDENT
windows but only **2.48%** of UNCLEAR windows (n = 3,390). Crucially, the two *external* tools
agree with **each other** (Cohen κ = 0.698) no better than either agrees with our minimap2
consensus (κ = 0.646 vs winnowmap, κ = 0.608 vs cactus). The arbiters are used as evidence about
whether *someone* could place a window, never as ground truth about where it belongs.

---

## 5. What the criteria do, structurally

Marginal counts (parent-measured; reproduced exactly from the released table).

Of **16,689 FAILED** windows: F4 `presence_unstable` 9,783 (58.62%), F1 `no_placement` 8,959
(53.68%), F2 `contradictory` 3,075 (18.43%), F3 `shattered` 143 (0.86%). One criterion fires in
11,434 windows, two in 5,239, three in 16, four in none.

Of **24,760 UNCLEAR** windows, violated CONFIDENT criteria: C4 `stable` 14,764 (59.63%), C2
`unambiguous` 13,112 (52.96%), C1 `coverage` 953 (3.85%), C3 `colinear` 746 (3.01%). One
violation in 20,976, two in 2,835, three in 867, all four in 82.

**UNCLEAR is driven by ambiguity and instability, essentially never by missing coverage.** C1
fires in only 3.85% of UNCLEAR windows. This is a substantive result: the middle class is not
"partially aligned sequence". It is sequence that aligns fully but cannot be pinned to one
place, or cannot be pinned to the *same* place twice.

The structural anatomy — which criteria co-occur, how the mix varies by context and by
chromosome — is reported in `failure_anatomy.csv` (527 rows, every proportion with its n and a Wilson
95% interval) and summarised in the companion figure. Four structural facts belong in the methods
because they constrain how the criteria may be interpreted:

1. **F1 and F2 are logically mutually exclusive**, and are observed to be so: 0 of 16,689 FAILED
   windows fire both (feasible overlap range under the observed marginals: 0 to 3,075). F1
   requires `aligned_frac < 0.10`; F2 requires two blocks each covering ≥ 20%. They cannot both
   hold. The FAILED criteria are therefore not four noisy measurements of one latent severity —
   they include a hard partition between "nothing placed here" and "two things placed here".
2. **C2 and C4 are nearly maximally disjoint.** Their co-occurrence is 3,263 windows where
   independence predicts 7,818 (lift 0.42, Fisher OR 0.0042); given the marginals the
   arithmetic minimum overlap is 3,116, so the observed overlap sits **1.5% of the way** from
   maximal disjointness to maximal nesting. Ambiguity and instability are close to alternative
   routes into UNCLEAR, not two symptoms of one condition. Section 7 shows they behave
   differently under an independent test, which is the stronger form of the same claim.
3. **The criterion mix differs by sequence context, and far more strongly for UNCLEAR than for
   FAILED.** Cramér's V for the criterion-pattern × context table is **0.532** for UNCLEAR
   (χ² = 28,033, 44 df, n = 24,741) but only **0.123** for FAILED (χ² = 1,012, 24 df, n = 16,646).
   FAILED looks broadly similar wherever it occurs; UNCLEAR is really two populations wearing one
   label. In unique sequence, 98.17% of UNCLEAR windows violate C4 (stability) and only 1.34%
   violate C2 (n = 11,046); in segmental duplications the pattern inverts almost exactly — 96.88%
   violate C2 and 15.24% violate C4 (n = 5,354). Any downstream use of "UNCLEAR" as a single
   category should first ask which of these two it means.
4. **The criterion mix also differs between acrocentric and other chromosomes, conditional on
   having failed.** Acrocentrics are enriched for FAILED overall (14.00% [13.67–14.34],
   n = 41,093, versus 4.37% [4.29–4.46], n = 248,973; odds ratio 3.56), but the *kind* of failure
   differs too: F1-alone accounts for 34.44% of acrocentric FAILED versus 23.98% elsewhere, while
   F4-alone accounts for 18.39% versus 32.26% (χ² = 748, 6 df, p = 2.6e-158, n = 16,601). On the
   acrocentrics sequence more often cannot be placed at all; elsewhere it more often gets placed
   differently depending on the settings.

---

## 6. Sensitivity: what moves, what does not, and the asymmetry that matters

The stability tolerance TOL is the classification's most consequential free choice. We varied it
across five values spanning two orders of magnitude, holding everything else fixed.

| TOL | CONFIDENT | UNCLEAR | **FAILED** |
|---|---|---|---|
| 10 kb | 0.3707 | 0.5747 | **0.0546** |
| 50 kb | 0.7679 | 0.1775 | **0.0546** |
| **100 kb (used)** | **0.8643** | **0.0810** | **0.0546** |
| 500 kb | 0.9012 | 0.0442 | **0.0546** |
| 1 Mb | 0.9012 | 0.0441 | **0.0546** |

### This is the most important robustness statement in the classification, and it cuts both ways.

**The FAILED fraction is invariant at 0.0546 across every tolerance from 10 kb to 1 Mb — all
five rows are identical, not merely similar.** Two orders of magnitude of variation in the one
parameter a reviewer would most want to attack changes the failure fraction by nothing at all.
FAILED does not depend on this choice. That is a genuine robustness claim, and it is the reason
the 5.46% / 166.9 Mb figure can be quoted without hedging on TOL.

**The CONFIDENT/UNCLEAR boundary is fragile in exactly the same test: CONFIDENT moves 0.3707 →
0.9012, a factor of 2.43, and UNCLEAR moves 0.5747 → 0.0441, a factor of 13.** At TOL = 10 kb
most of the genome is UNCLEAR; at TOL = 500 kb almost none of it is. TOL ≥ 500 kb plateaus,
which is what one expects once the tolerance exceeds any plausible projection error, but the
plateau is reached only after the answer has already moved most of the way.

The honest reading is that these are two different kinds of statement. **"5.46% of the reference
fails" is a robust claim.** **"8.10% is unclear" is a claim conditional on TOL = 100 kb**, and
any downstream use of the UNCLEAR fraction as a quantity must carry that condition. The
invariance of FAILED is not a lucky accident: F1, F2 and F3 do not involve TOL at all, and F4
depends on presence/absence rather than on placement coordinates, so TOL enters the FAILED
definition nowhere. The observed invariance is a *verification that the implementation matches
the definition* — which is itself worth having, since the hard-bucket bug of [CORRECTION 3] was
precisely an implementation that did not.

Sweep breadth has a much smaller effect: 3 presets versus 8 settings moves CONFIDENT
0.8675 → 0.8643, UNCLEAR 0.0849 → 0.0810, FAILED 0.0476 → 0.0546. More settings find slightly
more instability, as expected, and the direction is the conservative one.

**A related negative result on segmentation.** minimap2's divergence presets govern
*segmentation*, not *alignability*: asm5 → asm20 changes median alignment block length **5.11×**
(4,690 → 23,962 bp) but changes union reference coverage by only **+0.48 percentage points**.
Choosing a more permissive preset does not meaningfully expand what can be aligned; it changes
how what is aligned is cut up. Any pipeline that reports "coverage improved with asm20" is
probably reporting a segmentation artefact.

---

## 7. Independent checks that were not used to build the classification

**Haplotype reproducibility.** The classification was run independently on the maternal and
paternal haplotypes of the *same individual* under the 3-preset arm. Because both haplotypes are
genuine human sequence of comparable quality, a window's class ought to reproduce; where it does
not, the class is measuring the specific assembly rather than the locus. Overall concordance
92.36%, Cohen κ = 0.670 (n = 305,492). By class: **CONFIDENT reproduces 97.47%** (n = 265,014),
**FAILED 74.08%** (n = 14,544), **UNCLEAR 50.46%** (n = 25,934) — a coin flip.

This is a stress test the classification partly fails, and it should be reported that way. But
the failure is not uniform, and the structure of it is informative: stratified by route into
UNCLEAR, reproducibility is **78.45% [77.72–79.15] for ambiguity-only (C2 violated, C4 satisfied,
n = 12,624)** versus **17.87% [17.16–18.61] for instability-only (C4 violated, C2 satisfied,
n = 10,608)**, with both violated intermediate at 48.78% [46.83–50.74] (n = 2,503). The effect
survives stratification by sequence context (Mantel–Haenszel OR for haplotype-discordance,
C4-involved versus C2-only, = 3.78). The "coin flip" is an average over two populations that
behave very differently: **ambiguity is a reproducible property of the reference locus;
instability under the settings sweep is substantially a property of the individual assembly.**
That distinction was not designed in — C2 and C4 are both simply CONFIDENT criteria — and it is
the strongest available evidence that the two are separate axes rather than one.

**External arbiters.** Reported in §4. Used to partition *cause*, never to define class.

**Degeneracy is not the same thing as difficulty, and the classification does not conflate them.**
The ambiguity axis and the class label are related but dissociable. Score-indistinguishable windows
(`s2s1_locus ≥ 0.99`) number 14,280 = 4.674% = 142.8 Mb, of which 10,248 are FAILED and 4,032
UNCLEAR. Zero are CONFIDENT — but that is **definitional, not a finding**: criterion C2 requires
`s2s1_locus ≤ 0.50`, and the observed CONFIDENT maximum is exactly 0.500. The informative quantity is
the *conditional* one, P(tied | not CONFIDENT), which is 34.45% genome-wide (n = 41,449) and varies
enormously by chromosome — from **6.94% [6.24–7.71] on chr8 (n = 4,599) to 67.15% [64.99–69.24] on
chr13 (n = 1,872)**, an odds ratio of 27.4 (χ² = 5,054, 22 df, p < 1e-300). chr17 and chr8 are among
the hardest chromosomes (33.8% and 31.4% not CONFIDENT) yet among the *least* degenerate; across the
23 chromosomes difficulty and degeneracy correlate only moderately (Spearman ρ = 0.738, p = 0.0001,
n = 23). A window can be hard because its placement is contested, or hard because its placement is
unstable, and these are different failures with different remedies.

**The acrocentric degeneracy is inter-chromosomal.** The five acrocentrics carry 10.87%
[10.57–11.17] tied windows (n = 41,093) versus 3.79% [3.72–3.87] on the metacentrics/submetacentrics
(n = 248,973) — odds ratio 3.09 [2.98–3.21], Woolf 95%. Among tied windows, the *primary* placement
lands on a contig anchored to a **different** chromosome in **27.50% [25.54–29.56]** of acrocentric
windows (n = 1,898) versus **1.07% [0.84–1.36]** elsewhere (n = 6,097) — odds ratio **35.2
[27.0–45.9]** — and **14 of 18 metacentrics have exactly zero**. The chromosome pairs involved are
acrocentric–acrocentric (chr22↔chr21 117 windows, chr14↔chr22 60, chr21↔chr14 55, chr13↔chr21 53).
This is degeneracy *between* chromosomes, not merely within a local repeat, and it is consistent with
the recombination and sequence exchange described for acrocentric short arms in the T2T literature.

Three caveats bound that last claim and are recorded because they are load-bearing. (i) The
contig→chromosome map is derived from the CONFIDENT windows of this same table — 27 anchored contigs,
minimum purity 0.9971, median 1.0000 — not from an external chromosome-alias file, so it is internal
evidence. (ii) 8,992 of the 16,689 FAILED windows have no anchored `top_qname` (predominantly F1
no-placement windows, which by definition have almost no alignment) and cannot be evaluated at all;
the FAILED denominator for this test is 7,697, and the excluded windows are plausibly the *most*
degenerate, so the estimate is conservative in an unquantified direction. (iii) minimap2's `s2` tag
carries **no coordinate**, so the location of the competing chain is not directly observed. What is
measured is where the *primary* lands; inferring that the competitor lies on the partner chromosome
is an interpretation, not a measurement. Establishing it directly requires retaining secondary
alignment coordinates, which this run did not do.

**What is deliberately not claimed.**
- No cut is validated against an external hardness label. All are DESCRIPTIVE. Where a validated
  statement is made, the arbiter is winnowmap or cactus — tools we did not compute and do not
  control.
- The trichotomy is a statement about **alignment reliability**, not about **assembly
  correctness**. A CONFIDENT window can contain an assembly error that happens to align cleanly;
  nothing here would detect that.
- One individual, one reference, one primary aligner. NA19240 is a single Yoruban genome; the
  fractions are not population estimates and the satellite-dominated failure profile may differ
  in an assembly with different centromeric resolution.
- Windows are fixed at 10 kb. A different window size would move all three fractions, and that
  axis was not swept.
- chrY is absent throughout.

---

## 8. Reimplementation checklist

1. Window CHM13v2.0 chr1–chr22, chrX into fixed 10 kb bins → 305,492 windows.
2. Align each assembly haplotype **whole-contig** to CHM13 under 8 independent minimap2 settings.
   Build a **separate index per preset** — do not reuse one `.mmi`; a prebuilt index overrides
   `-k`/`-w` silently, and asm20 is k=19 **w=10** while asm5/asm10 are k=19 w=19
   ([CORRECTION 6]).
3. Align the 305,492 windows **as queries** to the assembly with `-N 50 -p 0.1` for the ambiguity
   axis. Do not substitute whole-contig `s2/s1`; it is chain-scale and saturates at 1.000
   ([CORRECTION 1]).
4. Per window per setting, compute **interval-union** coverage of primary blocks — never a sum
   ([CORRECTION 2]) — plus `n_blocks`, `median_blocklen`, `n_qnames`, `n_strands`, `max_qsep`.
5. Compute `stable_frac` with **tolerance-based** placement agreement at TOL = 100 kb, not
   coordinate bucketing ([CORRECTION 3]).
6. Evaluate F1–F4. If any fires → FAILED. Else evaluate C1–C4. If all hold → CONFIDENT. Else →
   UNCLEAR.
7. For FAILED windows only, assign cause against the two external arbiters, and route every
   satellite/centromeric window where both arbiters are blank to AMBIGUOUS_CAUSE
   ([CORRECTION 4]).
8. Report Wilson 95% intervals with an explicit n for every proportion, and re-run step 5 across
   TOL ∈ {10 kb, 50 kb, 100 kb, 500 kb, 1 Mb} — FAILED must come out invariant at 0.0546. If it
   does not, the implementation does not match this specification.

---

## 9. Companion deliverables

`karyogram_na19240.html` — a self-contained interactive karyogram, 4.52 MB, no network dependencies
of any kind (verified: zero `http`/`https` references, zero `<script src>`, `<link>`, `@import`,
`url(`, `fetch(`, `XMLHttpRequest`; works from a `file://` URL offline). All 305,492 window records
are embedded as base64 uint8 arrays — verified to decode to exactly 305,492 elements each with class
counts matching the source table exactly (264,043 / 24,760 / 16,689). Continuous fields are quantized
to ~0.004 for file size, with the `s2s1_locus` values clamped across the 0.99 boundary so the
score-indistinguishable test reproduces the exact count of 14,280; exact values remain in
`trichotomy_mat_primary.parquet` and the page says so on every evidence panel.

Two aggregation disclosures are made in the page itself rather than left implicit. First, the
genome-wide overview paints each pixel column with the **highest-priority class it contains**
(FAILED > UNCLEAR > CONFIDENT; in the s2/s1 view, the maximum ratio), so a single failed window
colours a whole column and **the overview deliberately over-represents the visual area of failure**.
It is a locator map; the area-accurate quantities are the percentages. Second, the detail strip
reports its own current resolution in windows-per-pixel and states explicitly when it has reached
true per-window resolution.

`fig_karyogram_static.png` — the static publication companion at 300 dpi, since the HTML cannot go
into a PDF. Same aggregation caveat applies to its karyogram panel: 400 kb per pixel column with
FAILED-priority painting.

---

## Field reference

Columns of `trichotomy_mat_primary.parquet` (305,492 × 34) used by the classification:

| field | axis | note |
|---|---|---|
| `aligned_frac` | coverage | interval-union, primary only, whole-contig geometry |
| `s2s1_locus` | ambiguity | **chunked geometry only**, max over overlapping primaries, clipped to 1 |
| `stable_frac` | coherence | tolerance-based, TOL = 100 kb, denominator = settings that aligned the window |
| `presence_disagree_frac` | coherence | drives F4 |
| `n_blocks`, `median_blocklen` | coherence | drive F3 |
| `n_qnames`, `n_strands`, `max_qsep` | coherence | drive C3 and F2; `max_qsep = inf` means different query sequences |
| `cov_winnowmap`, `cov_cactus` | cause | external arbiters, never used for class |
| `context` | stratifier | unique / segdup / satellite / centromeric / mixed_repeat |
| `F1…F4`, `C1…C4` | booleans | the criteria as evaluated; class is fully reconstructible from them plus precedence |
| `de_mean`, `mapq_min` | diagnostic | reported, not used in any criterion |
