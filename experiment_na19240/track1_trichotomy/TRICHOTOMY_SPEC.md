# Operational definition of the alignment trichotomy

**Pre-registered before any outcome was inspected.** Written at the start of the run;
timestamps in `logs/` and the git-free artifact save order are the audit trail.
Every cut below is labelled DESCRIPTIVE (chosen a priori from the quantity's meaning,
not tuned) or VALIDATED (held-out data used).

Substrate: NA19240 HPRC release2 v1.0.1, both haplotypes, aligned to T2T-CHM13v2.0.
Unit of analysis: fixed-width **10 kb windows** on CHM13 (reference frame) and, separately,
10 kb windows on each assembly haplotype (query frame). Fixed windows avoid the circularity
of letting the aligner's own segmentation define the units it is then scored on.

## Design principle

Prefer quantities the aligner *itself emits*. Prototype 1 established that minimap2's
secondary/primary chain-score ratio `s2/s1` carries placement-ambiguity signal even where
MAPQ is saturated at 60. We use it as the primary ambiguity axis rather than inventing a
composite. The three axes are:

| axis | field | meaning |
|---|---|---|
| coverage | summed aligned bp / window bp | is there a placement at all |
| ambiguity | `s2/s1` (max over overlapping primary alignments) | is the placement unique |
| coherence | colinearity + placement stability across settings | is the placement self-consistent |

`s1` = chaining score of the primary chain; `s2` = chaining score of the best secondary
chain (minimap2 SAM/PAF tags). `s2/s1 -> 1` means a near-equal competing placement exists.
Windows with no reported `s2` are treated as `s2/s1 = 0` (no competitor found).

## Class definitions

### CONFIDENT
All of:
1. `aligned_frac >= 0.90` of the window covered by primary alignments (DESCRIPTIVE cut:
   0.90 admits normal indel churn while excluding windows that are mostly unaligned).
2. `s2s1_max <= 0.50` (DESCRIPTIVE: at ratio 0.5 the competing chain has half the score of
   the winner — a 2x margin; this is the conventional minimap2 primary/secondary boundary
   region and is the value at which minimap2 itself begins to discount MAPQ).
3. Colinear: all primary alignment blocks in the window come from a **single** query
   sequence and a **single** strand, and the query offsets are monotone with reference
   offsets (no inversion or shuffle within the window).
4. Stable across the minimap2 setting sweep: the modal placement (query name + strand +
   query midpoint bucketed to 100 kb) is identical in `>= 90%` of settings that produced any
   alignment for the window (DESCRIPTIVE).

### FAILED
Any of:
1. `aligned_frac < 0.10` — effectively no placement (DESCRIPTIVE, the symmetric complement
   of the 0.90 CONFIDENT cut).
2. Mutually contradictory placement: `>= 2` primary alignments in the window map to query
   loci separated by `> 1 Mb` or to different query sequences, each covering `>= 20%` of the
   window — i.e. the window is claimed twice, not merely split.
3. Shattered: `>= 5` distinct primary alignment blocks in the window with median block
   length `< 2 kb` (DESCRIPTIVE: a 10 kb window resolved into >=5 sub-2-kb pieces is not a
   placement, it is noise).
4. Setting-dependent presence: the window is aligned in some settings and absent
   (`aligned_frac < 0.10`) in others, with the disagreeing fraction `>= 25%` of settings.
   (This is the documented asm5 divergence-truncation mode; it is a *method* failure even
   though the cause is biological divergence.)

### UNCLEAR
Everything not CONFIDENT and not FAILED. Concretely this is the regime where a placement
exists but one of the confidence conditions is violated without reaching the failure
threshold: partial coverage (0.10–0.90), a near-equal competitor (`s2s1_max > 0.50`),
non-colinearity, or setting-dependent placement below the failure threshold.

UNCLEAR is defined as a residual **deliberately**, so that CONFIDENT and FAILED can each be
given positive, independently checkable criteria. The scientific question STEP 4 asks — "is
UNCLEAR just less-extreme FAILED, or a different regime?" — is then a real test rather than
an artefact of how the middle class was constructed.

Precedence: FAILED criteria are evaluated first (a window meeting both a FAILED and a
CONFIDENT criterion is FAILED; this can happen via criterion F2/F3 with high coverage).

## Biology vs method failure — the discriminator

A window can be unaligned because the sequence is genuinely absent or highly divergent in
NA19240 (real biology; correct behaviour) or because the aligner could not place sequence
that is present (method failure). These are separated with evidence *external to our own
minimap2 run*:

- **BIOLOGICAL_ABSENCE** — the window is FAILED/UNCLEAR in our alignment AND also has no
  coverage in the HPRC-shipped minigraph-cactus chain AND also no coverage in the HPRC
  winnowmap BAM. Three independent methods by two other groups agreeing on absence is the
  strongest available evidence that the sequence is not there.
- **METHOD_FAILURE** — the window is FAILED in our alignment BUT is covered by the cactus
  chain and/or winnowmap. Someone else placed it; we did not.
- **AMBIGUOUS_CAUSE** — external evidence is itself split or unavailable (e.g. the region is
  outside the chain file's scope). Reported as its own bin and **never redistributed** into
  the other two.

This is a three-way partition with a mandatory unknown bin. The fraction of FAILED bp that
lands in AMBIGUOUS_CAUSE is a reported headline number, not a rounding error.

## What is deliberately NOT claimed

- No cut here is validated against an external hardness label; all are DESCRIPTIVE. Where a
  validated statement is made (STEP 4 external-arbiter agreement), the arbiter is winnowmap
  or cactus, which we did not compute.
- The trichotomy is a statement about *alignment reliability*, not about assembly
  correctness. A CONFIDENT window can still contain an assembly error that happens to align
  cleanly.
- chrY is absent (NA19240 is female); no chrY statement is made.

---

# POST-HOC ADDENDUM (written after the run; separated from the pre-registered text above)

Three implementation corrections were required. All are recorded because each changed a
reported number, and the pre-registered text above was NOT edited to hide them.

**1. `s2/s1` is not a per-locus signal in the whole-contig geometry.** minimap2 emits one
`s2:i:` per *query chain*, and a whole contig produces many chains — MEASURED: 65 query contigs
carry a mean of 52.4 distinct `s2` values (max 783) across a mean of 165 alignment blocks each
(max 2,945), so one `s2` is shared by roughly three blocks and the same value recurs at widely
separated reference loci. The statistic is therefore chain-scale, far coarser than the window it
would be attributed to, and its median over primary records is 1.000 (n=8,701) — saturated and
uninformative. (An earlier draft of this paragraph said every block from a contig carries one
global `s2`; that overstated it and is corrected here.) Prototype 1's use of `s2/s1` presumed a per-locus
query. We therefore ran a SECOND geometry: the 305,492 CHM13 windows themselves as queries
against the assembly (`-N 50 -p 0.1`), which yields that window's own primary and best-secondary
chain scores. Median 0.0061, 9.38% of windows > 0.5. The two geometries differ 164x in median
ambiguity. Only the chunked value is used for criterion C2.
Ratios > 1 occur in 4.2% of windows (multiple primaries, each with its own `s1`); clipped to 1.

**2. Window coverage must be a union, not a sum.** The first aggregator summed overlapping
alignment blocks and produced `cov_bp` > 10,000. Replaced with interval-union coverage
(unit-tested); the discarded multiplicity is retained as `cov_bp_sum` / `n_blocks`.

**3. Placement stability requires a TOLERANCE, not a hard bucket.** Keying placement on a
100 kb bucket of the projected query coordinate produced `stable_frac` = 0.625 across a
large chr1 euchromatic region that all 8 settings covered unanimously, at the same contig,
within a 47 kb spread — linear ref->query interpolation across a long block accumulates
indel-induced error and flips a bucket boundary. Replaced with tolerance-based agreement
(same query sequence, same strand, projected positions within TOL). TOL = 100 kb, chosen as
~2x the observed cross-setting projection spread; DESCRIPTIVE, not fitted.
The hard-bucket bug inflated UNCLEAR from 8.10% to 32.63% — the single largest error in the run.
(Both figures recomputed on the CORRECTED asm20 runs so they are directly comparable; the
originally-noticed values were 8.3% / 31.5% on the mis-seeded runs, see correction 6.)

**Sensitivity (out/sensitivity_analysis.csv) — reported, not buried:**
- TOL 10 kb -> 500 kb moves CONFIDENT 0.3707 -> 0.9012. TOL >= 500 kb plateaus.
- 3 presets vs 8 settings moves CONFIDENT 0.8675 -> 0.8643 (small).
- **The FAILED fraction is invariant at 0.0546 across every TOL** (10 kb, 50 kb, 100 kb, 500 kb,
  1 Mb — all five rows identical) — the failure class does not depend on this choice at all;
  only the CONFIDENT/UNCLEAR boundary does.

**4. The cause partition needs a scope exclusion.** winnowmap and minigraph-cactus were both
produced with asm5-class settings that do not traverse satellite. In satellite/centromeric
windows where BOTH are blank, their silence is a SHARED BLIND SPOT, not independent evidence
of biological absence. Those windows are assigned AMBIGUOUS_CAUSE and never redistributed.
This moves 9,506 of 16,689 FAILED windows (56.96%) out of "biological absence" and into
"cannot attribute" — the honest answer, and the reason only 1.41% of FAILED is called
biological absence.

**5. The stated JUSTIFICATION for the s2/s1 <= 0.50 cut was wrong, though the cut itself
behaves well.** The pre-registered text above justified 0.50 as "minimap2's conventional
primary/secondary boundary" and "the value at which minimap2 begins to discount MAPQ". Both
assertions were written from assumption, not measurement, and the first is FALSE: minimap2's
documented default secondary-to-primary reporting ratio (`-p`) is **0.8**, not 0.5. Measured
in the chunked geometry (one query = one locus, n=78,012 primary records with both scores),
mean MAPQ declines *smoothly and monotonically* with s2/s1 — 59.9 at <=0.1, 53.4 at 0.5, 30.9
at 0.9, 1.6 at 1.0 — with **no discontinuity at 0.5 or anywhere else**. There is no
"discount point" to appeal to.
What IS true, measured after the fact: the 0.50 cut separates MAPQ cleanly — 99.57% of records
at s2/s1 <= 0.50 carry MAPQ 60 (n=70,023) versus 24.43% above it (n=7,989). The cut is kept
at its pre-registered value and remains DESCRIPTIVE; it was not moved to fit this measurement,
and this paragraph is a correction to the *rationale*, not a re-derivation of the threshold.

**6. asm20 does NOT share seeding parameters with asm5/asm10 — a shared index invalidated
the first asm20 runs.** The sweep initially reused one minimap2 index built with `-x asm10`
across all three presets, on the written assumption that "asm5/10/20 all use k19 w19". That
assumption is FALSE, verified by reading the resolved parameters back from minimap2 itself:
asm5 k=19 w=19, asm10 k=19 w=19, **asm20 k=19 w=10**. A prebuilt index silently overrides
`-k/-w`, so the first asm20 and asm20_z10 runs were executed with asm10 seeding and were not
the preset they were labelled as. asm20 is precisely the arm this design says should matter
most for a divergent sample, so this was re-run against a correctly built `-x asm20` index.
MEASURED effect: immaterial to every conclusion. The asm5->asm20 median block-length ratio moves
5.10x -> 5.11x and the union-coverage change moves +0.57 -> +0.48 percentage points; the
trichotomy moves CONFIDENT 0.8635 -> 0.8643, UNCLEAR 0.0830 -> 0.0810, FAILED 0.0535 -> 0.0546,
with 1,313 of 305,492 windows (0.43%) changing class. All reported numbers, tables and figures
are regenerated from the CORRECTED runs; the mis-seeded PAFs are retained as
`paf/mm_asm20_w19bug.*.paf` for audit.

**7. One sweep setting was redundant.** `-x asm10 -z 200,100` is byte-identical to `-x asm10`
(the preset already sets `-z200,100`), verified by primary-block-set equality. Effective
independent settings: 8, not 9. Separately, `-r 100000,1000000` REDUCED union coverage by
120 Mb relative to `-r` default — widening the chaining bandwidth is not monotonically
permissive.
