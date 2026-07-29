# REPR_SPEC.md — pre-registration: does phase-awareness buy anything operationally?

**Status: FROZEN before any outcome statistic was computed.** Written after (and only after) the
following non-outcome preliminaries, which are declared here as preliminaries and not as results:
data-path verification, `samtools faidx` smoke test, the coordinate-convention check, family
interval inventories from the two cenSat BED files, and column inspection of the reused prior
tables. No task metric below had been evaluated when this file was frozen.

Track: "Does phase-awareness actually buy anything? A hard operational test."

---

## 0. Conventions, fixed inputs, and things taken as given

**Coordinate convention (verified, not assumed).** `chm13v2.0_censat_v2.1.bed` and the assembly
`{mat,pat}.cenSat.bed` are BED: 0-based, half-open. `samtools faidx` is 1-based inclusive.
Verified empirically on `chr18:15,971,633-20,740,248` (`hor_18_5`): the sequence returned for
`s..s+100` is exactly one base longer than for `s+1..s+100` and equals it after dropping the first
base, so BED start `s` is samtools position `s+1`. **Every region string in this phase is built as
`chrom:(bed_start+1)-(bed_end)`.** PAF is 0-based half-open on both query and target; PAF
coordinates are therefore used directly with BED and converted only for `faidx`.

**Family parsing.** cenSat col4 → family by stripping `(...)` then a trailing `_<digits>...`.
Assembly-side family labels differ in case and in the HOR split; the mapping used is
`hor←{active_hor,hor,mixedAlpha}`, `bsat←{bSat}`, `hsat1A←{HSat1A}`, `hsat2←{HSat2}`,
`hsat3←{HSat3}`, `mon←{mon}`, `gsat←{gSat}`.

**Periods taken as given from the parent** (not re-derived): hor 2,034 · bsat 1,973 · gsat 211 ·
mon 172 · hsat1A 42 · hsat2 26 · hsat3 5 bp. Realised alpha monomer spacing 170.008 bp
(95% CI [169.857, 170.189], n=42) is quoted, not re-measured. `dhor`, `censat`, `hsat1B` have no
parent period and are excluded from period-dependent tests; `rDNA` is excluded by policy (below).
chrY is excluded throughout: CHM13 has chrY, NA19240 is female, so no chrY result is replicable in
the assembly.

**Quoted, not re-derived:** the parent pilot excess table; the register-drift tables
(`register_drift.csv`, `phase_resolved_clean.csv`); instability rates
(`instability_by_class.csv`, 22.9% SNV unstable at easy controls → 72.8% in VNTRs);
representational non-uniqueness (`representation_agreement.csv`: p95 max shift 5 bp, 2.14% of 421
tied windows below 0.99 agreement); clinical degeneracy counts (`gene_degeneracy_summary.csv`: 114
clinical genes with degenerate overlap, 14 irreducible, 3 100%-irreducible); cost anchor
`cost_summary.json` (one default minimap2 assembly-alignment run = 542.27 s = 1.00 cost unit;
annotation-only 0.0036x; k-mer predictor 2.14x; within-window structural features 39.6x).

**Mandatory modelled-array screen (declared before running).** Every interval entering any task
passes: (i) family ≠ rDNA; (ii) N-fraction reported, and windows with N-fraction > 0.01 excluded;
(iii) shift-identity screen with the period-size condition — an interval is called MODELLED and
excluded iff max shift-identity > 0.95 at some period > 10,000 bp. High identity at a small period
is real homogenised satellite and is *not* excluded. Positive controls that must be caught:
chr13 rDNA (unit 46,970 bp) and chr15 rDNA (42,527 bp). Negative control that must *not* be
excluded: chr19 `hor_19_13`, which reaches ~0.913 identity at period 340 bp (real dimeric HOR).
Screen implemented by FFT autocorrelation of a one-hot encoding, O(n log n).

**Estimator honesty rule.** Any similarity estimator used is first verified on two copies of
identical sequence and the check is reported. The parent's fixed-cardinality Jaccard is not used
(it is biased: 0.1298 on identical sequence, closed form m/(2S−m)=0.1295). No sketching is needed
for this track; identity is computed directly on bases.

---

## 1. The central trap, restated as a design rule

Every claim in this track is a **best-of-N search over shifts**, with N = 2p+1 and p differing by
three orders of magnitude across families. A raw rescue/agreement statistic is therefore not
comparable across families and is not reported as a family-level claim.

**Design rule R1 — matched null with an identical search width.** Every phase statistic is
reported as an EXCESS over a null that applies the *identical* search width to sequence with the
same composition but destroyed order (within-window shuffle), or — for the coordinate tasks — to
the *identical* set of positional disagreements evaluated against an INCOMMENSURATE period.

**Design rule R2 — the incommensurate-period null.** For Tasks A and B, the null period is
p′ = round(p·φ), φ = 1.6180339887 (golden ratio, chosen a priori because it is the worst-case
rational approximation, so p′ shares no small common factor with p). p′ is applied to exactly the
same Δ values as p. This holds the disagreement distribution fixed and varies only the period,
which is the only way to separate "disagreements are period-structured" from "the search width is
generous".

**Design rule R3 — no free rescue from trivially small Δ.** A breakpoint that moves 2 bp is
trivially ≡ 0 (mod 5). All Task-A and Task-B(b) phase concentration statistics are computed on the
subset |Δ| ≥ p (at least one whole unit of movement). The |Δ| < p subset is reported separately and
counted, never pooled in.

**Design rule R4 — no threshold tuned on the reported outcome.** The MODELLED threshold (0.95 at
>10 kb), the N-fraction cut (0.01), φ, W = 2,000 bp, and the |Δ| ≥ p rule are all fixed here.
Where a range must be chosen by eye, the result is shown over at least two other ranges.

**Design rule R5 — sentinel hygiene.** Any code path that writes a default when a measurement is
unavailable writes `NaN` and sets an explicit `status` column. Pooled statistics are computed on
`status == "ok"` rows only, and the excluded count is reported alongside every pooled number.

---

## 2. Family membership: which families does phase operate in?

Needed as the *predicate* for Task C ("families where phase operates"), and it upgrades the
parent's n=1 pilot. This is a re-measurement of the pilot design at higher n, not a new design.

- **Sampling.** Up to 4 largest intervals per family on chr1–22 + chrX, each ≥ 50 kb after the
  screen. Within each interval, probe pairs at separation = an exact integer multiple of p closest
  to each of {100 kb, 500 kb, 1 Mb} (whichever fit inside the interval), 25 pairs per
  (interval, separation), probe width W = 2,000 bp.
- **Metrics per pair.** I(exact) = base identity at the exact unit multiple; I(best) = max identity
  over shifts in [−p, +p]; null I(best) = same search applied to a within-window shuffle of the
  second probe; EXCESS = I(best) − null I(best).
- **Statistic.** Mean EXCESS per family with a 10,000-resample bootstrap CI over probe pairs,
  clustered by interval (interval is the resampling unit where ≥3 intervals exist). n reported at
  both levels.
- **Membership rule (fixed here).** A family is called PHASE-OPERATING iff its mean EXCESS
  bootstrap 95% CI lower bound > 0.10. Families with CI containing 0 are called PHASE-ABSENT.
  Intermediate (LB > 0 but ≤ 0.10) are called PHASE-WEAK and are *not* counted as phase-operating
  in Task C.

**Pre-registered expectation.** The pilot ordering will hold: hor and bsat phase-operating; mon and
gsat phase-absent; hsat1A/hsat2/hsat3 weak-to-intermediate with wide CIs. I expect the headline to
be a BOUNDARY, not a generalisation, and I expect the predictor of membership to be "a long,
well-defined higher-order unit whose copies are near-identical" rather than any property of array
size alone.

---

## 3. Task A — does phase explain alignment-representation instability?

**Question.** In satellite arrays, do alignment breakpoint disagreements between tools/parameters
concentrate at multiples of the local repeat period?

**Design.** Sequence held FIXED; only tool/parameters vary. Loci: satellite arrays present in both
CHM13 and the NA19240 assembly, one array per (family, chromosome) selection, drawn from the
families above plus a non-satellite control locus set. For each locus, extract the assembly
contig interval (array + 100 kb flank each side) as query and the CHM13 interval (array + 200 kb
flank) as target, then align the *same* query/target pair under a fixed settings grid:

| setting | definition |
|---|---|
| `asm5` / `asm10` / `asm20` | minimap2 presets |
| `asm10_z200` | `-z200,50` (reduced Z-drop) |
| `asm10_r1k` | `-r1000` (reduced bandwidth) |
| `asm10_k15w10` | `-k15 -w10` (denser seeding) |
| `nucmer` | MUMmer4 `nucmer --maxmatch` → PAF-equivalent |

**Breakpoints.** Alignment-block boundaries on the TARGET (CHM13) axis from PAF (`tstart`, `tend`),
plus, where used, the same from the query axis reported separately. Breakpoints from two settings
are paired by nearest-neighbour on the target axis with a cap of ±20 kb; unmatched breakpoints are
counted, never imputed. Δ = signed target-axis difference between the paired breakpoints.

**Primary statistic.** On the subset |Δ| ≥ p (rule R3): phase angle θ = 2πΔ/p, Rayleigh test of
uniformity, resultant length R̄ with a 10,000-resample bootstrap CI, plus the same on the
incommensurate period p′ (rule R2). **The reported effect is ΔR̄ = R̄(p) − R̄(p′).** Also reported:
the fraction of Δ within ±10% of a unit multiple, versus the same fraction for p′, as a Wilson
interval; and a Kuiper test as a distribution-free cross-check.

**Decision rule.** Phase explains a material share of breakpoint instability iff ΔR̄ CI excludes 0
AND the excess fraction-at-unit-multiples exceeds the p′ null by ≥ 0.05 with non-overlapping Wilson
intervals. Otherwise the honest conclusion is that breakpoint disagreement is *not* period-locked
and this route to "normalising instability away" does not exist.

**Pre-registered expectation.** Genuinely uncertain, leaning negative for the *pooled* statistic
and possibly positive for `hor` alone. Reasoning: the prior phase measured p95 max shift of 5 bp,
which is far below one HOR unit (2,034 bp), so most disagreement is probably sub-unit jitter that
rule R3 removes entirely — in which case the interesting number becomes *what fraction of
disagreements are ≥ one unit at all*, and that fraction may be small. I state now that a small
|Δ| ≥ p subset is itself a reportable negative.

---

## 4. Task B — is a phase-aware coordinate cheaper or better?

**Definition (fixed here).** A phase-aware position is the 4-tuple
`(array_id, unit_index, offset_in_unit, phase_class)` where `unit_index = floor((pos − array_start)/p)`,
`offset_in_unit = (pos − array_start) mod p`, and `phase_class` is the identity of the monomer
within the higher-order unit for alpha-satellite families (`floor(offset_in_unit/170.008)`), and is
undefined (NaN, `status='no_hor'`) for non-alpha families. `array_id` + `offset_in_unit` is the
**phase component**; `unit_index` is the **register component**.

**(a) Compactness.** Per array, three encodings of the *same* sequence, all measured as actual
serialized bytes on disk:
1. `raw2bit` — 2-bit packed sequence (0.25 B/bp), the coordinate-based description.
2. `raw2bit+xz` — the same, xz -9 (generic-compressor control; a compression claim must beat this,
   not just beat 2-bit).
3. `phase_model+xz` — consensus unit (p bp) + unit count + per-unit edit list against the
   consensus (position, base) + array start phase, serialized then xz -9. **The cost of the
   parameters is included.** Reconstruction is exact by construction (edit lists are complete), so
   this is a lossless-vs-lossless comparison; reconstruction is verified base-for-base and the
   verification reported. A lossy variant (edit lists truncated to the k most frequent variant
   sites, accuracy stated) is reported as a separate row with its measured identity.
   **Decision rule.** Phase-aware encoding is cheaper iff `phase_model+xz` < `raw2bit+xz` bytes on
   a majority of arrays, reported per family with n.

**(b) Stability.** The operationally important one. Two paired comparisons on identical inputs:
- **Across tool/parameter settings** (same sequence): for each paired breakpoint from Task A,
  agreement under the linear coordinate (Δ = 0) versus agreement under the phase component
  (Δ ≡ 0 mod p). Because phase agreement is a mechanical superset of linear agreement, the raw
  increment is ≥ 0 by construction and is **not reportable on its own** — the reported quantity is
  the increment MINUS the increment obtained with the incommensurate period p′ (rule R2), i.e. the
  excess over chance rescue. Paired bootstrap over loci, 10,000 resamples; McNemar as a
  cross-check.
- **Across the two NA19240 haplotypes**: mat and pat arrays for the same chromosome and family
  aligned to the same CHM13 target; positions compared as linear vs phase, same excess-over-p′
  construction.

**Decision rule.** Phase-aware coordinates are more stable iff the excess increment CI excludes 0
in both comparisons. If it excludes 0 only for `hor`, the claim is scoped to `hor` explicitly.

**Pre-registered expectation.** I expect the raw increment to be large and the *excess* increment
to be much smaller, positive for hor/bsat and indistinguishable from zero for the short-period
families — because a mod-5 coordinate agrees by chance one time in five. I expect compactness to
FAIL against `raw2bit+xz`, because xz already models tandem repetition well; if so I will say so
plainly rather than reporting the easier win against un-compressed 2-bit.

---

## 5. Task C — clinical relevance, honestly scoped

Intersect the PHASE-OPERATING families (§2 rule) with the programme's clinical gene sets. Genes are
hg38; cenSat is CHM13; the projection uses the existing `lift_hg38_to_chm13_all_genes.csv.gz`
(status/`frac_mapped_primary` reported, unmapped genes counted, never silently dropped). For every
clinically reported gene: overlap bp with each satellite family, fraction of the gene that is
array-internal, and whether that family is phase-operating.

Reported: how many clinically reported genes have ANY overlap with a phase-operating family; how
many are ≥50% array-internal; the specific named loci; and — with equal prominence — the count and
fraction for which phase-awareness changes NOTHING.

**Pre-registered expectation.** Near-zero clinical reach. Satellite arrays are gene-poor by
definition, so I expect a handful of genes at most and the honest headline to be "phase matters for
array-internal positions and almost no clinically reported variant is array-internal". If that is
what I find, it is the headline of the section, not a caveat at the end.

---

## 6. Cost accounting

All timings measured in this phase, wall-clock, on the same 10-core machine, reported in units of
one default minimap2 assembly-alignment run. Local anchor re-measured here; the programme anchor
(542.27 s) is also quoted. Cost is reported for: the modelled screen, the family EXCESS measurement,
period estimation per array, the phase-model encoder, and the phase-aware coordinate transform
itself (which is the thing a pipeline would actually have to run).

## 7. Deliverables

`REPR_SPEC.md` (this file), `breakpoint_phase.csv`, `stability_comparison.csv`,
`clinical_phase_intersection.csv`, `family_excess.csv`, `compactness.csv`, `modelled_screen.csv`,
`cost_statement.json`, and three figures: breakpoint disagreement mod period with the uniformity
null; the stability comparison with the paired increment and CI; the clinical intersection honestly
scoped.

## 8. What would make phase-awareness worth adopting

Adopt iff at least one of: (A) ΔR̄ CI excludes 0 and the excess fraction at unit multiples ≥ 0.05,
so a measurable share of reported instability is reclassifiable as phase rather than error;
(B) the excess stability increment CI excludes 0 with a lower bound ≥ 0.05 in the cross-setting
comparison; (C) `phase_model+xz` beats `raw2bit+xz` on a majority of arrays. **And** the carrying
feature costs < 0.1 alignment-run units, since a representation change that costs more than the
alignment it annotates will not be adopted.

If none of these holds, the verdict is a null and the deliverable is the boundary plus the
statement of what phase IS good for (understanding, QC flagging, artefact detection) — which this
programme regards as a first-class result.

---

## ADDENDUM 1 (added on parent instruction, before any outcome statistic was computed)

The parent measured chr18:15,971,633-20,740,248 at seven separations from 50 kb to 3 Mb and found
(i) the rescue is scale-invariant (I(exact) 0.2265–0.2655, I(best) 0.7830–0.8675 at every
separation) but (ii) **the required shift does not accumulate** — signs and magnitudes scatter
(+1488, −546, +426, +1949, −1595, +1577, +1804). Two consequences are adopted here as
pre-registered amendments:

**A1.1 — Naming.** "Drift" implies accumulation and accumulation is not in evidence. The default
term in this track is **PHASE INDETERMINACY** (equivalently ARBITRARY REGISTER): each copy sits at
an essentially arbitrary phase relative to any other, so the array has no global reading frame.
"Drift" is used only where an accumulation slope CI excludes zero. This is not cosmetic — it
changes what a representation could do, because there is no canonical frame to correct *to*.

**A1.2 — Accumulation is a separate, reported claim.** §2 now reports TWO quantities per family,
never conflated: (a) the rescued-identity EXCESS over the matched shuffle null, and (b) an
ACCUMULATION test — OLS slope of |required shift| on log10(separation), with a bootstrap CI and an
explicit test of the zero-slope null. The parent's 0.9669 rescued identity is treated as
array-specific; this track reports the DISTRIBUTION of rescued identity across arrays, and if the
pooled value is lower than 0.9669 it supersedes it and says so.

**A1.3 — Task B(a) gains a granularity test (the operationally decisive amendment).** If phase is
arbitrary per copy, it cannot be stored as one parameter per array. The compactness measurement is
therefore run at three granularities, each with its parameter cost fully counted:
 - **per-array**: one global phase for the whole array (1 value, ~log2(p) bits);
 - **per-unit**: one phase per repeat unit (n_units × log2(p) bits);
 - **per-copy**: one phase per compared copy at the probe level.
The test is whether the per-array phase is sufficient to reproduce the sequence to the stated
accuracy. Pre-registered expectation: per-array phase will be INSUFFICIENT (given A1.2), the
per-unit phase cost will be substantial, and the compactness claim in Task B(a) will therefore
FAIL against `raw2bit+xz`. I state that expectation now so that a negative is not retrofitted.

---

## POST-HOC RECORD (appended after measurement; nothing above was altered)

Outcome against §8, recorded verbatim so the pre-registration can be audited against the result:

| criterion | pre-registered bar | measured | met? |
|---|---|---|---|
| A — Task A excess at unit multiples | ≥ 0.05 with CI excluding 0 | max +0.0133 (HSat3), all CIs contain 0 | **NO** |
| B — stability excess increment | CI lower bound ≥ 0.05 | max LB +0.0003 (HOR, haplotypes) | **NO** |
| C — compactness | beats `raw2bit+xz` on a majority | 0/64 sequences | **NO** |
| cost gate | carrying feature < 0.1 alignment-run units | 0.0152 units | yes (moot) |

**Verdict: NULL on all three adoption criteria.** The pre-registered expectations for Task A
(likely null), Task B(a) (likely fail), and Task C (near-zero clinical reach) were each borne out;
Task B(b) was expected to be the most likely positive and returned a signal an order of magnitude
below the adoption bar.

**One methodological amendment was made DURING analysis and is disclosed here.** The first pass
compared the fraction of disagreements at unit multiples between the true period p and the
incommensurate null p′ using a ±10% tolerance band. For small integer periods that band contains a
different *number of integer residues* for p than for p′ (at p=5 one residue of five → chance 0.200;
at p′=8 one of eight → chance 0.125), manufacturing a spurious +0.075 "excess" for HSat3. All
Task A and Task B(b) statistics are therefore reported as an excess over the **analytic chance rate**
(1+2⌊0.10p⌋)/p rather than over the null period's raw rate. This correction *removed* an apparent
positive; it was not applied to create one. Both the uncorrected and corrected numbers are in
`breakpoint_phase.csv`.

A second amendment: §5's stability comparison initially omitted rule R3, and the unique-sequence
control then showed the *largest* apparent phase benefit (+0.2211) — the tell that sub-unit
disagreements fall trivially inside a wide tolerance band at large p. R3 (|Δ| ≥ one period) is
applied to all reported stability statistics, as §3 always required for Task A.
