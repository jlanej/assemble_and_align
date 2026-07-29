# PHASE_SPEC.md — Pre-registration for the family-resolved phase-drift survey

**Status: FROZEN before any measurement.** Written and saved before a single probe pair was
computed. Everything below the line `## FROZEN ABOVE THIS LINE` was fixed in advance. Any
amendment appears only in the `## POST-HOC AMENDMENTS` section at the bottom, timestamped and
labelled post-hoc, with the reason. Nothing above the line is retro-edited.

Two things had been run before freezing, both to validate machinery rather than to measure the
quantity of interest, and both are reported in the results:
1. The cenSat family parser, checked against the family Mb totals supplied in the phase brief
   (hor 66.90 / hsat3 47.65 / hsat2 28.71 / hsat1A 13.39 / mon 12.71 / rDNA 9.93 / bsat 7.69 /
   censat 5.45 / dhor 1.85 / hsat1B 1.11 / gsat 0.59 Mb — all reproduced exactly).
2. The base-identity estimator, checked to return exactly 1.000 on two copies of identical
   sequence and 0.2589 on a 100 bp-shifted copy of 2 kb of chr1.
An interval-length inventory (lengths only, no identities) was also computed, because the
separation bins in Section 4 cannot be defined without knowing what separations each family can
physically support. That inventory is reported as a result and is what motivates Section 4's
matched-separation requirement.

---

## 0. The question, and the trap

**Question.** In alpha-satellite HOR arrays, apparent sequence divergence between distant copies
is largely *register drift*: identity at an exact multiple of the repeat unit is ~0.26, but a shift
of less than one unit restores it to ~0.97. Does this generalise to all satellite families, or is
it specific to HOR? If it generalises, a phase parameter belongs in how these loci are
represented. If it does not, the **boundary** is the result.

**The trap.** "A shift rescues identity" is a best-of-N search whose power is set entirely by the
search width, and the width is one repeat unit — which ranges over three orders of magnitude
across families (HOR 2,034 bp; HSat3 5 bp). An 11-shift search on HSat3 is nearly free. A raw
rescue statistic is therefore not comparable across families. **Every family-level claim here is
reported as an excess over a matched null searched over the identical width.**

**A second trap, found in the interval inventory and not present in the pilot.** The pilot measured
every family at "~500 kb separation", but the largest gsat interval in CHM13 is 121 kb and the
largest mon interval is 549 kb. A 500 kb within-interval separation is *geometrically impossible*
in gsat and marginal in mon. So the pilot's two null families are also its two smallest-interval
families, and separation is confounded with family. This phase therefore makes the **matched
separation bin the primary analysis** and reports the family-maximum separation separately.

## 1. Families tested

From `data/censat/chm13v2.0_censat_v2.1.bed` (2,523 intervals, col4 family = name with `(...)`
stripped and a trailing `_<digits>...` stripped). `_X` suffixed families are merged into their base
family (chrX is present in both CHM13 and NA19240). Tested:

`hor`, `dhor`, `mon`, `hsat1A`, `hsat1B`, `hsat2`, `hsat3`, `bsat`, `gsat`, `censat`

plus **`ct` as a non-satellite negative control** — centromeric-transition intervals, 195 Mb, not a
satellite family. Phase rescue must be absent in `ct`; if `ct` shows excess, the statistic is
broken and the whole phase is void.

**Excluded a priori:** `rDNA` (9.93 Mb, model-filled in CHM13 — consecutive units bit-for-bit
identical, would manufacture perfect rescue) and all `_Y` families (CHM13 has chrY; NA19240 is
female, so no chrY verdict can be replicated in Step 5). rDNA is retained *only* as a positive
control for the modelled screen.

## 2. Modelled-sequence screen (run and reported BEFORE the corpus is fixed)

Model-filled sequence has bit-identical consecutive units and would manufacture perfect rescue.

**Screen.** For each candidate interval, compute the shift-identity profile
`I(p) = mean(s[i] == s[i+p])` over p = 1 … `p_max` = min(60,000, floor(L/3)).
Flag **MODELLED** if `max{ I(p) : p > 10,000 } > 0.95`.

The period-size condition is mandatory and not optional: without it the screen wrongly discards
chr19, which reaches I = 0.913 at p = 340 bp (= 2 × 170), which is real dimeric alpha-satellite
HOR, not model fill. High identity at a *small* period is homogenised satellite and must be kept.

**Positive controls, declared in advance:** the known model-filled acrocentric rDNA arrays with
units chr13 46,970 bp, chr15 42,527 bp, chr14 ~44,272 bp, chr21 ~44,787 bp. Screen sensitivity on
these four is reported before the corpus is used. If the screen misses any of them, the threshold
is *not* retuned — the miss is reported as a limitation.

**Negative control:** the chr19 dimeric HOR array must NOT be flagged.

Deliverable: `modelled_screen.csv` — every candidate interval, its `I_max` above 10 kb, the period
achieving it, its overall best period, the flag, and the N fraction.

## 3. Interval selection rule

An interval enters the corpus iff **all** of:
- `length >= 60,000 bp` — the floor that lets gsat (max interval 121 kb) contribute at all, so
  that gsat's verdict is not silently a verdict about interval size;
- **N fraction < 0.001** over the interval (reported for every interval either way);
- not flagged MODELLED by Section 2;
- family is one of Section 1's.

**Per-family cap and how intervals are drawn.** At most `K = 12` intervals per family. If more
than 12 qualify, they are drawn *deterministically and stratified by length*, not by taking the
largest: sort qualifying intervals by length, then take the 12 at evenly spaced rank quantiles
(ranks `round(i*(n-1)/11)`, i = 0…11). This is stated in advance precisely because the largest
interval is a biased draw and the pilot used exactly that biased draw. Sequence loading is capped
at the first 8 Mb of an interval to bound memory; the cap is reported per interval and affects only
hsat3/hsat2 (both have intervals > 8 Mb).

Deliverable: per-family interval count and surviving Mb.

## 4. Probe geometry, separations, and the phase search

**Window size.** `W = 2,000 bp` primary (matches the pilot). `W = 5,000 bp` secondary, run on the
same probe positions, reported as a robustness check. A conclusion that flips between W values is
reported as unstable.

**Probe pairs.** For interval with measured period `p` (Section 5), probe A starts at position `x`,
probe B at `x + k*p` for integer `k` — i.e. **separation is always an exact multiple of the
measured unit**, which is the condition under which the pilot found identity collapses. Both probes
must lie inside the interval and be N-free. Target separations are the bin centres below; `k` is
chosen as `round(target/p)`, `k >= 1`.

**Separation bins** (bp), with `n_pairs` per bin per interval = 12 where geometry permits:

| bin | range | reachable by |
|-----|-------|--------------|
| S1 | 10,000 – 30,000 | every family in the corpus |
| S2 | 30,000 – 100,000 | every family in the corpus |
| S3 | 100,000 – 300,000 | all but gsat |
| S4 | 300,000 – 1,000,000 | hor, dhor, hsat1A, hsat1B, hsat2, hsat3, bsat, mon(marginal), ct |
| S5 | > 1,000,000 | hor, hsat1A, hsat2, hsat3, bsat, ct |

**PRIMARY ANALYSIS = bins S1+S2 only** (10–100 kb), because every family reaches them and family
is therefore not confounded with separation. The wide-separation result (S3–S5, family-maximum) is
reported as a secondary analysis and is the one comparable to the pilot.

**Phase search width.** Primary: `±p` — one full period, the natural width and the pilot's. This is
the width whose non-comparability across families is the central trap, which is why it is never
reported without a null searched over the same width. Matched-width control: `±25 bp` and `±100 bp`
applied identically to every family regardless of period (Section 8).

## 5. Period measurement per interval

Per interval, one-hot the sequence and obtain `I(p)` for p = 1 … `p_max` = min(20,000, floor(L/4))
by FFT autocorrelation, then **verify the chosen period at 1 bp resolution by direct evaluation**.

- `p_best` = argmax of `I(p)` over p >= 4.
- **Fundamental, to defeat aliasing:** report the smallest `p_f` with `I(p_f) >= 0.95 * I(p_best)`;
  use `p_f` as the period. An earlier phase measured a spurious 61× decay from an aliased 47,800 bp
  period when the true unit was 46,970 bp, so the harmonic check is mandatory, not cosmetic.
- **Sharpness/prominence:** `I(p_f)` minus the median of `I` over `[0.5 p_f, 1.5 p_f]` excluding
  ±10% of `p_f`. Reported per interval.
- **Well-defined period** iff `I(p_f) >= 0.35` AND prominence `>= 0.05`. Intervals failing this are
  **NO_PERIOD**: they are a reported category, not discarded silently, and they are analysed with a
  nominal search width of ±the family median period so they still contribute an excess.
- **Alpha-satellite lattice check:** for hor/dhor/mon, report `p_f / 170.008` and the deviation from
  the nearest integer (prior result: realised monomer spacing 170.008 bp, 95% CI [169.857,
  170.189], n = 42). An interval whose period is not near an integer multiple is flagged.

Deliverable: `period_calls.csv`.

## 6. Nulls — at least two, reported separately

Every null is searched over the **identical width** as the real pair and matched to the same probe
A, so the comparison is paired.

- **N1 — within-window shuffle (composition-matched, order destroyed).** Probe B's bases are
  uniformly permuted. This is the pilot's null. It is deliberately weak: it destroys the repeat
  structure entirely, so it measures "is there more rescue than composition alone buys".
- **N2 — cross-interval same family (periodicity-preserving, copy-randomised).** Probe B is
  replaced by a probe from a *different interval of the same family*, at the same offset geometry.
  This preserves period, composition and repeat structure, and randomises only *which copy* is
  compared. It asks the sharper question: **is the rescue specific to being the same array?**
- **N3 — reversed (not reverse-complemented) probe B.** Preserves composition and the *magnitude*
  spectrum of the autocorrelation while destroying the register relationship. Reported as a
  secondary null.

**If the verdict depends on which null is used, that dependence is the finding** and is reported as
such rather than resolved by picking the favourable null.

## 7. Statistics and the decision rule

Per probe pair, with search width `w`:
- `I_exact` = identity at the exact unit multiple (shift 0);
- `I_best` = max identity over shifts in `[-w, +w]`, with the argmax shift recorded;
- `I_best_N1/N2/N3` = same best-of-search on each null;
- `excess_Nj = I_best - I_best_Nj`.

Per family, in the primary bins S1+S2, at W = 2,000, width ±p:
- n intervals, n probe pairs (both always stated);
- median `excess_N1` and median `excess_N2`, each with a **95 % percentile bootstrap CI from 10,000
  resamples, resampled at the INTERVAL level** (probe pairs within an interval are not independent
  — clustering by interval is the honest unit);
- fraction of probe pairs with `excess_N1 >= 0.15` (Wilson 95 % interval, named as Wilson).

**DECISION RULE — "phase drift operates in family F"** (all four required):
1. median `excess_N1` > 0.10 and its 95 % CI lower bound > 0.05;
2. median `excess_N2` > 0.10 and its 95 % CI lower bound > 0.05;
3. fraction of pairs with `excess_N1 >= 0.15` > 0.50;
4. median `I_best` >= 0.70 — an absolute floor, so that a "rescue" from 0.14 to 0.49 does not
   count as register drift.

Criteria 1+3 only → **PARTIAL**. Otherwise → **DOES NOT OPERATE**.

**Second, stricter tier — "register drift explains apparent divergence in F"**, i.e. the parent's
actual claim that distant copies are ~97 % identical once phase is corrected: requires the above
*and* median `I_best >= 0.90`.

**Ordering test.** Families are ranked by median `excess_N1`. For each adjacent pair the CI on the
*gap* is computed by the same interval-level bootstrap (10,000 resamples). A ranking is only
reported as a result where the gap CI excludes zero. Rank stability is reported as the fraction of
bootstrap replicates preserving the observed order.

## 8. The mechanical confound — excess vs search width

Excess and period length are mechanically linked: a longer period means a wider search means more
rescue opportunities, for real sequence *and* for the null. The null subtraction is intended to
remove this, but that must be demonstrated, not asserted. Three controls, all pre-specified:
- **(a) Matched absolute width.** Recompute every excess at fixed `±25 bp` and `±100 bp` for all
  families. If the family ordering survives at matched width, the boundary is not an artefact of
  the statistic.
- **(b) Null-normalised rescue.** Report `(I_best - I_exact) / (I_best_N1 - I_exact_N1)`, the
  rescue relative to the null's own rescue at the same width.
- **(c) Regression.** Regress `excess_N1` on candidate predictors: log period length, `I(p_f)`
  (identity at period), period prominence, log interval length, GC, N fraction, family. Report
  which predictor carries it with an effect size and CI. **A one-variable explanation is a better
  result than a seven-feature model** and will be reported as such if that is what the data show.

## 9. Replication in NA19240 (Step 5)

The surviving verdicts are recomputed in NA19240 mat and pat haplotypes, using the assembly's own
`{mat,pat}.cenSat.bed` and `{mat,pat}.chromAlias.txt` (the full contig map — not
`t2t_chromosomes.tsv`, which lists only 15 of 65 sequences and drops ~1 Gb of chromosome-scale
contigs). Identical pipeline, identical thresholds, no refitting. NA19240 is **female**: no chrY,
stated wherever relevant. Per-family concordance of the verdict is reported; a verdict holding in
CHM13 but not in an independently assembled genome is a reference-specific claim and will be
labelled one.

## 10. Falsification tests declared in advance

- `ct` (non-satellite) must show no excess. If it does, the statistic is broken.
- rDNA, if unscreened, must show near-perfect rescue. Confirms the screen is needed.
- Cross-interval null N2 must *not* be rescued for a family whose rescue is copy-specific, and must
  be rescued for a family whose rescue is generic (HSat3 predicted).
- Any family's verdict that flips between W = 2,000 and W = 5,000, or between ±p and matched-width,
  is reported as unstable rather than as a verdict.

## 11. Deliverables

`PHASE_SPEC.md` (this file), `modelled_screen.csv`, `period_calls.csv`,
`phase_probe_pairs.parquet` (every probe pair, all identities, shifts, nulls, excesses),
`phase_excess_by_family.csv` (per family: n, medians, CIs, verdict), and three figures
(headline excess-by-family; identity vs separation before/after register correction, panelled by
family; the predictor result with the matched-width control alongside).

## FROZEN ABOVE THIS LINE

## POST-HOC AMENDMENTS

All amendments below are labelled post-hoc and timestamped. Each states whether it was made before
or after the quantity it affects was measured.

### A1 — 2026-07-29T18:10Z — prominence formula was degenerate for small periods
**Made BEFORE any excess/probe-pair measurement; affects only the period-quality label.**
The frozen Section 5 prominence window `[0.5 p_f, 1.5 p_f]` excluding ±10 % of `p_f` contains fewer
than 6 usable lags when `p_f` is small: for `p_f = 5` the window is lags 3–7 minus 5, i.e. 4 lags.
It returned NaN for 47 of 157 intervals, including **all 24 HSat3 intervals** (p_f = 5) and all 20
ct intervals (p_f = 4). Labelling every HSat3 interval NO_PERIOD would be an artefact of the
formula, not a property of HSat3, whose 5 bp period is sharp (I = 0.68–0.74).
Amended definition, applied uniformly to every family: window half-width
`W = max(0.5 p_f, 20)` lags, excluding `|p - p_f| <= max(0.1 p_f, 1)`.
Both the frozen and the amended prominence are reported per interval in `period_calls.csv`
(`prominence`, `prominence_amended`). Exactly two families change their well-defined-period count
under the amendment: **HSat3 0 → 24 of 24** (the intended fix) and **cenSat 20 → 22 of 23**
(two intervals with `p_f` = 4 bp, the same small-period degeneracy). All nine other families are
unchanged. **ct is unchanged at 0 of 20** — it was correctly not well-defined under the frozen
formula (via NaN) and remains correctly not well-defined under the amended one (median amended
prominence 0.008), so the negative control behaves identically either way.

### A2 — 2026-07-29T18:10Z — added a fourth search width: the higher-order unit
**Made BEFORE any excess measurement.**
Section 5 defines the period as the *fundamental* `p_f`, to defeat aliasing. Measurement shows the
fundamental and the unit the pilot used are not the same thing for two families: bSat's fundamental
is 68 bp with a higher-order peak at 1,906 bp (28.03 × 68), and the pilot searched ±1,973 bp; one
chr14 hor interval has `p_f` = 171 with a higher-order peak at 3,913 bp (22.88 ×). Reporting only
±`p_f` would make this phase non-comparable with the pilot for exactly the families where the
pilot's headline sat. Search widths are therefore ±25 bp, ±100 bp, ±`p_f`, **and ±`p_best`** (the
highest-identity period within `p_max`, the higher-order unit where one exists). ±`p_f` remains the
**primary** pre-registered width; ±`p_best` is reported alongside it, and any family whose verdict
differs between the two is reported as width-dependent — which is itself the central trap made
visible.

### A3 — 2026-07-29T18:12Z — ACCUMULATION TEST added on parent instruction
**Added BEFORE the excess measurement ran; pre-fitting with respect to every number it produces.**
The parent measured, on chr18's 4.77 Mb HOR array (n = 7 separations from 50 kb to 3 Mb), that the
rescue is scale-invariant (I(exact) 0.2265–0.2655, I(best) 0.7830–0.8675 at every separation) but
that **the required shift does not accumulate**: shifts were +1488, −546, +426, +1949, −1595, +1577,
+1804 — scattered in sign and magnitude with no monotone growth. On that evidence the phenomenon is
**phase indeterminacy / arbitrary register**, not drift, since drift implies accumulation.
This phase therefore reports **two separate claims per family**, never merged:
- **(i) RESCUE** — does a sub-unit shift restore identity? Measured as excess over matched nulls
  (Sections 6–7, unchanged).
- **(ii) ACCUMULATION** — does the required shift grow with separation? Measured per interval as the
  OLS slope of `|best shift|` on separation (bp per Mb), and, because shift is a circular quantity
  on `[-p, +p]`, also as the slope of the *unwrapped* signed shift. Reported per family as the
  median slope with a **95 % percentile bootstrap CI over 10,000 interval-level resamples**, plus
  the fraction of intervals whose own slope CI excludes zero. The null of zero slope is tested; a
  family may show rescue without accumulation, and on the parent's evidence HOR is expected to.
  **A family is described as showing "drift" only if its accumulation slope CI excludes zero.**
  Otherwise the term used is "phase indeterminacy".
Naming follows the measurement: the default term in this phase's reporting is **phase
indeterminacy**, with "drift" reserved for families that pass (ii).

### A5 — 2026-07-29T18:52Z — POST-HOC, FOUND AFTER FITTING: the boundary is structural, not taxonomic
**This is a post-hoc finding. It was NOT pre-registered, the threshold in it was chosen by eye from
the data, and it is reported as exploratory.**
Section 7's decision rule is family-level, and the family-level answer is the pre-registered result.
But HOR turned out to be heterogeneous *within* itself, and the split tracks the measured period.
Partitioning HOR's 12 intervals on the structural variable `p_f >= 500 bp`:
- **8 multi-monomer intervals** (`p_f` = 680, 1,022, 1,364, 1,866, 2,035, 2,375, 2,891, 4,446 bp):
  rescued identity **0.7715–1.0000**, every one at or above the 0.70 rescue floor;
- **4 single-monomer intervals** (all `p_f` = 171 bp, i.e. the profile resolves a single
  α-satellite monomer and no higher-order unit): rescued identity **0.4315–0.5280**, every one far
  below the floor and in the range of monomeric α-satellite.
Mann–Whitney on rescued identity p = 0.0040; on `I_p_f` p = 0.0040 (n = 8 vs 4). The two groups do
not overlap in either period or rescued identity. The lowest multi-monomer member,
chr20:26,383,658-26,925,852 (`p_f` = 680 bp, rescued identity 0.7715), is intermediate rather than
extreme and is counted as multi-monomer throughout, consistent with `interval_level_predictors.csv`.
Defining `multi_monomer = (p_f >= 500 bp)` — a resolved multi-monomer repeat unit — gives a single
binary variable that explains interval-level excess better than the ten-level family label:
R² = 0.824 (1 parameter, AIC −181.2) versus R² = 0.481 (10 parameters, AIC −57.2).
The 17 multi-monomer intervals span **five different families** (hor 8, censat 4, bsat 2, hsat1B 2,
hsat2 1), so the boundary crosses family lines.
Caveats stated because they are required, not optional:
- **The 500 bp cut was chosen by eye** from the HOR bimodality and then evaluated on the same data.
  Threshold sensitivity is reported: R² is identical (0.824) for any cut in 300–600 bp, 0.799 at
  800–1,000 bp, and degrades to 0.457 at 2,000 bp. A threshold-free continuous alternative,
  `I_p_f` (identity at the period), gives ρ = +0.763 natively and +0.852 at matched ±25 bp width.
- **Matched-width control passes**: multi-monomer 0.2782 vs single-monomer 0.0162 at a fixed ±25 bp
  search for every interval (p = 6.9e-7, n = 17 vs 81), so the rule is not an artefact of the wider
  search that a longer period buys.
- **Independent replication**: the same split holds in both NA19240 haplotypes (mat 0.6569 vs
  0.0724, p = 2.2e-12, n = 22 vs 78; pat 0.5854 vs 0.0633, p = 3.8e-13, n = 24 vs 75), which were
  not used to choose the threshold.

### A4 — 2026-07-29T18:12Z — rescued identity reported as a DISTRIBUTION, on parent instruction
**Added BEFORE the excess measurement ran.**
The prior phase's summary value of rescued identity, 0.9669, came from one array class; the parent's
chr18 array gives 0.7830–0.8675 at W = 2,000. These are different arrays and different window
sizes. This phase therefore reports the **distribution of `I_best` across arrays and probe pairs**
(median with interval-level bootstrap CI, plus the spread), not a single headline number, and states
explicitly if the pooled value is lower than 0.9669 — in which case the pooled measurement here
supersedes it as the cross-array value while 0.9669 stands as array-specific.
