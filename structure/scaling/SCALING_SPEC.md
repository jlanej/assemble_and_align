# SCALING_SPEC.md — pre-registration of definitions and fitting protocol

**Track:** "Scaling laws: is this sequence actually fractal?"
**Written BEFORE any exponent was fitted.** Sections 1–7 are the pre-registration.
Deviations discovered during execution are logged in §8 (Amendments) with the reason,
and every reported fit states whether it was pre-registered or exploratory.

Reference build: T2T-CHM13v2.0 (`hs1`). Coordinate convention **verified empirically**:
`samtools faidx` is 1-based inclusive; the degeneracy-window table is BED-like 0-based
half-open. A BED interval `[s,e)` is extracted as `chrom:s+1-e`, which returned exactly
3,560,000 bp for `chr13:5780000-9340000` — confirming no off-by-one.

---

## 1. The question, and what would falsify a positive answer

"Fractal" is here taken in its strict sense: **statistical self-similarity across scales**,
evidenced by a scaling relation with a non-integer exponent that holds over a wide range of
scales, and not reproduced by a model with a small number of discrete characteristic scales.

Human alpha-satellite is *known* to be hierarchically repetitive (≈171 bp monomer →
higher-order repeat (HOR) → megabase array). Hierarchy is **not** fractality. The purpose
of this track is to discriminate the two, not to confirm the first.

### 1.1 Pre-registered acceptance criteria for "fractal"

A region is called **scale-invariant (fractal)** only if ALL of the following hold:

| # | Criterion | Threshold |
|---|-----------|-----------|
| F1 | Box-counting dimension of the exact match point set is non-integer | 95% CI excludes **both** 1.0 and 2.0 |
| F2 | Scaling range width | ≥ **1.5 decades** of box size with R² ≥ **0.99** |
| F3 | Independent second estimator (correlation dimension D₂) agrees | \|D_box − D₂\| ≤ **0.15** |
| F4 | Offset-distribution model comparison favours the power law over **every** alternative | ΔBIC ≥ **10** in favour of power law |

### 1.2 Pre-registered acceptance criteria for the alternative

A region is called **hierarchical (discrete scales, not fractal)** if:

| # | Criterion | Threshold |
|---|-----------|-----------|
| H1 | The discrete-hierarchy model beats the power law | ΔBIC ≥ **10** in favour of hierarchy |
| H2 | The power spectrum contains resolved peaks at a small number of characteristic scales | peak prominence ≥ 10× local median PSD |

If F1–F4 and H1–H2 are *both* unsatisfied, the verdict is reported as **indeterminate**, not
forced into either box.

### 1.3 Positive control (validates the code, not the hypothesis)

Live alpha-satellite HOR arrays MUST show a spectral peak at period ≈ **171 bp** and at the
array's HOR period. If the spectrum code fails to recover the 171 bp monomer in
`hor_*` regions, the spectral results are void and will be reported as such.

---

## 2. Region panel

Selected by **span rank** from the parent's contiguous-IRREDUCIBLE run list and by context
from `degeneracy_windows.parquet`; NOT selected by any scaling property. Satellite family
from the UCSC `hs1` `censat` track; modelled-sequence status from the UCSC `hs1` `rdnaModel`
track (both queried via `api.genome.ucsc.edu`).

### 2.1 Artefact stratum — MODELLED sequence (must be reported separately)

The T2T-CHM13v2.0 rDNA arrays are **computationally modelled**, not empirically assembled.
The `rdnaModel` track covers 8.99 Mb in 8 intervals on chr13/14/15/21/22. Overlap with the
IRREDUCIBLE set: **883 / 11,418 windows (7.73%)**. Critically, the two longest contiguous
IRREDUCIBLE runs are largely modelled:

- `chr13:5780001-9340000` (3.56 Mb) — **88.7% rDNA-model** ← the parent's pilot region
- `chr15:2510001-4700000` (2.19 Mb) — **97.6% rDNA-model**
- `chr22:4790001-5720000` (0.93 Mb) — **76.7% rDNA-model**

These are analysed as an **artefact-control stratum**. Any scaling exponent from them
describes the *model*, not the genome, and every such number is labelled `MODELLED` in the
output tables, axis labels and captions.

### 2.2 Primary stratum — REAL live alpha-satellite HOR arrays (IRREDUCIBLE, 0% modelled)

| Region (BED) | Span | censat family |
|---|---|---|
| chr6:59560000-61060000 | 1.50 Mb | hor_6_1 (S01C6H1L) |
| chr7:61430000-62910000 | 1.48 Mb | hor_7_2 (S1C7H1L) |
| chr20:26930000-28390000 | 1.46 Mb | hor_20_2 (S2C20H1L) |
| chr17:24170000-25500000 | 1.33 Mb | hor_17_2 (S3C17H1L) |
| chr19:26010000-27290000 | 1.28 Mb | hor_19_13 (S1C1/5/19H1L) |
| chr11:52710000-53820000 | 1.11 Mb | hor_11_3 (S3C11H1L) |
| chr5:47290000-48410000 | 1.12 Mb | hor_5_6 (S1C1/5/19H1L) |
| chr22:14120000-14950000 | 0.83 Mb | hor_22_9 (S2C14/22H1L) |

### 2.3 Comparison strata

- **CEN** (centromeric, RESOLVED, `ct_*` transition regions): chr1:142290000-144790000,
  chr16:52220000-54720000, chr20:32970000-35470000
- **SEGDUP**: chrX:0-2460000, chr5:70360000-71930000, chr8:11500000-12990000,
  chr1:147750000-149000000
- **CONTROL** (unique, RESOLVED): chr5:114920000-118480000, chr2:50000000-52000000,
  chr4:80000000-82000000, chr12:60000000-62000000

**N-fraction is reported for every region.** All panel regions were measured at
N-fraction = 0.0000 before analysis. Any region exceeding N-fraction 0.01 would be excluded.

---

## 3. Sub-window scheme (fixes the truncation hazard)

The user's `compute_dotplot` caps at `MAX_MATCHES = 2,000,000` and sets `truncated=True`.
Measured self-match counts at k=31 on chr13 satellite: 31,088 (20 kb), 83,792 (50 kb),
328,222 (100 kb) — growing faster than linearly. To guarantee **no truncation**, all point-set
geometry is computed on **L = 100 kb sub-windows**, at which the cap is not approached.
`truncated` is asserted `False` for every sub-window and the flag is reported.

Sub-windows are taken at **fixed, evenly spaced offsets** within each region (up to 6 per
region, stride = span/6, non-overlapping), never chosen by inspection.

L = 100 kb gives box sizes from 1 bp to 100 kb — **5 decades** of available range, which is
what makes criterion F2 (≥1.5 decades) testable rather than assumed.

---

## 4. Statistics — all size-independent by construction

The parent's controls established that **raw mean tile–tile Jaccard vs tile size must NOT be
used as evidence of scale-invariance**: under fixed k-mer-set cardinality (m=200) the trend
*reverses* (raw mean J rises 11.5× from 1→20 kb; fixed-cardinality mean J falls ~2×). That
statistic is therefore excluded from all fractality claims here. It is retained only as a
descriptive quantity, and extended per §4.5.

### 4.1 Box-counting dimension D_box (primary estimator)

The exact k=31 self-match set from `compute_dotplot` is a point set
S = {(i,j)} ⊂ [0,L)². For box size ε (dyadic, ε = 2⁰…2¹⁶ bp), N(ε) = number of occupied
ε×ε boxes. Fit log N(ε) = −D_box · log ε + c by ordinary least squares.

- **Pre-registered fit range:** ε ∈ [4 bp, L/16] = [4, 6250] bp — i.e. 3.19 decades.
  Lower bound avoids the k-mer lattice discreteness floor; upper bound guarantees ≥16 boxes
  per axis. This range is fixed a priori, NOT chosen from the data.
- **Sensitivity:** the fit is additionally reported over [1, L/16], [4, L/4] and [16, L/64],
  and all are shown, so a reader can judge robustness to the range.
- **Main diagonal:** the trivial self-match diagonal i=j contributes exactly D=1 and is
  **excluded** (|i−j| > 0). D_box is reported both with and without the diagonal.
- **CI:** 1000-resample bootstrap over sub-windows (region-level) and over points
  (sub-window-level); the resample unit is stated with every CI.
- Goodness of fit R² is reported for every fit.

### 4.2 Correlation dimension D₂ (independent second estimator)

Grassberger–Procaccia correlation integral C(r) = P(‖p − q‖ ≤ r) over point pairs p,q ∈ S.
Estimated by **uniform random pair sampling** (2×10⁷ pairs per sub-window; an unbiased
estimator of C(r)) rather than all O(|S|²) pairs. D₂ = d log C / d log r, fitted over the
same pre-registered r range as §4.1. Disagreement with D_box is reported, not hidden
(criterion F3).

### 4.3 Power spectrum (characteristic scales)

Signal: the four binary base-indicator sequences (Voss 1992). The periodogram is computed
for each indicator and **averaged**, avoiding any arbitrary numeric A/C/G/T mapping.
Welch's method, Hann window, segment length 2¹⁶ bp, 50% overlap.

- **Peak detection:** peaks with prominence ≥ 10× local median PSD are reported with their
  period in bp. The ≈171 bp monomer is the positive control (§1.3).
- **1/f^β fit:** β fitted by OLS on log PSD vs log f over the pre-registered band
  f ∈ [10⁻⁴, 2×10⁻³] cycles/bp (period 500 bp – 10 kb), i.e. between the monomer peak and
  the array scale, with detected discrete peaks and their harmonics **masked**. Band fixed
  a priori. β reported with bootstrap CI (1000 resamples over Welch segments) and R².

### 4.4 Detrended fluctuation analysis (DFA)

DFA-1 (linear detrending) on the purine/pyrimidine DNA walk (A,G → +1; C,T → −1;
cumulative sum). Scales n = 100 bp … 100 kb, 20 log-spaced values. Fluctuation F(n) ∝ n^α.
α > 0.5 indicates long-range correlation; α ≈ 0.5 uncorrelated. Bootstrap CI (1000
resamples over segments), R² reported. **Crossovers are expected** where n crosses the
monomer/HOR periods; the crossover scale is reported rather than averaged over, and α is
fitted piecewise on either side of any detected crossover.

### 4.5 Extension of the parent's fixed-cardinality control (requested)

- Sweep fixed cardinality m ∈ {50, 100, 200, 500}; fit the slope of
  log(mean fixed-cardinality J) vs log(tile size) with bootstrap CI, and report whether the
  parent's *reversal* is robust to m.
- **Dilution alternative, named and tested:** a longer tile draws its m k-mers from a larger,
  more heterogeneous pool, which alone could lower the subsampled Jaccard. Test: recompute
  with the m k-mers drawn from a **fixed-length 1 kb sub-segment** of each tile (pool size
  then constant while tile *spacing* still varies). If the decline vanishes, it is dilution.
- **Pool-size-free lift statistic:** L(A,B) = |A∩B| / (|A|·|B|/U), the observed intersection
  over that expected under independent draws from the pool of U distinct k-mers at that
  scale. Lift is invariant to pool and set size by construction.

---

## 5. Model comparison (the discriminating test)

Target: the distribution of **match offsets** d = |i − j| for off-diagonal exact k=31
self-matches, on support d ∈ [d_min, d_max] = [171, 10⁵] bp (d_min set at one monomer to
exclude sub-monomer structure; d_max = L). A fractal array implies a power-law offset
distribution; a discrete hierarchy implies mass concentrated near integer multiples of the
monomer and HOR periods.

All models are fitted by **maximum likelihood on identical data and identical support**, so
AIC/BIC are directly comparable:

| Model | Density (∝) | Free params |
|---|---|---|
| Power law | d^(−a) | 1 |
| Lognormal | (1/d)·exp(−(ln d − μ)²/2σ²) | 2 |
| Exponential | exp(−λd) | 1 |
| Stretched exponential | d^(β−1)·exp(−(d/τ)^β) | 2 |
| **Discrete hierarchy** | (1−w)·smooth(d) + w·comb(d; P₁, P₂) | 4 |

`comb` places Gaussian-broadened mass at integer multiples of a monomer period P₁ and an HOR
period P₂; P₁, P₂ are **estimated from the spectrum, not fitted to the offset data**, so the
comb costs 2 free parameters (weight w and width), not 4, in the variant reported as
primary. Both parameterisations are reported.

Selection by **BIC** (primary) and AIC (secondary). ΔBIC ≥ 10 is the pre-registered decision
margin (criteria F4 / H1). A likelihood-ratio test is reported for nested pairs only.

**Reported for every fit:** parameter estimate, bootstrap CI (1000 resamples), n, and a
goodness-of-fit (KS distance for the continuous models).

---

## 6. Multifractality — conditional, and only if §5 licenses it

Attempted **only if** the power law survives criteria F1–F4. If so: MFDFA with q ∈ [−5, 5],
reporting the width of the singularity spectrum Δα = α_max − α_min with a CI, compared
between satellite classes. If F1–F4 fail, multifractal analysis is **not** run and the
omission is reported as a consequence of the negative, not as an oversight.

---

## 7. Reporting rules adopted

- Every statistic carries **n** and an interval; no bare point estimates.
- Proportions use **Wilson** intervals, named as such.
- Fitted exponents carry **bootstrap CIs** with the resample count and unit stated.
- Simulated or modelled quantities are labelled `MODELLED`/`simulated` in **text, column
  name, axis label and caption** — this is why §2.1 exists as its own stratum.
- Pooled statistics are checked for sentinel/default contamination before quoting.
  (Checked: `s2s1_locus` = 1.0 in 59.3% of chr13-region windows is a **genuine saturated
  tie**, not an initialiser — `type_a_exact_tie` and `censored` were inspected separately.)
- A negative result is reported with the same prominence as a positive one.
- The verdict is stated per region and per stratum, never pooled across strata.

---

## 8. Amendments (appended during execution, with reasons)

### A1 — the reference dot-plot implementation truncates on real satellite; replaced by an uncapped exact enumerator

**Discovered:** §3 sized the sub-windows at L = 100 kb using the parent's measured cost on
`chr13:5780001-...`, which is 88.7% **modelled rDNA**. Measured on **real** live HOR arrays,
the exact k=31 self-match count at 100 kb is far higher:

| Region | family | 20 kb | 50 kb | 100 kb | 100 kb ÷ cap |
|---|---|---|---|---|---|
| chr19_hor | hor_19_13 | 484,892 | 2,921,040 | 10,234,452 | **5.12×** |
| chr7_hor | hor_7_2 | 356,368 | 2,145,194 | 8,441,268 | **4.22×** |
| chr6_hor | hor_6_1 | 137,094 | 874,004 | 3,346,746 | **1.67×** |
| chr13_rDNA (MODELLED) | rDNA | 31,088 | 83,792 | 328,222 | 0.16× |
| chr5_uniq (CONTROL) | unique | 19,970 | 49,984 | 101,058 | 0.05× |

`compute_dotplot` would have set `truncated=True` on the majority of real satellite
sub-windows. Truncation there is **not** a uniform thinning: the implementation `break`s out
of the loop over positions *i*, so the returned set covers only *i* below a cutoff — a
spatially incomplete wedge of the plot. Box-counting on such a set would report a biased
dimension with no warning beyond the flag.

**Amendment:** the point set is computed by `out/matchgeom.py`, which reimplements the
*identical* match definition (exact k-mer equality, forward and reverse-complement, both
index orders, diagonal retained) with **no cap**, using exact 62-bit 2-bit encoding for k=31
(no hashing, no collisions).

**Verification (not assumed):** on five sub-windows the reference can represent without
truncating, the two implementations produce **bit-identical match sets** —

| case | len | ref forward | mine | identical | ref reverse | mine | identical |
|---|---|---|---|---|---|---|---|
| sat_chr6_20kb | 20 kb | 137,094 | 137,094 | ✓ | 0 | 0 | ✓ |
| sat_chr7_20kb | 20 kb | 356,368 | 356,368 | ✓ | 0 | 0 | ✓ |
| rDNA_chr13_20kb | 20 kb | 30,744 | 30,744 | ✓ | 344 | 344 | ✓ |
| unique_chr5_50kb | 50 kb | 49,984 | 49,984 | ✓ | 0 | 0 | ✓ |
| segdup_chrX_20kb | 20 kb | 43,804 | 43,804 | ✓ | 106 | 106 | ✓ |

The reference module itself was **not modified** (it is the user's repository, treated as
read-only); it is imported for validation only.

**Incidental result:** the palindrome class is empty in every case. For **odd k** a k-mer
cannot equal its own reverse complement (the centre base would have to complement itself),
so at k=31 `MATCH_PALINDROME` is unreachable by construction. Confirmed empirically (0 in all
five cases). L = 100 kb is retained, since the uncapped enumerator has no cap to exceed.

### A2 — "subsample each tile to exactly m k-mers" is not a Jaccard estimator; §4.5 revised

The pre-registration inherited the parent's fixed-cardinality design (draw m codes per tile).
Before using it, its behaviour was checked on a case with a **known answer**: two copies of the
same sequence, where the true Jaccard is exactly 1.0.

| tile size | mean set size S | `exact` | `minhash` (bottom-m) | `randsub` (random m-subset) | closed form m/(2S−m) |
|---|---|---|---|---|---|
| 1 kb | 989 | 1.000 | 1.000 | 0.1127 | 0.1125 |
| 5 kb | 4,987 | 1.000 | 1.000 | 0.0165 | 0.0205 |
| 20 kb | 19,965 | 1.000 | 1.000 | 0.0044 | 0.0050 |

Two independent uniform m-subsets of one S-element set intersect in only ≈ m²/S elements, so
the statistic is biased downward by ≈ m/(2S) and **falls like 1/S — i.e. like 1/tile length —
on sequence that is perfectly self-similar at every scale.**

**Precision about what agrees with what** (two different comparisons, previously conflated):

- On the **synthetic identical-sequence** test above, where the truth is known to be J = 1, the
  measured `randsub` values sit at +0.2% / −19% / −13% of the closed form at 1 / 5 / 20 kb. So
  the closed form is accurate to a few percent only at 1 kb; across the range it predicts the
  right **magnitude and the 1/S scaling**, not the exact value (the residual is finite-sample
  variance in the `np.unique` sketch, which the exact-expectation formula neglects).
- The **parent's real-sequence** `randsub` values sit **39–94% BELOW** the closed form
  (0.0064 vs 0.1124 at 1 kb; 0.0031 vs 0.0051 at 20 kb). They must: real tiles are not identical,
  so their true Jaccard is well under 1 and the identical-sequence formula is an upper envelope,
  not a prediction of them.

The argument does not depend on numerical agreement in either case. It rests on the **slope**:
the closed-form/identical-sequence envelope declines at −1.032 in log-log while the parent's
observed values decline at only −0.246, so relative to the artefact floor the real signal
*rises*. That comparison is what invalidates reading the raw decline as a property of sequence.

**Consequence for the parent's Control 1.** The reported "reversal" (raw mean J rising 11.5×
while fixed-cardinality mean J falls ~2×) is **an artefact of the estimator**, not a property
of the sequence. Fitting the parent's own numbers: observed slope −0.246 vs the
identical-sequence null slope −1.032. Measured against the artefact floor the parent's
fixed-cardinality similarity **rises** by 10.7× from 1 kb to 20 kb. The correct conclusion is
neither "scaling survives" nor "scaling collapses" but that *this statistic cannot address the
question*.

**Amendment:** cardinality is fixed with a **bottom-m MinHash sketch**, which is a consistent
Jaccard estimator at any set size (verified: 1.000 on identical sequence at every tile size).
`randsub` is retained in the outputs solely to quantify the bias. §4.5's dilution test is
superseded: dilution is not an alternative explanation to be tested but the *mechanism* of the
`randsub` bias, and it is now derived in closed form rather than probed empirically.

### A3 — spectral peaks above ~4 kb are Welch-segment artefacts; HOR periods read from the offset ladder instead

Peaks at 32,768 / 16,384 / 8,192 bp appear in **unique-sequence controls** and are exactly
`nperseg`/2ʲ — window artefacts, not sequence. Separately, FFT bin spacing near 2.7 kb is
≈120 bp, too coarse to identify an HOR period as an integer monomer count.

**Amendment:** the monomer peak (~171 bp, where bin resolution is ±0.4 bp) is read from the
spectrum; **HOR periods are read from the 1-bp-resolution match-offset histogram**
(`out/ladder.py`), which has no window function and no binning. Spectral peaks above 4 kb are
not reported as sequence structure. A random-sequence control yields **zero** detected peaks,
confirming the detector does not manufacture them.

### A4 — the "probe vs first window" modelled-sequence screen is offset-sensitive; replaced by longest perfect tandem run

Applied with its reference window at each region's start, the screen flagged chr13 (25/25
probes bit-identical) but **missed chr15**, whose reference window straddled the boundary of
the `rdnaModel` interval (region starts 2,510,000; model starts 2,518,972 — identity 0.881
from outside, 1.000 from inside). An offset-robust statistic is used instead: the **longest
perfect tandem run at the detected period, anywhere in the region**.

| stratum | longest perfect tandem run | in repeat units |
|---|---|---|
| MODELLED (chr15, chr13) | 391,028 / 215,452 bp | 9.19 / 4.59 |
| SAT_HOR (8 real arrays) | 499 – 5,203 bp | 0.87 – 2.34 |
| CEN / SEGDUP / CONTROL | 8 – 7,625 bp | ≤ 1.00 |

A 40–75× separation between modelled and assembled substrate. **Both** statistics are reported
in `out/modelled_sequence_screen.csv` and `out/perfect_tandem_runs.csv`.

### A5 — correlation integral sampled at 2×10⁶ pairs, not the pre-registered 2×10⁷ (declared retrospectively)

§4.2 pre-registers 2×10⁷ sampled pairs per sub-window for the correlation integral; the
implementation (`geom_driver.py`) used **2×10⁶**, a 10× reduction adopted for runtime during
the streaming rewrite (A1) and **not declared at the time**. This is logged here as a deviation
rather than quietly left in the code.

**Effect measured, not assumed** (chr17 hor_17_2 sub-window, identical seed and fit range):

| n_pairs | D₂ | R² |
|---|---|---|
| 2×10⁶ (used) | 1.1096 | 0.980 |
| 2×10⁷ (pre-registered) | 1.1172 | 0.981 |

Difference in D₂ = **0.0076**, against a SAT_HOR bootstrap CI half-width of 0.0355 and the F3
decision threshold of 0.15 — i.e. ~5× inside the sampling CI and ~20× inside the decision
margin. No criterion outcome changes. The estimator is unbiased at either count (uniform pair
sampling); the smaller count is simply noisier, and that noise is already inside the reported
CI. Reported so a reader can see the departure and its measured size rather than discovering it
in the code.

---

## 9. RESULTS AGAINST THE PRE-REGISTERED CRITERIA

Evaluated exactly as specified in §1.1–§1.2, on the strata of §2. n = 126 sub-windows across
21 regions; every sub-window N-fraction = 0.0000; no sub-window truncated.

| stratum | n | D_box (95% CI) | D₂ | R² | F1 | F2 | F3 | F4 | H1 | H2 | **verdict** |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **SAT_HOR** (real α-satellite) | 48 | **1.128** [1.106, 1.152] | 1.235 | 0.957 | ✓ | ✗ | ✓ | ✗ | ✓ | ✓ | **HIERARCHICAL** |
| MODELLED (rDNA) | 12 | 0.779 [0.770, 0.790] | 0.935 | 0.994 | ✓ | ✓ | ✗ | ✗ | ✗ | ✗ | indeterminate |
| CEN | 18 | 0.421 [0.315, 0.534] | 0.562 | 0.930 | ✓ | ✗ | ✓ | ✗ | ✗ | ✗ | indeterminate |
| SEGDUP | 24 | 0.479 [0.380, 0.599] | 0.744 | 0.941 | ✓ | ✗ | ✗ | ✗ | ✗ | ✗ | indeterminate |
| CONTROL (unique) | 24 | 0.316 [0.266, 0.368] | 0.322 | 0.879 | ✓ | ✗ | ✓ | ✗ | ✗ | ✗ | indeterminate |

**The pre-registered fractality criteria FAIL for every stratum.** F2 fails in real satellite
(R² = 0.957 < 0.99) because the local slope of log N(ε) **drifts monotonically with scale**
(≈0.80 at ε ≤ 100 bp → ≈2.0 at ε ≈ 1 kb), and D_box itself moves with the fit range
(0.998 / 1.128 / 1.282 over the narrow / pre-registered / upper ranges). There is no single
exponent. F4 fails everywhere: the power law wins **0 of 48** satellite sub-windows.

H1 and H2 both pass in real satellite: the discrete-hierarchy model wins **36/48** sub-windows
with median ΔBIC = **677,312** over the power law, and the 171 bp monomer is recovered
spectrally in **8/8** real arrays at 997–10,317× the local median PSD.

**§6 (multifractality) was NOT run**, per the pre-registered conditional: the power law did not
survive F1–F4, so a spectrum of exponents describes a relation that does not hold. This is a
consequence of the negative, not an omission.

### 9.1 Positive control outcome (validates the spectral code)

| region | family | monomer (bp) | prominence | HOR from offset ladder | = n × monomer |
|---|---|---|---|---|---|
| chr6 | hor_6_1 (S01C6H1L) | 169.78 | 997× | 2,551 | 15 |
| chr7 | hor_7_2 (S1C7H1L) | 170.22 | 8,357× | 1,022 | 6 |
| chr20 | hor_20_2 (S2C20H1L) | 169.78 | 2,456× | 2,719 | 16 |
| chr17 | hor_17_2 (S3C17H1L) | 169.78 | 6,947× | 2,715 | 16 |
| chr19 | hor_19_13 (S1C1/5/19H1L) | 170.22 | 1,088× | 340 | 2 |
| chr11 | hor_11_3 (S3C11H1L) | 169.78 | 3,418× | 850 | 5 |
| chr5 | hor_5_6 (S1C1/5/19H1L) | 169.78 | 892× | 680 | 4 |
| chr22 | hor_22_9 (S2C14/22H1L) | 170.67 | 10,317× | 1,364 | 8 |

The monomer and its harmonic series (85, 56.6, 42.5, 34.0, 28.3, 24.3 bp = 171/2…171/8) are
recovered in all 8 arrays. **The spectral code works.** Notably the MODELLED rDNA arrays show
**no** 171 bp peak — correct, since rDNA is not α-satellite.

### 9.2 The one scale-free property that does survive

Similarity vs **genomic separation** (a size-independent comparison at fixed tile size) is
**near-invariant** in real satellite arrays and falls substantially elsewhere. Note the
zero-slope null is REJECTED even in satellite (0/8 CIs include zero; Wilcoxon on 8 slopes vs 0,
W = 1.0, p = 0.016), so the result is a measured **bound** — |decay exponent| ≤ 0.065, i.e.
≤ 25% change over the full 50 kb–4 Mb range — and not literal flatness:

| stratum | n | median SIGNED slope | median \|slope\| | median plateau J |
|---|---|---|---|---|
| SAT_HOR | 8 | −0.016 | **0.016** | 0.542 |
| SEGDUP | 4 | −0.081 | **0.135** (8.6× steeper) | 0.0048 (112× lower) |
| CONTROL | 4 | −0.056 | 0.056 | 0.0008 |
| CEN | 3 | −0.068 | 0.068 | 0.0026 |

Both columns are given because they differ in the SEGDUP row: two of the four segdups have
**positive** slopes (+0.0166, +0.0920), so the median signed slope (−0.081) is not the negated
median magnitude (0.135). The 8.6× contrast and the Mann–Whitney test are on **|slope|**, which
is the quantity that answers "how much does similarity change with separation, in either
direction". Earlier drafts labelled 0.135 as a "median decay exponent of −0.135"; that label
was wrong and is corrected here.

Mann–Whitney U = 4, **p = 0.024** (n₁ = 8, n₂ = 4) for |slope| smaller in satellite than in
segdups. Reproduced by the consistent bottom-m sketch (median |slope| 0.0171 vs 0.1372),
so it is not a set-size artefact. Under the corrected estimator the tile-size relation is
also flat-to-slightly-rising (slope **+0.085**), stable across m ∈ {50, 100, 200, 500}.
