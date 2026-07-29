# Is the degenerate sequence fractal? A measured answer

**Track:** Scaling laws — the central mathematical question of the phase.
**Verdict:** **No. Real α-satellite arrays are HIERARCHICAL, not fractal** — nested periodicity
with a small number of exactly-integer characteristic scales. One genuinely scale-free property
does survive, and it is not the one the pilot suggested.

All fitting definitions were pre-registered in `SCALING_SPEC.md` before any exponent was fitted;
four amendments (A1–A4) are logged there with the measurement that forced each.

---

## 1. Substrate: what was measured, and what was excluded

21 regions of T2T-CHM13v2.0, 126 non-overlapping 100 kb sub-windows, **every sub-window
N-fraction = 0.0000**, no sub-window truncated. Five strata: real live α-satellite HOR arrays
(8 regions), modelled rDNA (2), centromeric transition (3), segmental duplication (4), unique
sequence (4).

### 1.1 The largest "irreducible satellite" runs in the reference are modelled sequence

Independently of the parent's finding, region selection began by querying the UCSC `hs1`
`rdnaModel` track. **8.99 Mb across chr13/14/15/21/22 is computationally modelled, not
assembled.** Overlap with the phase's IRREDUCIBLE set: **878 / 11,418 windows = 7.69%**
(Wilson 95% CI 7.22–8.19%). The burden is concentrated in exactly the longest runs:

| contiguous IRREDUCIBLE run | span | modelled fraction |
|---|---|---|
| chr13:5,780,001–9,340,000 | 3.56 Mb | **88.7%** (3.16 Mb) |
| chr15:2,510,001–4,700,000 | 2.19 Mb | **97.6%** (2.14 Mb) |
| chr22:4,790,001–5,720,000 | 0.93 Mb | **76.7%** |
| chr6, chr7, chr20, chr17, chr19, chr11, chr5 runs | 1.1–1.5 Mb each | **0%** |

The two longest runs — including the pilot region seeded to every track — are model output.
This was confirmed by direct string comparison: consecutive 46,970 bp units at chr13:6,000,001
are **bit-identical (Hamming identity 1.000000 over 46,970 bases, GC 0.5791)**, reproducing the
parent's number exactly.

Modelled regions are retained as a **labelled artefact-control stratum**, never pooled with
biology. All headline claims below rest on the 8 arrays at 0% modelled sequence.

### 1.2 An offset-robust screen, because the obvious one has a false negative

The "compare probes at period spacing to the first window" test flagged chr13 (25/25 probes
bit-identical) but **missed chr15**: its reference window straddled the model-interval boundary
(identity 0.881 measured from outside, 1.000 from inside). The offset-robust replacement —
longest perfect tandem run at the detected period, anywhere in the region — separates the
strata by 40–75×:

| stratum | longest perfect tandem run | in repeat units |
|---|---|---|
| MODELLED | 215,452–391,028 bp | 4.6–9.2 |
| real α-satellite HOR (n=8) | 499–5,203 bp | 0.87–2.34 |
| segdup / centromeric / unique | 8–7,625 bp | ≤ 1.00 |

Real arrays never sustain perfect identity beyond ~2 repeat units. **All 8 pass.**
NA19240 (maternal, 6 arrays) also passes — longest perfect runs 307–6,011 bp, ≤ 1.98 units.

---

## 2. The tile-size confound: the estimator was the problem

The pilot's "mean tile Jaccard grows with tile size" and its apparent reversal under fixed
cardinality were both tested against a case with a **known answer**: two copies of the same
sequence, true Jaccard exactly 1.0.

| tile | set size S | full sets | bottom-*m* sketch | random *m*-subset | closed form m/(2S−m) |
|---|---|---|---|---|---|
| 1 kb | 989 | 1.000 | 1.000 | 0.1127 | 0.1125 |
| 5 kb | 4,987 | 1.000 | 1.000 | 0.0165 | 0.0205 |
| 20 kb | 19,965 | 1.000 | 1.000 | 0.0044 | 0.0050 |

Drawing *m* codes independently per tile is **not a Jaccard estimator**: two independent
*m*-subsets of an *S*-set intersect in only ≈ m²/S elements, so the statistic decays like
1/tile-length *on perfectly self-similar sequence*. Observed values match the closed form to a
few percent.

Applying this to the pilot's own numbers: the fixed-cardinality decline has slope **−0.246**
against an identical-sequence null of **−1.032**. Measured against the artefact floor, the
pilot's similarity **rises 10.7×** from 1 kb to 20 kb. With a consistent bottom-*m* sketch the
real-satellite tile-size relation is **flat to slightly rising, slope +0.085**, stable across
m ∈ {50, 100, 200, 500}.

**Neither "scaling survives" nor "scaling collapses" was the right conclusion — that statistic
cannot address the question.** It is excluded from all fractality claims here.

---

## 3. Fractality: every pre-registered criterion fails

| stratum | n | D_box (95% CI) | D₂ | R² | F1 non-integer | F2 R²≥0.99 | F3 estimators agree | F4 power law wins | verdict |
|---|---|---|---|---|---|---|---|---|---|
| **real α-satellite** | 48 | **1.128** [1.106, 1.152] | 1.235 | 0.957 | ✓ | ✗ | ✓ | ✗ | **HIERARCHICAL** |
| rDNA (MODELLED) | 12 | 0.779 [0.770, 0.790] | 0.935 | 0.994 | ✓ | ✓ | ✗ | ✗ | indeterminate |
| centromeric | 18 | 0.421 [0.315, 0.534] | 0.562 | 0.930 | ✓ | ✗ | ✓ | ✗ | indeterminate |
| segdup | 24 | 0.479 [0.380, 0.599] | 0.744 | 0.941 | ✗ | ✗ | ✗ | ✗ | indeterminate |
| unique | 24 | 0.316 [0.266, 0.368] | 0.322 | 0.879 | ✓ | ✗ | ✓ | ✗ | indeterminate |

CIs are 1000-resample bootstraps over 100 kb sub-windows.

**Why F2 fails is the substantive point, not a technicality.** The local slope of log N(ε)
**drifts monotonically with scale** — ≈0.80 at ε ≤ 100 bp, rising to ≈2.0 near ε ≈ 1 kb — and
D_box itself moves with the fit range:

| fit range | narrow [16, 1562] | pre-registered [4, 6250] | upper [4, 25000] |
|---|---|---|---|
| real α-satellite D_box | 0.998 | 1.128 | 1.282 |

A fractal has one exponent over its scaling range. This has a different exponent at every
scale, which is what a hierarchy with discrete levels produces. **D_box ≈ 1.13 is a real,
reproducible discriminator between satellite and unique sequence (0.32) — but it is not a
fractal dimension, and quoting it as one would be the overclaim this track was built to avoid.**

The power law wins **0 of 48** real-satellite sub-windows.

**Multifractal analysis was not run**, per the pre-registered conditional: a spectrum of
exponents describes a relation that does not hold here. That is a consequence of the negative,
not an omission.

---

## 4. The model that does win: nested integer periodicity

Five models fitted by maximum likelihood on identical discrete support (offsets
d ∈ [171, 10⁵] bp), so BIC is directly comparable.

| stratum | discrete hierarchy | stretched exp | lognormal | exponential | power law |
|---|---|---|---|---|---|
| **real α-satellite (48)** | **36** | 12 | 0 | 0 | **0** |
| rDNA MODELLED (12) | 4 | 7 | 0 | 0 | 1 |
| centromeric (18) | 2 | 9 | 1 | 2 | 4 |
| segdup (24) | 5 | 11 | 7 | 0 | 1 |
| unique (20) | 3 | 9 | 5 | 1 | 2 |

Median ΔBIC in real satellite: **+677,312** favouring hierarchy over the power law (per region:
−26 to +2,698,151; 7 of 8 arrays strongly positive). The pre-registered margin was ΔBIC ≥ 10.

### 4.1 The characteristic scales, in bp, at 1 bp resolution

Spectral bins near 2.7 kb are ~120 bp wide — too coarse to identify an HOR period. The
1-bp-resolution match-offset histogram resolves it exactly:

| region | family | monomer (bp) | spectral prominence | HOR period (bp) | = n × 171 | dev. from integer | comb ACF | match mass within ±2 bp of a multiple |
|---|---|---|---|---|---|---|---|---|
| chr6 | hor_6_1 (S01C6H1L) | 169.78 | 997× | 2,551 | 15 | 14 bp | 0.802 | 44× enriched |
| chr7 | hor_7_2 (S1C7H1L) | 170.22 | 8,357× | 1,022 | 6 | 4 bp | 0.977 | 61% (182×) |
| chr20 | hor_20_2 (S2C20H1L) | 169.78 | 2,456× | 2,719 | 16 | 17 bp | 0.711 | 105× |
| chr17 | hor_17_2 (S3C17H1L) | 169.78 | 6,947× | 2,715 | 16 | 21 bp | 0.827 | 105× |
| chr19 | hor_19_13 (S1C1/5/19H1L) | 170.22 | 1,088× | 340 | 2 | 2 bp | 0.948 | 39× |
| chr11 | hor_11_3 (S3C11H1L) | 169.78 | 3,418× | 850 | 5 | 5 bp | 0.950 | 38% (113×) |
| chr5 | hor_5_6 (S1C1/5/19H1L) | 169.78 | 892× | 680 | 4 | 4 bp | 0.891 | 42× |
| chr22 | hor_22_9 (S2C14/22H1L) | 170.67 | 10,317× | 1,364 | 8 | 4 bp | 0.937 | 61% (182×) |

Every HOR period is an **exact integer multiple of the monomer**, deviating by only 2–21 bp
(0.1–0.8%). Modelled rDNA gives 4.8–6.6× comb enrichment and controls ≈1×, against 38–182× in
real arrays.

**The mathematical model, stated plainly:** these arrays are a two-level nested tandem
repetition — a 171 bp monomer, an HOR of exactly *n* monomers (n ∈ {2, 4, 5, 6, 8, 15, 16}
across the panel), tiled to megabase scale — with divergence between copies that grows with
separation only within the first few units and then saturates. Not a fractal; a crystal with
defects.

### 4.2 Positive control: the spectral code works

The 171 bp monomer is recovered in **8/8** real arrays with its full harmonic series
(85, 56.6, 42.5, 34.0, 28.3, 24.3 bp = 171/2…171/8). A random-sequence control yields **zero**
detected peaks. Peaks at 32,768 / 16,384 / 8,192 bp appear in unique-sequence controls and are
exactly nperseg/2ʲ — Welch window artefacts, excluded from all structural claims (amendment A3).

---

## 5. The one scale-free property that survives

At fixed tile size — so the set-size confound cannot operate — similarity as a function of
**genomic separation** is *near-invariant* in real satellite (decay exponent bounded at
≤ 0.065; the zero-slope null is rejected, see §5.0) and falls substantially elsewhere.

| stratum | n | median SIGNED slope | median \|slope\| | median plateau Jaccard |
|---|---|---|---|---|
| **real α-satellite** | 8 | −0.016 (range −0.059 to +0.002) | **0.016** | **0.542** |
| segdup | 4 | −0.081 (range −0.330 to +0.092) | **0.135** (**8.6× steeper**) | 0.0048 (**112× lower**) |
| unique | 4 | −0.056 | 0.056 | 0.0008 |
| centromeric | 3 | −0.068 | 0.068 | 0.0026 |

Signed and absolute medians are both shown because they diverge for segdups: two of the four
have **positive** slopes (+0.0166, +0.0920), so the median signed slope (−0.081) is not the
negated median magnitude (0.135). The 8.6× contrast and the Mann–Whitney test use **|slope|** —
the magnitude of change with separation, irrespective of direction. Describing 0.135 as a
"median decay exponent of −0.135" (as an earlier draft did) misstates it.

Mann–Whitney U = 4, **p = 0.024** (n₁ = 8, n₂ = 4). Reproduced by the consistent bottom-*m*
sketch (median |slope| 0.0171 satellite vs 0.1372 segdup), so it is not a set-size artefact.
CIs are 400-resample block bootstraps over **tiles**, not pairs — tile–tile pairs are strongly
dependent and resampling pairs would give a spuriously tight interval.

**Interpretation:** a satellite array has **no internal correlation length** above the HOR
scale. A tile is nearly as similar to a partner 4 Mb away as to one 50 kb away. This is the
phase's best-supported scale-free claim, it spans ~1.9 decades of separation, and it is
orthogonal to the failed fractality claim: the array is near-homogeneous at all separations,
while its *internal* structure is discretely hierarchical rather than self-similar.

### 5.0 The claim is "bounded near-invariance", not "statistically flat"

Tested explicitly against the zero-slope null: **0 of 8** arrays have a decay-exponent CI that
includes zero (400-resample block bootstrap over tiles; Wilcoxon signed-rank on the 8 slopes
vs 0, W = 1.0, **p = 0.016**). The slopes are small but statistically resolvable, so "flat" in
the strict sense is **rejected** — the defensible statement is a *bound*:

| | |
|---|---|
| upper bound on \|decay exponent\| across 8 arrays | **≤ 0.065** (widest CI bound) |
| implied change in similarity over the full 50 kb–4 Mb range | **≤ 25%** (worst array, chr19 −22.8%; median −5.4%) |
| same quantity, segdup median \|slope\| 0.135 taken as decay | −45% |
| same quantity, segdup median SIGNED slope −0.081 | −30% |
| same quantity, chrX segdup slope −0.330 (steepest single region) | −76% |

So the contrast with segdups survives in the stronger, more honest form: satellite similarity
changes by at most a quarter over two decades of separation where segdups lose half to
three-quarters. Earlier phrasing of this result as "statistically flat" is corrected here.

**No knee.** All 8 arrays reach plateau in the first (0–2 kb) separation bin — e.g. chr7
0.8603 / 0.8520 / 0.8525 / 0.8513 / 0.8486 across 0–2 / 2–5 / 5–10 / 10–20 / 20–50 kb. The
pilot's apparent ~50 kb drop does **not** reproduce on artefact-free substrate and no "~50 kb
correlation length" is claimed.

### 5.2 Flatness alone is not the signature — flatness AT HIGH SIMILARITY is

Unique-sequence controls are also near-flat (0/4 CIs include zero, slopes −0.03 to −0.08) but
sit at plateau Jaccard 0.00084 — **646× below** satellite. The discriminating combination is
therefore *high* plateau **and** bounded decay, not low decay by itself.

The between-array spread in plateau height is a structural parameter in its own right:
**0.318–0.844, a 2.7-fold range** (exact estimator, n=8). Whatever homogenises these arrays
acts to different degrees in different arrays while leaving the near-invariance intact in all
of them.

*Note on a discrepancy with the parent's re-measurement:* the parent reports a 39-fold plateau
spread, but that range is anchored by `chr15p_acro` at 0.00501, which their shift-identity
screen classified as assembled. That classification is incorrect: the screen's period sweep
found 44,730 bp, where shift-identity is 0.2745, but the true unit is **42,527 bp**, where
shift-identity is **1.0000** and 391,028 bp are perfectly tandem — and the UCSC `rdnaModel`
track independently covers 97.6% of that region. chr15p is modelled and must be excluded.
With it removed the parent's own spread is **3.7-fold**, consistent with the 2.7-fold measured
here. Identity measured at the wrong period is uninformative, which is why the offset-robust
longest-perfect-run statistic (§1.2) is preferred over a swept identity threshold.

This re-establishes the flat-separation finding on verified-assembled substrate. The
modelled-rDNA regions are also flat (−0.019, +0.024) but at plateau ≈0.028 — 19× lower than
real arrays, and for the trivial reason that a near-perfect tandem is uniform by construction.

### 5.1 Mechanistic constraint

Homogenisation acting locally (unequal crossover between adjacent repeats) predicts distance
decay. Flatness to 4 Mb is inconsistent with purely local exchange and points to
whole-array-scale homogenisation. The measured decay exponent bounds any local-only component:
|slope| ≤ 0.059 over 50 kb–4 Mb in every real array.

---

## 6. DFA: an anti-correlation, correctly interpreted

| stratum | α (100 bp–100 kb) | R² |
|---|---|---|
| **real α-satellite (8)** | **0.186** | 0.885 |
| unique (4) | 0.729 | 0.998 |
| segdup (4) | 0.746 | 0.996 |
| centromeric (3) | 0.769 | 0.997 |
| rDNA MODELLED (2) | 0.889 | 0.994 |

Real satellite sits at α ≈ 0.19, far **below** the 0.5 uncorrelated line, while every other
class shows the canonical α ≈ 0.65–0.77 long-range correlation of human DNA.

**This is not a novel correlation regime.** Synthetic controls (labelled *simulated*
throughout `dfa_synthetic_controls.csv`) fix the interpretation:

| simulated sequence | α |
|---|---|
| i.i.d. random | 0.455 |
| perfect 171 bp tandem | **0.029** |
| 171 bp tandem, 5% per-copy divergence | **0.273** |

The observed satellite value is bracketed by the two tandem simulations. Low α is the DFA
signature of **strong periodicity** — the walk returns to its origin every period, suppressing
fluctuation growth. Reporting α ≈ 0.19 as "long-range anti-correlated DNA" would be a
misreading; it is periodicity, measured by a tool that is not designed to separate the two.
Note also the low R² (0.885) versus 0.99+ elsewhere: the satellite F(n) curve is not a power
law either.

---

## 7. Falsification tests run

| claim | falsification test | outcome |
|---|---|---|
| HOR periods are real biology, not reference artefact | measure the same arrays in NA19240 (independent individual, HiFi/ONT assembly, no modelled arrays) | **survives** — 4/6 arrays give the identical integer monomer count (chr19 340 bp = 2-mer; chr11 850 = 5-mer; chr5 680 = 4-mer; chr20 2,718 vs 2,719 = 16-mer). Binomial p = 8.6×10⁻⁵ vs 5% chance concordance. chr6 (15→18-mer) and chr17 (16→13-mer) differ — known HOR-length polymorphism |
| the exact match set is complete | verify the uncapped enumerator against the user's `compute_dotplot` | **survives** — bit-identical match sets on 5 sub-windows (forward and reverse), see §8 |
| satellite α ≈ 0.19 is a correlation property | simulate perfect and 5%-divergent tandems | **refuted as a correlation claim** — simulations bracket the value; it is periodicity |
| flat separation profile is a set-size artefact | recompute with a consistent bottom-*m* sketch | **survives** — slope 0.0171 vs 0.1372 in segdups |
| flat separation profile is a modelled-sequence artefact | recompute on 8 arrays screened at 0% modelled, longest perfect run ≤ 2.3 units | **survives** — plateau 0.542, 19× higher than modelled regions |
| the 171 bp peak is a spectral artefact | run the detector on random sequence | **survives** — zero peaks on random sequence |

---

## 8. Method note: the reference implementation truncates on real satellite

`compute_dotplot` caps at `MAX_MATCHES = 2,000,000`. Sized from the rDNA pilot, 100 kb looked
safe (0.16× the cap). On **real** HOR arrays it is not:

| region | 20 kb | 50 kb | 100 kb | 100 kb ÷ cap |
|---|---|---|---|---|
| chr19 hor_19_13 | 484,892 | 2,921,040 | 10,234,452 | **5.12×** |
| chr7 hor_7_2 | 356,368 | 2,145,194 | 8,441,268 | **4.22×** |
| chr6 hor_6_1 | 137,094 | 874,004 | 3,346,746 | **1.67×** |
| chr13 rDNA (MODELLED) | 31,088 | 83,792 | 328,222 | 0.16× |
| chr5 unique (CONTROL) | 19,970 | 49,984 | 101,058 | 0.05× |

Truncation is not uniform thinning — the implementation breaks out of the loop over positions
*i*, returning a spatially incomplete wedge, which would bias box-counting silently. An uncapped
enumerator (`matchgeom.py`, exact 62-bit encoding for k=31, no hashing) was written and verified
to produce **bit-identical** match sets wherever the reference does not truncate. The user's
repository was not modified.

Incidentally: at **odd k** a k-mer cannot equal its own reverse complement, so
`MATCH_PALINDROME` is unreachable at k=31 — confirmed empirically (0 palindromes in all cases).

---

## 9. Limitations

- **D_box is not a fractal dimension** and is reported as a scale-dependent descriptor. Its
  value depends on the fit range (0.998–1.282 across ranges); the pre-registered range is
  reported first and all others alongside.
- **8 real arrays** is a small n for the flatness dissociation (p = 0.024, Mann–Whitney). The
  effect size is large (8.6× in slope, 112× in plateau) but the test is nonparametric on n=8 vs 4.
- **DFA α has no bootstrap CI** — it is a single fit per 1 Mb region (n=1 per region); the
  stratum-level spread across regions is reported instead. Its low R² (0.885) in satellite is
  itself evidence the DFA power law does not hold there.
- **Separation profiles reach 4 Mb only in the longest regions**; shorter arrays (0.83–1.5 Mb)
  contribute fewer separation bins, so the flatness fit rests on 4–6 bins per region.
- 4 of 126 sub-windows had < 200 off-diagonal offsets (unique sequence) and were excluded from
  model comparison rather than fitted; this is recorded, not silently dropped.
- **Flatness is not exclusive to satellite at the level of individual regions.** Three
  non-satellite regions also have decay-exponent CIs including zero (chr20 centromeric
  −0.0098 [−0.033, +0.016]; chr1 segdup +0.0166 [−0.073, +0.099]; chr15 rDNA MODELLED +0.0243
  [−0.002, +0.052]). The defensible claim is distributional, not exclusive: **all 8/8** real
  satellite arrays are flat (|slope| ≤ 0.059, CI half-widths ≤ 0.006), whereas non-satellite
  regions are scattered across |slope| 0.010–0.330. Figure 1c is titled accordingly ("Flat in
  all 8 satellite arrays; scattered elsewhere"); the segdup contrast rests on the
  distributional test (Mann–Whitney p = 0.024) and on the 112× plateau difference, not on any
  single region.
- The correlation integral was sampled at 2×10⁶ pairs per sub-window rather than the
  pre-registered 2×10⁷ (amendment A5). Measured effect: ΔD₂ = 0.0076, ~5× inside the bootstrap
  CI half-width and ~20× inside the F3 decision margin; no criterion outcome changes.
- The streaming geometry is bounded well below the full pair set but is **not** constant-memory:
  the per-ε box-key accumulators grow with the number of distinct occupied boxes (peak ~3.7 GB
  on the densest 100 kb HOR sub-window). The module docstring now states this precisely.
- The modelled-sequence screen is k-mer-*assisted*, not end-to-end k-mer-free: stage 1 locates
  a candidate period using k=31 exact matches, and only the verdict statistic (Hamming identity)
  is aligner- and k-mer-free. A wrong period yields low identity and hence an "assembled" call,
  so the k-mer stage cannot manufacture a MODELLED verdict — but the independence claim is
  scoped to the comparison, not the period search.
- The comb-period estimator returns one dominant period per region; arrays with two comparable
  HOR variants would be represented by only the stronger.
- Modelled-rDNA statistics describe **the model**, not the genome, and are labelled MODELLED in
  every table, axis and caption.

---

## 10. Files

| file | contents |
|---|---|
| `SCALING_SPEC.md` | pre-registration (§1–7), 4 amendments with the measurements forcing them (§8), results vs criteria (§9) |
| `scaling_measurements.csv` | 244 rows: region × method × parameter, with CI, CI method, n, n-unit, GoF |
| `model_comparison.csv` | 610 rows: 5 models × 122 sub-windows, negloglik/AIC/BIC/ΔBIC/params |
| `prereg_verdicts.csv` | F1–F4, H1–H2 evaluation per stratum |
| `modelled_sequence_screen.csv`, `perfect_tandem_runs.csv` | artefact screen, both statistics |
| `na19240_hor_screen.csv`, `hor_period_replication.csv` | cross-individual falsification test |
| `offset_ladder_periods.csv`, `spectral_peaks.csv` | characteristic scales at 1 bp resolution |
| `dfa_results.csv`, `dfa_synthetic_controls.csv` | DFA plus the *simulated* interpretive controls |
| `separation_flatness.csv`, `tile_size_sweep.csv` | flatness fits; 3 estimators × 5 tile sizes × 4 m values |
| `estimator_validation.csv` | the identical-sequence test that killed the random-subset statistic |
| `dotplot_implementation_validation.csv`, `truncation_measurement.csv` | equivalence to the user's code, and where it truncates |
| `scaling_code.tar.gz` | all analysis modules |
