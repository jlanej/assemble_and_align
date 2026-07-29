# Pre-registration addendum — correlation length and mechanism discrimination

Written **before** any separation-resolved measurement on real arrays in this
track. Prompted by the parent's finding that fixed-cardinality similarity in
chr13:5,780,001-9,340,000 is flat from 50 kb to 4 Mb (0.00645 / 0.00642 /
0.00643), i.e. no distance decay across ~1.9 decades.

## Why this is a mechanism test, not just a scaling test

Homogenisation processes have a spatial reach, and reach is measurable as a
correlation length. Unequal crossing-over and gene conversion act between
*adjacent or nearby* repeat copies; if that is the whole story, similarity must
decay with genomic separation and the array must have a finite correlation
length. A process that replaces or homogenises the array as a unit — array-wide
amplification, saltatory replacement, or exchange between distant copies — leaves
no characteristic length. So flatness versus decay discriminates *local* from
*long-range* homogenisation, which is exactly the discrimination my P5 result
could not make.

## The statistic

My existing spectrum already contains the separation profile: `A(d)` at
separation `d` *is* similarity at that separation. Read at the array's own HOR
harmonics `d = j·P̂`, the envelope `A(j·P̂)` versus `j·P̂` is a distance-decay
profile of the *phase-locked periodic* component, measured with a
size-independent statistic. This is a different observable from the parent's
fixed-cardinality Jaccard, which measures overall k-mer set overlap; the two need
not agree, and any disagreement is itself informative.

Implementation: exact match probability at an arbitrary set of lags, O(n) per lag,
with the valid-pair denominator computed per lag from the same validity mask.

## Predictions

**P7 (flatness of the harmonic envelope).** Fit
`log10 A(j·P̂) = a + b · log10(j·P̂)` over separations 50 kb to 2 Mb. Registered
prediction: satellite alpha arrays are statistically flat, `|b| < 0.15` with a
95% CI including zero, in a majority of arrays tested. Falsified if a majority
show `b < −0.3` with CI excluding zero. I will report the fitted `b` with a
bootstrap CI and an explicit upper bound on any decay exponent, for every array,
whichever way it comes out.

**P8 (mechanism discrimination).** If P7 holds (flat), then purely local
homogenisation acting only between neighbouring repeats is **excluded** as the
sole organiser, because it predicts decay. If instead a finite correlation length
`ξ` is found, local homogenisation is supported and `ξ` estimates its reach.
Registered in advance: I will not treat flatness as *proof* of long-range
exchange, because a third possibility — an array assembled from near-identical
copies of a single ancestral unit with little subsequent divergence anywhere —
also predicts flatness. Distinguishing that requires the position profile (below).

**P9 (reconciliation with the centre-high profile — the honest tension).** My P5
result says homogeneity varies with *position*: interior high, both edges ~3-fold
lower. Pooling pairs at fixed separation, large separations are geometrically
forced to involve at least one near-edge tile, so a centre-high position profile
*implies* some pooled decay. Flatness and centre-high are therefore in tension
unless the implied decay is small. Test stated in advance: from the measured
decile profile, compute the *implied* pooled decay exponent `b_pred` by averaging
the position profile over all tile pairs at each separation, then compare it to
the observed `b_obs`. Registered prediction: `|b_pred| < 0.2`, so the two
findings are compatible. **Falsified if `b_pred` is large (say `< −0.4`) while
`b_obs ≈ 0`** — that would mean the position and separation statistics are
mutually inconsistent and at least one of my P5 or this envelope measurement is
wrong. I commit to reporting that outcome as a contradiction rather than
reconciling it post hoc.

**P10 (the ~50 kb knee).** The parent's profile drops over the first ~50 kb then
flattens. If that knee is the array's internal repeat-block scale it should be an
integer multiple of the HOR unit. Registered test: express 50 kb in monomer units
(50,000 / 170.008 ≈ 294 monomers) and in HOR units for each array, and check
against HOR and array-domain sizes in the literature already retrieved. Prediction:
the knee corresponds to tens of HOR copies, not to one HOR unit, i.e. it is an
array-block scale rather than the repeat period itself. This is a weak prediction
and will be reported as descriptive unless it lands cleanly.

## Controls committed to in advance

- The matched CONFIDENT control chr5:114,920,001-118,480,000 must show no
  measurable harmonic signal; if it shows a flat envelope at an appreciable level,
  the flatness result is a property of the method and not of satellite arrays.
- Randomised control: the same envelope fit on within-array shuffled sequence,
  which destroys order while preserving composition, must give A at background.
- Every region reports N-fraction, and the satellite family of each region is
  named from annotation rather than assumed.
