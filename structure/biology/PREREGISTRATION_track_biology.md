# Pre-registration — comparative structure and mechanism track

Written **before any period-spectrum measurement on real alpha-satellite
arrays**. Time-ordered against the analysis log: the structural engine was
validated on synthetic and random sequence only (exact agreement with brute
force; zero false periodicity on random sequence; period estimate invariant
across a 9x length range) before this file was written.

**Correction, added after review — one threshold here was not blind.** The
per-chromosome array-*length* table was computed and printed two cells before
this file was written, so at the time of writing I had already seen the array
lengths for all 14 trios. The P3 threshold `median CV(length) > 0.15` was
therefore chosen with those lengths visible and must not be read as a blind
pre-registration. I had not computed any CV at that point, and no structural
measurement (period, homogeneity, spectrum) on real sequence existed yet, so
every other threshold in this file — P1, P2, P4, P5, P6 — was set without
sight of the quantity it constrains. Two consequences are reported in the
results rather than hidden: P3's length-CV threshold was missed anyway
(measured 0.1445 against the > 0.15 written here), and P3 is reported as
partial support only, with its paired test non-significant at p = 0.148.

## Statistic

For a sequence, the **forward k-mer period spectrum**

    A(d) = P[ kmer(i) == kmer(i+d) ],  d = 1..D

with exact counting over all valid positions. `A(d)` is a probability, so it
is invariant to region length by construction. This choice is forced: the
parent's fixed-cardinality control showed that mean tile-Jaccard rises with
tile size mainly because k-mer set cardinality rises with tile size, so any
descriptor whose value depends on how much sequence was analysed is
inadmissible for a scaling or conservation claim.

Primary derived quantities, all size-independent:
- `P_hat` = argmax over d in [500, D] of A(d) — the dominant long period.
- `A_max` = A(P_hat) — array homogeneity at that period.
- `mono_ratio` = A(171)/A(P_hat) — monomer-level vs HOR-level order.
- `harmonic_frac` = share of spectral mass at integer multiples of `P_hat`.

## Predictions

**P1 (positive control against known biology).** Active alpha-satellite HOR
arrays will show A(d) peaks at *integer multiples of 171 bp*, and `P_hat` will
be an integer multiple of 171 within +/- 10 bp. Falsified if fewer than 10 of
14 chromosomes give `P_hat mod 171` within +/- 10 bp of 0. This is a control,
not a discovery: the 171 bp monomer and the n-mer HOR organisation are
established, so failure here means the method is broken.

**P2 (structural conservation).** For a given chromosome, `P_hat` will agree
between CHM13 and both NA19240 haplotypes to within one monomer (+/- 171 bp).
Falsified if more than 3 of 14 chromosomes disagree by more than one monomer.

**P3 (length varies, structure does not).** Array length across the three
assemblies will have a coefficient of variation substantially larger than that
of `P_hat`. Quantitative prediction stated in advance: median per-chromosome
CV(length) > 0.15 and median CV(P_hat) < 0.02. This is the copy-number
variation picture.

**P4 (ancestry clustering — explicitly NOT assumed).** The parent brief calls
mat/pat clustering "the expected pattern". I record a different prior: the
maternal and paternal haplotypes of one individual are two independent draws
from the population, so descent gives *no* reason for them to cluster against
a third genome. They would cluster only if satellite architecture carries a
population/ancestry signal (NA19240 is Yoruba; CHM13 is a European-ancestry
hydatidiform mole). I therefore treat "mat and pat are structurally closer to
each other than either is to CHM13" as a *hypothesis about an ancestry effect*,
not a null expectation. Test: paired comparison of spectral distance
d(mat,pat) against mean[d(mat,CHM13), d(pat,CHM13)] across chromosomes,
one-sided Wilcoxon signed-rank. A null result here is a real result and will be
reported as such.

**P5 (mechanism — homogenisation vs age stratification).** Two mechanisms make
opposite predictions about the *spatial* profile of homogeneity within an array:
- *Unequal crossing over / gene conversion homogenising the array* predicts
  homogeneity highest in the array interior and decaying toward the edges
  (recombination acts within the array; edges exchange with flanking
  non-satellite sequence).
- *Age stratification with a young active core* predicts a monotone gradient
  from one side, not a symmetric centre-high profile.
Test: split each array into deciles, compute `A_max` per decile, fit both a
symmetric quadratic (centre-high) and a monotone linear model, compare by AIC
and by bootstrap over deciles. Prediction registered in advance: if
homogenisation dominates, the quadratic wins with a negative curvature
coefficient in a majority of arrays.

**P6 (inter-chromosomal sharing in acrocentrics).** The prior phase found
between-chromosome degeneracy concentrated in acrocentric short arms. Prediction:
in NA19240, acrocentric-derived satellite contigs will share dominant periods
with each other more often than non-acrocentric chromosomes do. Caveat recorded
in advance: NA19240 has **no chromosome-scale acrocentric contigs** in either
haplotype (verified: mat has 15 chromosome-scale contigs, pat 14, none of
chr13/14/15/21/22), so this test must run on `*_random` unplaced contigs and
will be weaker. If it cannot be run cleanly, that is reported as a limitation,
not worked around.

## Falsification commitments

- Any assembly-side structural difference will be checked against the
  assembly's own gap and satellite annotation, and against the *other*
  haplotype as an internal control, before being called biological.
- N-fraction is reported for every region analysed. Regions with
  N-fraction > 0.01 are flagged.
- No threshold used for a reported performance number is tuned on the data
  that number is computed from.
- Where CHM13 and NA19240 differ, collapse or mis-assembly in NA19240 is
  named as an alternative explanation that this design cannot exclude.
