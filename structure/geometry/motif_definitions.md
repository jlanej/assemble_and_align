# Operational definitions of the structural motif classes

All definitions are computed from a **tile x tile self-similarity matrix** and use **no aligner**
and no reference-to-reference comparison. Every threshold below was fixed *a priori* before the
regions were classified, and every descriptor is evaluated at a **single fixed tile size**
(2 kb) so that none of them can be driven by the tile-size / k-mer-set-size confound that
invalidates the raw mean-Jaccard-versus-tile-size relation.

## The underlying matrix

For a region of sequence, tile it into non-overlapping windows of `tile` bp (default 2,000).
For tile *i* let `F_i` be the set of **non-canonical** forward 20-mer codes it contains, and let
`R_i` be the set of forward 20-mer codes of its reverse complement. Then

* **Forward (direct-repeat) similarity** `J_fwd(i,j) = |F_i ∩ F_j| / |F_i ∪ F_j|`
* **Reverse-complement (inverted-repeat) similarity** `J_rc(i,j) = |F_i ∩ R_j| / |F_i ∪ R_j|`

Non-canonical k-mers are required: canonical codes (min of a k-mer and its reverse complement)
collapse the two strands by construction and therefore *cannot* express inverted-repeat
structure. Windows containing any non-ACGT character contribute no k-mer, and per-tile
N-fraction is reported for every region.

`k = 20` is the primary setting. `k = 12` saturates on the most homogeneous arrays
(fraction of tile pairs above J>0.3 reaches 0.997, leaving no dynamic range to resolve internal
structure); `k = 31` is reported as a stability check.

Throughout, *off-diagonal* means tile pairs separated by more than one tile, so the trivial
self-match and its immediate neighbours are excluded from every statistic.

## Descriptors

| Descriptor | Definition |
|---|---|
| `mean_off` | mean `J_fwd` over off-diagonal tile pairs |
| `frac_hi` | fraction of off-diagonal pairs with `J_fwd > 0.30` |
| `frac_plateau` | fraction of off-diagonal pairs with `J_fwd > 0.60` |
| `rc_frac_hi` | fraction of off-diagonal pairs with `J_rc > 0.30` |
| `gradient_r` | Spearman rho between `J_fwd` and genomic separation, over pairs with `J_fwd > 0.05` |
| `band_frac` | of all cells with `J_fwd > 0.30`, the fraction lying in runs of >= 5 consecutive high cells along a *constant diagonal offset* |
| `largest_block_frac` | size of the largest connected component of tiles linked by `J_fwd > 0.30`, divided by the number of tiles |
| `p(d)` | mean `J_fwd` at diagonal offset *d* — the decay profile |

## The classification cascade

Applied in order; the first matching rule assigns the class.

1. **FLAT_NONREPETITIVE** — `mean_off < 0.01` **and** `frac_hi < 0.005`.
   No internal repeat structure at this scale. *This is the class of every matched confident
   control (58/58).*
2. **INVERTED_REPEAT** — `rc_frac_hi >= 0.01`.
   Reverse-complement similarity is present at a level forward-only analysis would miss.
   Appears as an anti-diagonal "X" in the RC map.
3. **BANDED_DISPERSED** — `frac_hi < 0.05` **and** `band_frac >= 0.50`.
   High similarity is *rare* but what exists is organised into long off-diagonal bands at fixed
   offsets: a dispersed repeat family rather than a contiguous array.
4. **WEAK_DIFFUSE** — `frac_hi < 0.05` and `band_frac < 0.50`. Sparse, unorganised similarity.
5. **GRADED_DECAY** — `gradient_r <= -0.30`.
   Similarity falls monotonically with genomic separation: nearby copies resemble each other more
   than distant ones, the signature expected of an array whose copies diverge with distance from
   a homogenisation centre.
6. **BLOCK_MOSAIC** — `largest_block_frac < 0.90`.
   Several internally-similar blocks that are *not* all mutually similar — a mosaic of distinct
   sub-arrays.
7. **HOMOGENISED_PLATEAU** — `frac_plateau >= 0.25`.
   A quarter or more of all tile pairs exceed J>0.6 with no decay: an array whose copies are
   nearly interchangeable regardless of separation.
8. **UNIFORM_MODERATE** — everything else. Widespread moderate similarity forming one connected
   block, without a plateau.

## Independent spectral descriptors (tiling-free)

Two measurements use **no tiling at all**, so they cannot inherit any tile-size artefact.

* **Identity spectrum** `I(d)` = fraction of positions *i* at which base *i* equals base *i+d*,
  computed by FFT autocorrelation over ACGT indicator vectors. It is normalised against its own
  **composition baseline** `sum_b f_b^2` (0.25 for uniform composition), which matters because
  satellite composition is strongly skewed — the chr13p array has AT-fraction 0.784 and a
  baseline of 0.345, not 0.25.
* **Monomer period** — the fundamental of `I(d)` found by harmonic-comb scoring over four
  harmonics. Harmonic-comb scoring suffers octave ambiguity (a true period *P* also scores at
  2P, 3P, ...), so the **smallest** period within 85% of the maximum score is taken. Validated
  on a synthetic 171-bp array with 4.7% per-monomer divergence: recovers 171 bp, and on a
  synthetic 12-monomer higher-order repeat recovers monomer 171 bp with the HOR at rung 12
  (2,052 bp) at I = 1.000 against I = 0.929 for the monomer.
* A region is called **periodic** only if the comb score is >= 5 robust SDs **and** the peak is
  *sharp* (`I(P)` exceeds the median of its +/-6 bp neighbourhood by >= 0.02). The sharpness
  requirement is necessary: without it, broad short-range correlation produces a spurious
  detection pinned at the search floor. A period floor of 30 bp is used because a 4-29 bp
  (short-tandem-repeat) tier is detected in 55/58 confident controls and is therefore not
  discriminative.

## Assembly-artefact flag

`exact_tandem_artefact` is set when a region contains a tandem unit >= 10 kb whose consecutive
copies are **bit-for-bit identical** over more than 5% of the region. Perfect identity over tens
of kb is not biologically plausible for a diverged repeat array and indicates
model-based/consensus-filled reference sequence rather than assembled sequence. Four of 179
surveyed regions are flagged, all satellite, with units of 43,376-46,970 bp. Statistics
sensitive to this are reported both with and without the flagged zones.


## Distribution of similarity across separations

`unif_ratio` = frac(J>0.30) among tile pairs in the **far** half of the separation range, divided by
the same fraction in the **near** half. A value near 1.0 means high similarity is spread uniformly
over all separations — the array has no characteristic correlation length. A value well below 1.0
means similarity is concentrated near the diagonal. Computed only where frac(J>0.30) in the near
half exceeds 0.01, so the ratio is not a division by noise; regions below that are left blank.
Reported in `structural_taxonomy.csv` as `unif_ratio`, `frac_hi_near`, `frac_hi_far`.

## A note on what the coarse and exact methods each see

The coarse matrix and exact k=31 matching are **not** in a superset relation in either direction.
At and above J>0.20 the coarse call is a strict subset of tile pairs containing an exact 31-mer
match (precision 1.000, zero false positives), so it flags fewer cells than exact matching. Below
that threshold the containment reverses: cells appear with coarse similarity and no exact match at
all. The two agree strongly in **rank** (AUC 0.969 forward; 0.982 for the reverse-complement branch
validated on a genuine inverted repeat) while differing in coverage. The coarse method's warrant is
that its high calls are never spurious and its ranking is reliable, not that it is more sensitive.
