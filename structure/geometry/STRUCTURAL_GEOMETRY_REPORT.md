# The visual geometry of alignment-degenerate sequence

## A structural taxonomy of the human genome's irreducible regions, derived without an aligner

---

## 1. Summary

Four prior phases of this programme described the genome's alignment-degenerate regions
**extrinsically** — by how tools behave on them. This phase describes them **intrinsically**:
what the sequence *is*, geometrically, measured by self-comparison that uses no aligner and no
reference-to-reference mapping.

The headline results:

1. **Six geometric motif classes** account for the structure of all 179 surveyed regions, each
   defined by a threshold computable directly from a tile x tile self-similarity matrix.
2. The **structural description recovers the alignment-based one**: every one of 86 satellite-context
   irreducible regions is structurally non-flat, and every one of 58 length-matched confident
   controls is structurally flat (100%/100%; Fisher exact p = 1.7e-25; bias-corrected Cramér's V
   = 0.694 against degeneracy class, n = 179).
3. **Monomer-scale periodicity is the discriminating property**, present in 83/86 (96.5%,
   Wilson 95% CI 90.1-98.8%) irreducible satellite regions and 0/58 (0.0%, 0.0-6.2%) controls.
4. **All ten acrocentric short-arm pairs share near-identical megabase blocks** (max between-arm
   tile-pair Jaccard 0.979), which is the direct visual explanation of the prior phase's
   inter-chromosomal degeneracy result. The finding survives removal of assembly-modelled zones.
5. **We do not claim fractality.** Similarity is very nearly *flat* with genomic separation
   (median decay exponent 0.029, bootstrap 95% CI 0.014-0.048), a constant model is preferred
   outright in 27/121 regions, and the correct description is a **discrete repeat hierarchy** with
   a small number of scales — not scale-invariance. Section 5 states this negative in full.
6. **We found and localised a reference-assembly artefact**: four surveyed regions contain a
   43-47 kb tandem unit whose consecutive copies are **bit-for-bit identical** across up to
   3.33 Mb, including 91% of the pilot region used earlier in this programme.

---

## 2. Methods

### 2.1 Coordinate and data conventions, verified not assumed

`samtools faidx` region strings are **1-based, inclusive**. Verified: `chr1:10001-10010` returns
exactly 10 bases, and the concatenation of `chr13:5780001-5780100` with `chr13:5780101-5780200`
is byte-identical to `chr13:5780001-5780200`. All prior-phase window coordinates are BED-style
0-based half-open, so every region string is emitted as `chrom:start+1-end`.

The user's `extract_sequence` docstring states that non-ACGT characters are removed; **the code
does not do this** — it only upper-cases and strips newlines, so N is retained. This is the
desirable behaviour here (it preserves coordinates), but it means N must be handled downstream.
N-fraction is therefore reported for every region analysed, and every k-mer window containing a
non-ACGT character is dropped rather than silently encoded.

All sequence is T2T-CHM13v2.0 (`hs1.fa.bgz`).

### 2.2 Strand-separated coarse-grained self-similarity

A region is tiled into non-overlapping windows. For tile *i*, `F_i` is the set of **non-canonical**
forward *k*-mer integer codes and `R_i` the same for its reverse complement. Two matrices are
computed by sparse incidence-matrix product over a shared code universe:

* `J_fwd(i,j) = |F_i ∩ F_j| / |F_i ∪ F_j|` — direct-repeat similarity
* `J_rc(i,j)  = |F_i ∩ R_j| / |F_i ∪ R_j|` — inverted-repeat similarity

Non-canonical codes are **required**: canonical codes (min of a k-mer and its reverse complement)
collapse the two strands by construction and cannot express inverted repeats. This is a deliberate
departure from the parent's canonical-k-mer routine, and it is why inverted-repeat structure is
detectable here at all.

**Known-answer validation.** A synthetic perfect 171-bp tandem array returns mean off-diagonal
`J_fwd` = 1.0000. A synthetic perfect inverted repeat returns cross-block `J_fwd` = 0.0002 and
cross-block `J_rc` = 0.2000 — the latter is exactly 1/5, the anti-diagonal fraction of a 5x5 tile
block, confirming the strand bookkeeping is correct rather than merely non-zero. Random sequence
returns 0.000031.

**Agreement with the parent's implementation.** Reproducing the parent's canonical-k-mer pilot on
chr13:5,780,001-9,340,000 gives mean off-diagonal Jaccard 0.0181 / 0.0297 / 0.0477 / 0.1024 /
0.1814 / 0.3449 at tile 500 bp / 1 / 2 / 5 / 10 / 20 kb, against the parent's 0.0182 / 0.0297 /
0.0477 / 0.1023 / 0.1805 / 0.3413 — agreement to 3-4 decimal places by an independently written
routine.

### 2.3 Licensing the coarse method against exact base-resolution matching

The user's exact k=31 `compute_dotplot` and the coarse method were both computed on
chr13:6,000,001-6,100,000 (100 kb, N-free; 328,856 exact matches in 0.17 s, `truncated=False`).
Exact match points were rasterised onto the identical 1-kb tile grid and the two matrices compared
over 9,702 off-diagonal cells:

Of 9,702 off-diagonal cells, 1,084 contain at least one exact 31-mer match. Coarse Jaccard ranks
those cells above the rest at **AUC 0.9689** (Spearman rho 0.577).

Coverage, however, is threshold-dependent, and the two methods are **not** in a superset relation
in either direction:

| coarse threshold | cells called | precision | recall |
|---|---|---|---|
| J>0.02 | 766 | 0.885 | 0.625 |
| J>0.05 | 522 | 0.931 | 0.448 |
| J>0.10 | 436 | 0.954 | 0.384 |
| J>0.20 | 260 | 1.000 | 0.240 |
| J>0.30 | 198 | 1.000 | 0.183 |
| J>0.50 | 128 | 1.000 | 0.118 |

At and above J>0.20 the coarse call is a strict **subset** of the exact-match cells — precision is
1.000 because there are zero false positives, so at the operating threshold the coarse map flags
*fewer* cells (198) than exact matching does (1,084), not more. Below that threshold the
containment breaks in the other direction: at J>0.05, 36 cells carry coarse signal with no exact
31-mer match at all, and 29.0% of no-exact-match cells have some non-zero coarse similarity. So
each method sees things the other misses, and the honest statement is the one the numbers support:
**the two measurements agree strongly in rank order (AUC 0.969) while disagreeing in coverage.**
What licenses the coarse method at megabase scale is that its high-similarity calls are
never spurious (precision 1.000 at the threshold used throughout) and that it ranks true
similarity reliably — not that it is uniformly more sensitive.

The reverse-complement column of this comparison is **uninformative** and is not quoted as
validation: no cell in this forward-repeat region reaches J_rc>0.30 (maximum J_rc = 0.0433), so
precision is undefined and recall is 0.000 there. The RC threshold is instead validated on a
region that actually contains an inverted repeat (§2.3.1).

### 2.3.1 Validating the reverse-complement threshold where inverted repeats actually exist

The RC branch cannot be validated in a forward-repeat region. The inverted-repeat exemplar
chr1:123,950,001-124,550,000 places its strongest RC signal between two blocks **598 kb apart**, a
separation no single self-window of tractable size can contain, so the two blocks were compared
directly (`compute_dotplot` accepts two sequences): chr1:123,950,001-123,970,000 versus
chr1:124,548,001-124,568,000, both N-free, `truncated=False`.

Exact k=31 matching between the blocks returns **258,325 reverse-complement matches and zero
forward matches** — an unambiguous inverted repeat. Against that ground truth, at 500-bp tiles
over 1,600 cells: **AUC 0.9820**, and at J_rc>0.30 precision **1.000** with recall 0.404. The RC
branch and its threshold are therefore validated on material where the signal exists.

An earlier attempt at this check hit `MAX_MATCHES` (`truncated=True`, 2,000,000 matches) on a
100-kb self-window; per the flag's contract the window was reduced until the comparison was
complete rather than reporting a truncated result.

### 2.4 Choice of k, and a saturation check

k=12 **saturates**: on the most homogeneous arrays the fraction of tile pairs above J>0.3 reaches
0.997 and the interquartile range of off-diagonal J collapses, leaving no dynamic range in which
to resolve internal structure. k=20 is therefore primary and k=31 is reported as a stability
check. Motif assignments agree between k=20 and k=31 at Cohen's kappa = 0.785 (85.5% of 179
regions), and the structured-versus-flat distinction that carries the main claim is **perfectly
stable** (179/179, kappa = 1.000).

### 2.5 Tiling-free spectral measurement

Because every tile-based statistic is exposed to the set-size confound, two measurements use no
tiling at all. The **identity spectrum** `I(d)` is the fraction of positions *i* at which base *i*
equals base *i+d*, computed by FFT autocorrelation of ACGT indicator vectors, and normalised
against its own **composition baseline** `Σ_b f_b²`. That normalisation is not cosmetic: the
chr13p array has AT-fraction 0.784 and a baseline of 0.345, so an unnormalised spectrum would
report large "similarity" that is pure base composition.

The **monomer period** is the fundamental of `I(d)` by four-harmonic comb scoring. Harmonic combs
suffer octave ambiguity — a true period *P* also scores at 2P, 3P — so the smallest period within
85% of the maximum score is taken. Validated on a synthetic 171-bp array with 4.7% per-monomer
divergence (recovers 171 bp) and on a synthetic 12-monomer higher-order repeat (recovers monomer
171 bp at I=0.929 with the HOR at rung 12, 2,052 bp, at I=1.000).

Two floors were needed. A 4-29 bp short-tandem-repeat tier is detected in 55/58 confident
controls and is thus **not discriminative**, so the monomer search floor is 30 bp. Separately, a
period pinned exactly at the floor with smooth monotonic decay around it is broad short-range
correlation, not a discrete period; a **sharpness** criterion (`I(P)` exceeding the median of its
±6 bp neighbourhood by ≥0.02) removes those. Nine such cases were caught and reclassified.

### 2.6 Survey design

179 regions: all 86 satellite-context irreducible runs ≥200 kb, 22 centromeric, 12 segmental-
duplication and 1 unique-context irreducible run ≥50 kb, and **58 length-matched confident
controls** drawn from contiguous runs of RESOLVED, unique-context windows, matched to the target
length distribution. Descriptors are computed at a single fixed tile size of 2 kb.

### 2.7 Nulls

The **within-tile shuffled null** permutes bases inside each tile, preserving composition and
preserving k-mer-set-size growth while destroying sequence order. At k=20 this null is
≈1e-7 in satellite and ≈1e-9 in controls, i.e. below the resolution at which a ratio is
well-conditioned (a single shared 20-mer between one tile pair already gives 6.4e-9). Ratios
against this null are therefore quoted at **k=12**, where it is measurable, and k=20 is used only
for structure. This avoids exactly the class of bug in which a pooled statistic is dominated by a
near-zero or sentinel denominator.

---

## 3. Results

### 3.1 Six geometric motifs

![Motif gallery]({{artifact:art_ce6e132b-abdc-4b8d-9288-8b1f54cbb5ae}})

**Figure 1.** One exemplar per motif class, all on an identical colour scale, each annotated with
its operational definition (grey line beneath the title) and its genomic location. Panel e is the
reverse-complement map; all others are forward. Full definitions in `motif_definitions.md`.

Class frequencies among the 121 irreducible regions, with Wilson 95% intervals:

| Motif | n/121 | frequency | Wilson 95% CI |
|---|---|---|---|
| Homogenised plateau | 41 | 0.339 | 0.261-0.427 |
| Uniform moderate | 37 | 0.306 | 0.231-0.393 |
| Flat non-repetitive | 29 | 0.240 | 0.172-0.323 |
| Graded decay | 8 | 0.066 | 0.034-0.125 |
| Banded dispersed | 4 | 0.033 | 0.013-0.082 |
| Inverted repeat | 2 | 0.017 | 0.005-0.058 |

All 58 confident controls are flat non-repetitive (1.000, Wilson 0.938-1.000).

### 3.2 The structural taxonomy recovers the alignment-based one

Cross-tabulating the alignment-free motif class against the prior phase's alignment-derived
labels:

* against degeneracy class (irreducible vs confident): **bias-corrected Cramér's V = 0.694**,
  chi-squared = 90.7, AMI = 0.323, n = 179
* against prior-phase context (satellite / centromeric / segdup / unique): **V = 0.548**,
  AMI = 0.523, n = 179

Collapsed to a binary structured-versus-flat call:

* sensitivity (structured given irreducible) = 92/121 = **0.760** (Wilson 0.677-0.828)
* specificity (flat given confident) = 58/58 = **1.000** (Wilson 0.938-1.000)
* Fisher exact p = 1.7e-25

Restricted to satellite context the correspondence is **exact**: 86/86 irreducible satellite
regions are structured and 58/58 controls are flat.

This is association, not causation. The honest reading is that an alignment-free geometric
description of the sequence and an alignment-derived description of tool behaviour are two views
of one underlying property; the structural view is the more primitive of the two because it does
not require a tool.

### 3.3 A clean negative: 22/22 centromeric irreducible regions are internally flat

Every centromeric-context irreducible region classifies as flat non-repetitive, as do 6/12
segdup-context regions. These regions are alignment-degenerate while containing **no internal
repeat structure at all**. Their degeneracy cannot be a property of their own internal geometry
and must arise from similarity to sequence *elsewhere*. This is a genuine dissociation between the
two descriptions and it is why the sensitivity in §3.2 is 0.760 rather than 1.000 — the shortfall
is not noise, it is a structurally distinct mechanism.

### 3.4 Monomer periodicity is the satellite-specific signature

| Group | periodic | n | rate | Wilson 95% CI |
|---|---|---|---|---|
| irreducible, satellite | 83 | 86 | 0.965 | 0.901-0.988 |
| irreducible, centromeric | 2 | 22 | 0.091 | 0.025-0.283 |
| irreducible, segdup | 1 | 12 | 0.083 | 0.015-0.354 |
| confident controls | 0 | 58 | 0.000 | 0.000-0.062 |

Excluding the four assembly-artefact regions of §3.6 the satellite rate is 79/82 = 0.963.

Detected periods are not arbitrary. Of 79 regions with a measured monomer period, **63 (79.7%)**
lie within 5% of an integer multiple of 171 bp — the alpha-satellite monomer — with harmonic
numbers concentrated at h = 2, 5, 8, 12 and 16, consistent with defined higher-order repeat unit
sizes. Against a null of periods drawn uniformly over the observed range (20,000 resamples), the
normalised RMS distance to a 171-bp lattice is 0.2244 observed versus 0.2902 expected
(2.5-97.5% null range 0.2607-0.3182; empirical p < 5e-5, z = -4.52).

A second family of 16 regions sits at 84 bp on chr13p and the chr3 pericentromere. Direct
inspection shows `I(42) = 0.797` exceeding `I(84) = 0.767`, so the true fundamental in this family
is **42 bp** and the 84-bp assignment was an artefact of the 50-bp search floor in an earlier pass
— a caution recorded here because it is the kind of error that survives into a result if the
spectrum is not inspected directly. These are AT-rich (AT-fraction 0.784, baseline 0.345),
consistent with human satellite 1 rather than alpha satellite.

### 3.5 All ten acrocentric short-arm pairs share megabase blocks

![Acrocentric cross-comparison]({{artifact:art_d9047eeb-626b-40bf-a694-8c4e8e17e380}})

**Figure 2.** (a) All five acrocentric short arms tiled at 10 kb and cross-compared in one
5,800 x 5,800 matrix. Bright patches **off** the block diagonal are structure shared *between*
different chromosomes. (b) Percent of tile pairs above J>0.3 for each arm pair; the within-arm
diagonal is a different condition and is greyed out and excluded from the colour scale. All five
arms are N-free, so no cell is a gap artefact.

Every one of the 10 between-arm pairs contains at least one tile pair at J>0.60, with a maximum
between-arm tile-pair Jaccard of **0.979**. This is the visual explanation of the prior phase's
finding that 39.6% of tied acrocentric windows have a competing placement on a *different*
chromosome (odds ratio 58.7): the competing placements exist because the sequence is genuinely
near-identical between chromosomes.

Three falsification tests were run:

1. **Composition-matched shuffling.** chr13p x chr21p, 150 x 150 tiles: observed mean J = 0.0216
   versus 8.7e-8 shuffled, a ratio of 2.5e5. Not a compositional effect.
2. **Cross-chromosome control.** Two length-matched confident unique regions on chr14 and chr3:
   mean J = 0.000905, and **zero** tile pairs above J>0.3.
3. **Localisation.** If the signal were a low-complexity artefact it would be spread uniformly.
   Instead the J>0.60 pairs occupy specific coordinate bands — 33.0% of chr13p tiles and 35.9% of
   chr21p tiles — i.e. discrete homologous blocks.

### 3.6 An assembly artefact, found by looking at the geometry

![Validation and artefact]({{artifact:art_c6a61e30-5a13-4aee-84ef-2dba55fa24ee}})

**Figure 4.** (a) Coarse-versus-exact agreement, 9,702 off-diagonal cells. (b) Periodicity
detection rates with Wilson intervals. (c) Motif frequencies with Wilson intervals. (d) The
identity spectrum of chr13p reaching **exactly 1.000** at 46,970 bp and every multiple.
(e) Between-arm similarity before and after excluding the modelled zones.

While measuring the scale ladder, the diagonal profile showed a sharp 47-kb superperiod. The
tiling-free identity spectrum independently placed peaks at **46,970 bp and 93,940 bp
(= 2 x 46,970)** with `I(d) = 1.0000` — perfect identity, not diverged repetition. Direct string
comparison confirms consecutive 46,970-bp blocks are **bit-for-bit identical, Hamming distance 0**.

The zone spans chr13:5,780,001-9,114,870, i.e. **3.33 Mb, 91% of the region** used as the pilot
in the earlier phase of this programme. Scanning all 179 regions finds four affected, all
satellite, with units of 43,376 / 44,272 / 44,787 / 46,970 bp on chr22p / chr14p / chr21p /
chr13p. All are GC-rich (0.574-0.584) and 43-47 kb is the size of the human rDNA repeat unit;
CHM13's rDNA arrays are model-based rather than assembled. Perfect identity over tens of kb is not
biologically plausible for a diverged array, so these are **reference construction, not biology**.

Two consequences, both reported rather than hidden:

* The **acrocentric result survives.** After excluding these zones (531/5,800 tiles, 9.2%), all
  10/10 arm pairs still contain a tile pair at J>0.60. The *magnitude* was inflated up to
  11-fold (chr13p-chr21p: 2.16% to 0.19% of pairs above J>0.3), so magnitudes are quoted both
  ways and the qualitative claim rests on the cleaned numbers.
* The **parent's order-versus-composition conclusion survives.** Observed/shuffled-null ratios at
  k=12, tile 2 kb: pilot region with the artefact zone included 126x, with it **removed 145x**,
  clean chr15p satellite 181x, clean chr7 plateau 8,096x, confident control 6x. The 88-167x
  excess reported by the parent is not an artefact of the modelled zone.

Every affected region is flagged in `structural_taxonomy.csv` (`exact_tandem_artefact`,
`exact_unit`, `frac_exact`).

### 3.7 The scale ladder

![Scale ladder]({{artifact:art_e0c3e8f7-d909-49a2-908c-cece761a1146}})

**Figure 3.** One satellite run at four scales — 20 kb exact 31-mer matching (cyan =
reverse-complement), then 100 kb, 1 Mb and the full 3.56 Mb coarse-grained — plus (e) the
base-resolution identity spectrum and (f) the diagonal-offset decay profile at three tilings.
N-fraction 0.0000 at every level.

Structure is present at every scale, but its **character changes**: base-resolution exact matching
shows short diagonal segments and localised inverted repeats; the 100 kb view shows discrete
periodic blocks; the megabase view is dominated by dense regular banding. That is a hierarchy of
distinguishable regimes, not the same pattern reproduced at every magnification.

### 3.8 Similarity is distributed uniformly across separations, not concentrated near the diagonal

The parent's fixed-cardinality separation profile found mean Jaccard flat from 50 kb out to 4 Mb
(0.00645 / 0.00642 / 0.00643), i.e. no characteristic correlation length above ~50 kb. That makes a
direct, falsifiable **visual** prediction about these maps: high-similarity cells should be spread
evenly over all separations rather than hugging the diagonal.

Tested as the ratio of frac(J>0.3) in the far half of separations to the near half (1.0 = uniform,
<<1 = diagonal-concentrated), over the 92 regions with enough signal to measure it:

| motif class | n | median far/near ratio | IQR |
|---|---|---|---|
| homogenised plateau | 41 | 1.000 | 0.999-1.000 |
| banded dispersed | 4 | 1.025 | 0.998-1.092 |
| uniform moderate | 37 | 0.992 | 0.935-1.000 |
| graded decay | 8 | 0.973 | 0.863-0.992 |
| inverted repeat | 2 | 0.486 | 0.340-0.631 |

Across all 86 satellite-context regions the median ratio is **1.000 (bootstrap 95% CI 0.998-1.000,
2,000 resamples)**. The prediction is **confirmed**: these arrays are statistically homogeneous at
every separation, and a tile is as similar to a partner megabases away as to a near neighbour.
Only the two classes whose definitions require otherwise deviate — graded decay (by construction)
and inverted repeat (0.486, because its similarity is concentrated on the anti-diagonal).

Mechanistically this is a constraint: homogenisation acting only between adjacent repeats (unequal
crossover) would generate distance decay, and none is observed above the knee.

**Associated negative.** A satellite-versus-segdup dissociation in this statistic was predicted but
**not found**: segdup median 0.995 (n=6) versus satellite 1.000 (n=86), Mann-Whitney p = 0.90. The
uniformity is not specific to satellite among structured regions, and with n=6 segdup regions this
test is in any case underpowered.

---

## 4. The mathematical model

Three candidate descriptions were fitted to the decay of mean similarity with genomic separation,
`p(d)`, on log `p` with Gaussian errors, compared by AIC, and a **constant model** was included
precisely so that "no decay" could win:

| Model | form | preferred in n/121 irreducible regions |
|---|---|---|
| power law | `p(d) ∝ d^(-α)` | 53 |
| **constant** | `p(d) = c` | **27** |
| exponential | `p(d) ∝ e^(-λd)` | 24 |
| stretched exponential | `p(d) ∝ e^(-λd^β)` | 9 |

The fitted power-law exponent is **α = 0.029, bootstrap 95% CI 0.014-0.048** (median over 121
regions, 1,000 residual resamples each), with median R² = 0.543. An exponent of 0.03 means
similarity falls by roughly 7% over a **hundredfold** increase in separation — operationally flat.
In 33.1% of regions the bootstrap CI **contains zero**, i.e. no decay is detectable at all.

The defensible model is therefore:

> **A discrete repeat hierarchy with a small number of characteristic scales, and near-scale-free
> *flatness* of similarity within each array — not a fractal.**

Concretely, for the alpha-satellite family: a monomer at 171 bp (or 42 bp for the AT-rich
satellite 1 family), a higher-order repeat at a small integer multiple of it (h concentrated at 2,
5, 8, 12, 16), and an array in which copies are near-interchangeable regardless of separation.
The number of scales is small and enumerable, and the ratios between them are integers. That is a
*lattice*, and a lattice is the standard alternative to scale-invariance.

---

## 5. Negative results, stated plainly

**Fractality is not supported and is not claimed.** Specifically:

* The parent established that the raw mean-Jaccard-versus-tile-size relation is substantially a
  k-mer-set-size confound: under fixed cardinality the trend *reverses*. No claim here rests on it.
* Similarity does not decay appreciably with separation (α = 0.029, CI 0.014-0.048), so there is
  no power-law decay exponent worth reporting as a fractal dimension.
* A constant model beats the power law outright in 27/121 regions, and in 33.1% the exponent CI
  includes zero.
* The scale ladder shows the pattern's *character changes* with scale rather than recurring.
* What *is* scale-free is a different and better-controlled property: the **absence of distance
  decay** (§3.8, and the parent's fixed-cardinality separation profile). Flatness of similarity
  versus separation over ~1.9 decades is genuine scale-invariance *of that statistic*; it is not
  the same as, and does not imply, a fractal geometry with a non-integer dimension.
* Even where a power law is nominally preferred (53/121), median R² is 0.543 and median ΔAIC to
  the next model is only 1.8 — weak preference, not decisive evidence.

**Statistical self-similarity across ≥1.5 decades with a measured non-integer dimension was not
demonstrated, and the data do not support it.** The correct alternative model — a discrete
integer-ratio hierarchy — is named and quantified in §4.

**Two further negatives.** Inverted-repeat structure at megabase scale is **rare**: only 2/121
regions reach the threshold, and median off-diagonal RC similarity is 0.000 across irreducible
regions. Looking for it specifically was worthwhile, and the answer is that it is not a general
feature. And short-tandem-repeat periodicity (4-29 bp) is detected in 55/58 confident controls,
making it useless as a discriminator — the discriminating signal lives at monomer scale.

---

## 6. Candidate biology, with the falsification test that was run

**A 171-bp integer lattice of higher-order repeat sizes.** 79.7% of measured monomer periods are
within 5% of a multiple of 171 bp, with harmonic numbers concentrated at h = 2, 5, 8, 12, 16.
*Falsification test:* compared against 20,000 resamples of periods drawn uniformly over the same
range — observed lattice residual 0.2244 versus null 0.2902 (null 2.5-97.5% 0.2607-0.3182),
p < 5e-5, z = -4.52. **Passed.** The caveat: alpha-satellite HOR structure is established
biology, so this is a quantitative confirmation reached by an alignment-free route, not a
discovery.

**Shared inter-chromosomal blocks among all five acrocentrics.** *Falsification tests:*
composition-matched shuffling (survives, 2.5e5-fold), cross-chromosome unique-sequence control
(zero pairs above J>0.3), coordinate localisation (confined to discrete bands, 33-36% of tiles),
and exclusion of assembly-modelled zones (10/10 pairs retain a J>0.60 block). **Passed all four.**

**A 42-bp AT-rich satellite family on chr13p and the chr3 pericentromere.** `I(42) = 0.797` and
`I(84) = 0.767` against a composition baseline of 0.345. *Falsification test:* the 84-bp
assignment was disproved by direct spectral inspection, which is how the 42-bp fundamental was
identified. Consistent with human satellite 1; not novel biology.

**The 47-kb perfect tandem unit is explicitly NOT offered as biology.** It was tested and
**failed**: bit-for-bit identity over 3.33 Mb is not achievable by a biological homogenisation
process, the unit size matches the rDNA repeat, and the composition-preserved shuffle destroys
the peak (z 223.4 to -2.3). It is reference construction and is reported as an artefact.

---

## 7. Limitations

1. **Assembly-modelled sequence contaminates four regions**, including 91% of the programme's
   earlier pilot region. Flagged, quantified, and excluded from magnitude claims — but any earlier
   number computed on the full pilot region carries this inflation.
2. **Motif boundaries are k-sensitive.** Overall kappa between k=20 and k=31 is 0.785; the
   plateau-versus-uniform boundary is the unstable one (18 regions move). The structured-versus-flat
   distinction carrying the main claim is fully stable (kappa = 1.000).
3. **Thresholds are a priori, not optimised** — deliberately, to avoid tuning on the data then
   reporting performance on it. They are therefore certainly not optimal.
4. **CHM13 satellite annotation was not re-derived.** The UCSC hs1 directory listing returned no
   usable track names and track names were not guessed; context labels come from the prior phase's
   verified per-window `sat_cov` / `censat_cov` / `segdup_cov` columns.
5. **Only 179 regions**, biased to long runs (≥200 kb satellite, ≥50 kb otherwise). Short
   irreducible regions are under-represented and the 12 segdup and 22 centromeric regions give
   wide intervals.
6. **Spectra were capped at the first 2 Mb** of any region, so structure beyond that offset in the
   longest arrays is not measured.
7. **Self-comparison cannot see what is absent.** A region flat by these measures may still be
   degenerate through similarity to distant sequence, which is exactly what §3.3 found for the
   centromeric regions — the method bounds internal structure only.
8. **NA19240 was not used.** The whole survey is CHM13 self-comparison; the assembly-versus-
   reference comparison the user also suggested is not covered here.

---

## 8. Files

| File | Contents |
|---|---|
| `structural_taxonomy.csv` | all 179 regions x 46 columns: motif class, every descriptor, spectral measurements, k=31 stability, artefact flags |
| `structure_maps.npz` | 179 forward + 179 reverse-complement matrices, 2-kb tiles, k=20 |
| `acrocentric_maps.npz` | the 5,800 x 5,800 forward and RC cross-arm matrices with tile labels and coordinates |
| `motif_definitions.md` | operational definition of every motif class and descriptor |
| `key_numbers.json` | headline statistics |

Additional limitation recorded here: the satellite-versus-segdup comparison in §3.8 rests on only
6 segdup regions with measurable signal and is underpowered; its null result should not be read as
evidence of equivalence.
