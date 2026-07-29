# Is any of this new biology? Comparative structure and mechanism in human satellite arrays

Alpha-satellite arrays can be described intrinsically — as a geometry with a
measurable period, a measurable homogeneity, and a measurable spatial profile —
without any aligner and without a repeat library. Doing so across a complete
reference and both haplotypes of a second individual yields eight findings, of
which three confirm established results, three sharpen them quantitatively, and
two were not found in the literature retrieved here. The single most useful number
is that the realised tandem spacing of the alpha-satellite monomer is
**170.01 bp (95% CI 169.86–170.19, n = 42 arrays)**, which excludes the canonical
171 bp; the most interesting is that array homogeneity is **centre-high**, peaking
in the array interior and falling roughly three-fold toward both edges
(interior − edge = +0.30, 95% CI +0.23 to +0.37, n = 42, Wilcoxon p = 3.2 × 10⁻¹²),
a profile that survives the obvious confound and matches what unequal crossing-over
predicts.

## Methods

### The statistic, and why this one

The parent phase established that mean tile-Jaccard rises with tile size mainly
because k-mer set cardinality rises with tile size — under fixed cardinality the
trend reverses. Any descriptor whose value depends on how much sequence was
analysed is therefore inadmissible for a conservation or scaling claim. This track
uses a statistic that is size-independent by construction: the **forward k-mer
period spectrum**

    A(d) = P[ kmer(i) == kmer(i + d) ],   d = 1 … D

the probability that two positions separated by lag `d` carry the same k-mer,
counted exactly over all valid positions, with k = 21 and D = 30,000 bp. `A(d)` is
a probability, not a count, so a 400 kb and a 4 Mb array yield directly comparable
values. Derived quantities are the dominant long period `P̂ = argmax A(d)` over
d ≥ 500 bp, and the homogeneity `A_max = A(P̂)`.

The implementation (`structure_engine.py`) groups positions by k-mer code and
counts same-code pairs within D by vectorised offset passes, with the pair
denominator per lag obtained by FFT autocorrelation of the validity mask so that
non-ACGT positions are excluded from both numerator and denominator.

### Validation before use

Four checks were run on synthetic and random sequence *before* any real array was
measured. On a synthetic tandem array with a 171 bp monomer and a 5-monomer
(855 bp) HOR carrying ~7% inter-monomer divergence, the spectrum peaks at 855 bp
and its multiples. Against a naive O(n·D) brute-force implementation on an 8 kb
case, match counts and pair denominators agree **exactly** (element-wise integer
equality at every lag). On 200 kb of uniform random sequence, max A(d) = 0.0 —
no false periodicity. And on the same synthetic array at three lengths spanning a
9-fold range (17.1 kb, 51.3 kb, 153.9 kb), A(171) = 0.0645 / 0.0652 / 0.0654,
confirming size-independence empirically.

### Regions, coordinates, and controls

Satellite annotation for CHM13 was retrieved from the UCSC API (`hs1`, track
`censat`, 2,523 intervals); NA19240 uses the assembly's own `cenSat` annotation
with contigs mapped through the full `chromAlias` table. BED coordinates
(0-based half-open) were converted to samtools regions (1-based inclusive) by
`start + 1`, verified against a known sequence fetch.

For the 14 chromosomes where all three assemblies carry a merged alpha-satellite
HOR block > 300 kb, a **fixed 600 kb core** was taken from each array's centre, so
every trio member contributes the same amount of sequence. Fourteen trios plus
five acrocentric arrays per assembly give 57 measured arrays. **N-fraction is
0.0000 for every one of the 57 regions**, so no result here can be an N-run
artefact.

Predictions P1–P6 were registered in `PREREGISTRATION_track_biology.md` before any
period-spectrum measurement on real sequence, and that file is preserved with the
two predictions the data went on to falsify. One caveat is recorded there and
repeated here: the per-chromosome array-*length* table had already been computed
when the file was written, so P3's `median CV(length) > 0.15` threshold was chosen
with the lengths visible and is not a blind pre-registration. No CV had been
computed and no structural measurement existed at that point, so P1, P2, P4, P5 and
P6 were set without sight of the quantities they constrain. P3's length threshold
was missed regardless (0.1445 measured against 0.15 written).

## Results

### The method recovers published architecture (P1, positive control)

Every one of the 57 arrays shows a spectrum whose peaks fall at integer multiples
of a single fundamental, with HOR unit sizes from 4 to 20 monomers. Fitting one
shared monomer length to all 42 independently measured trio periods by minimising
squared distance from integrality gives 170.008 bp with residual RMS 5.14 bp over those 42 periods (4.86 bp over all 57 measured arrays);
per-array harmonic ladders are linear in harmonic index with **median R² =
0.9999999973** (n = 41 arrays with ≥ 4 harmonics), confirming the ladders really
are integer-harmonic rather than approximately so.

Tested against published HOR unit sizes, the method recovers all three — but with
an important asymmetry: two are recovered in the array selected by size, and the
third only after looking in a different block on the same chromosome.
chromosome 17 measured 2,715 bp = 15.97 monomers against a published 16-monomer
2.7 kb unit ([Waye 1986](https://doi.org/10.1128/mcb.6.9.3156)); chromosome 3
measured 2,891 bp = 17.01 monomers against a published 17-monomer 2.9 kb unit
(Waye 1989, PMID 2568244); Chromosome 1 is the asymmetric case. In the
chromosome-1 block selected by size, the published 11-monomer 1.9 kb unit
(Waye 1987, PMID 2889661) is **absent**: A at 1,870 bp is 0.00001, and that
block's own architecture is a 4-monomer S1C1/5/19H1L unit at 680 bp
(A = 0.191). The published unit appears only in a *different* chromosome-1 alpha
block (`hor_1_6`, an S3C1H2-A array), at 1,866 bp = 10.98 monomers with
A = 0.827. So chromosome 1 is a recovery conditional on searching other blocks,
not a blind hit, and `literature_validation_HOR.csv` records both the
size-selected value and the successful one. Two consequences follow. The method does find published units in the blocks that
carry them, which is a check on the annotation as much as on the method. But
"3 of 3 recovered" overstates the blind performance: on a strictly
size-selected block the score is 2 of 3, and the chromosome-1 recovery required
knowing which unit to look for.

As pre-registered, P1 required `P̂` within ±10 bp of a multiple of 171 bp for at
least 10 of 14 chromosomes. It passes at exactly 10/14, but only marginally
(23/42 arrays, Wilson 95% CI 0.40–0.69) — and the reason it is marginal turned out
to be the most quotable result in this track.

### The monomer spacing is 170.01 bp, not 171 (P1 restated)

Measured monomer counts came out systematically ~0.98 below integers when divided
by 171. Restating the same test against the fitted 170.008 bp raises the pass rate
to 39/42 (Wilson 95% CI 0.81–0.98) and drops the median deviation from the nearest
multiple from 9.0 bp to 1.1 bp. The bootstrap CI of the fitted value
(2,000 resamples) is [169.857, 170.189] and **does not contain 171**; forcing
m = 171 inflates residual RMS from 5.14 bp to 11.90 bp.

Four stress tests were run because this contradicts a textbook constant. Leave-one-out
refitting varies only between 169.965 and 170.028 bp (sd 0.014), so no single array
drives it. A **second, ladder-based estimator** — per-array regression of harmonic lag on
harmonic index, which uses no shared monomer length in the regression itself —
gives 169.990 bp with
bootstrap CI [169.870, 170.136], again excluding 171 and containing 170.008. This estimator is not fully
independent of the quantity it corroborates: converting each array's fitted
lag-per-harmonic into a per-monomer spacing requires an integer monomer count,
and that integer is assigned using an assumed approximate monomer length. The
dependence is however inconsequential here — assigning the integers with m = 171
instead of m = 170.008 changes no array's integer count (0/41) and returns the
identical estimate of 169.990 bp, CI [169.871, 170.136]. So the corroboration is
weaker than 'independent' but does not depend on assuming the answer.
Restricting to the 23 arrays with ≥ 10 monomers per HOR, where integer lag
resolution limits per-monomer error to ≤ 0.1 bp, gives 170.031 bp, CI
[169.820, 170.281] — 171 still excluded. And a sentinel-contamination check confirms
no `P̂` sits at a search boundary (0 at 500 bp, 0 at D = 30,000) and no `A_max` is
exactly 0 or 1, so the pooled estimate is not an initialiser artefact.

This is a refinement, not a contradiction: 171 bp is the length of the *consensus
monomer* as determined from sequence alignment of cloned monomers
(Willard 1987, PMID 2822935), whereas 170.01 bp is the *realised centre-to-centre
tandem spacing* in assembled arrays. Indels between monomers make these different
quantities, and the ~1 bp difference is the accumulated effect.

### Architecture is chromosome-specific and conserved across individuals (P2, P3)

P2 as literally written is **falsified**: 5 of 14 chromosomes have a `P̂` that
differs by more than one monomer somewhere in the trio (pre-registered threshold
was more than 3), on chromosomes 5, 8, 9, 10 and 17. Inspection shows these are
harmonic-detection differences rather than architectural ones — chromosome 10, for
example, reads 14 monomers in CHM13 and the paternal haplotype but 6 in the
maternal, and 6 does not divide 14, so this is a genuinely different dominant
harmonic, not an aliasing artefact. `argmax` is a fragile point statistic on a
spectrum with several strong harmonics.

The robust version of the same question uses the whole spectrum. Correlating
`A(d)` over d = 500–30,000 bp between assemblies gives mean r = 0.716 for the same
array in different genomes (n = 28) against mean r = 0.093 for different
chromosomes within CHM13 (n = 91) — difference in means +0.623, bootstrap 95% CI
[+0.513, +0.722], Cohen d = 2.82, Mann-Whitney p = 4.5 × 10⁻¹³. Architecture is a
chromosome-level property that survives crossing between individuals.

P3 is **partially supported**. Median CV of array length is 0.145 against median
CV of period 0.000 — the period is exactly identical in all three assemblies for
9/14 chromosomes while lengths differ by up to 2.33-fold (chromosome 11) — but the
paired Wilcoxon does not reach significance (p = 0.148, n = 14) because the five
harmonic disagreements give those chromosomes a large period CV. Of the two thresholds registered for P3, CV(period) < 0.02 was MET exactly
(0.0000) while CV(length) > 0.15 was narrowly missed at 0.1445. The honest
statement is that period is far more conserved than length in most arrays but the
formal paired test does not clear significance at n = 14.

### No haplotype or ancestry clustering (P4, negative)

The parent brief called mat/pat clustering "the expected pattern". I registered the
opposite prior — two haplotypes of one individual are two independent population
draws, so descent alone gives no reason for them to cluster — and the data return a
clean null. Mean r(mat, pat) = 0.755 against mean r(NA19240, CHM13) = 0.716; the
paired difference is +0.039 with bootstrap 95% CI [−0.038, +0.123], Wilcoxon
p = 0.148, and the two haplotypes are closer in only 9 of 14 chromosomes.

At the resolution of HOR architecture there is **no detectable ancestry signal**:
two haplotypes of a Yoruba individual are no more architecturally alike than either
is to a European-ancestry reference. This is consistent with architecture being an
ancient chromosome-level property fixed long before population divergence, and it
is a useful negative — it means architectural distance cannot be used to infer
ancestry or haplotype identity, while also meaning a structural reference built
from one genome should transfer across populations.

### Mechanism: homogenisation, tested and confounded-checked (P5)

Two mechanisms make opposite spatial predictions. Unequal crossing-over and gene
conversion homogenising an array predict homogeneity highest in the interior and
decaying toward both edges. Age stratification with a young active core predicts a
monotone gradient from one side. Splitting each of the 42 arrays into deciles and
measuring `A` at that array's own fixed HOR period (fixed, to avoid per-decile
argmax aliasing) discriminates them.

The centre-high prediction wins. A symmetric quadratic beats a monotone linear
model by ΔAIC > 2 with negative curvature in 34/42 arrays (Wilson 95% CI
0.67–0.90; binomial vs 0.25 chance p = 4.3 × 10⁻¹⁴), median R² 0.70 versus 0.14.
Interior minus edge homogeneity is +0.300, bootstrap 95% CI [+0.234, +0.367],
Wilcoxon p = 3.2 × 10⁻¹², with the interior higher in 40 of 42 arrays. Mean `A`
runs 0.16 at the first decile, 0.49 at mid-array, 0.18 at the last.

**Falsification test.** The obvious alternative is that edge deciles are diluted by
non-satellite flanking sequence, manufacturing the profile. This is refuted by the
annotation: *mean* alpha-satellite coverage is ≥ 96% in every decile including both edges
(0.963 and 0.981 at deciles 0 and 9, 1.000 in the middle), and ≥ 99% in 381/420
deciles. The per-array minimum is lower — 0.739 in the worst single edge decile,
with 23 of 420 deciles below 0.96 — so the ≥96% figure is a mean, not a floor.
That is why the effect was re-tested on the strict subset below, which admits
only deciles at ≥ 99% coverage and so excludes every low-coverage decile. Restricting to the strict subset of arrays retaining ≥ 8 deciles
that are ≥ 99% annotated alpha-satellite with N-fraction ≤ 0.01, the effect
persists at +0.267, bootstrap 95% CI [+0.194, +0.343], n = 40, Wilcoxon
p = 1.9 × 10⁻⁹, interior higher in 34/40. Spearman correlation between distance
from array centre and homogeneity is −0.462 (n = 419) and remains −0.399 after
regressing out alpha-satellite coverage. The profile is not edge dilution.

The data therefore **support** intra-array homogenisation and **exclude** simple
one-sided age stratification as the dominant organiser, since a monotone model
loses in 34/42 arrays. They cannot distinguish unequal crossing-over from gene
conversion — both predict the same centre-high signature — and cannot exclude a
*symmetric* two-sided age model in which both edges are equally old.

### Acrocentric sharing recovers the cytogenetic pairing (P6)

Comparing the five acrocentric alpha-satellite HOR arrays in each assembly, the
classically-paired groups separate completely from the rest. Pairs 13–21 and 14–22
give mean r = 0.608 (n = 6 pair-assembly observations) against mean r = 0.022 for
the other eight pairs (n = 24) — difference +0.587, bootstrap 95% CI
[+0.452, +0.730], Mann-Whitney p = 1.7 × 10⁻⁶. The dominant period is *identical*
within literature pairs in 5 of 6 observations (Wilson 95% CI 0.44–0.97) and in
**0 of 24** other pairs. Chromosomes 14 and 22 carry the same 1,364 bp (8-monomer)
unit in CHM13 and in both NA19240 haplotypes, correlating at r = 0.90 in CHM13.

This reproduces, from geometry alone, the pairing encoded in the standard
cytogenetic probes D13Z1/D21Z1 and D14Z1/D22Z1 (Han 1994, PMID 7977359;
Takahashi 1997, PMID 9560951) and the subfamily sharing reported by
[Vissel 1991](https://doi.org/10.1093/nar/19.2.271). It is a positive control, and
it also shows the sharing is individual-invariant: the same pairs, with the same
periods, in a second genome of different ancestry. A caveat is that chromosome 13
reads a 7-monomer unit in CHM13 but 11 monomers in both NA19240 haplotypes — the
one literature pair whose period is not identical — which is where the 5-of-6
rather than 6-of-6 comes from.

## What this means for representing variants in these regions

If an array is fully described by a period, a homogeneity, a copy count and a
centre-to-edge profile, then a locus in one of these regions has a natural
description that is not a coordinate interval. The measured numbers support a
concrete parameterisation: chromosome-level architectural identity (the HOR unit in
monomer units, conserved across individuals), a copy count (variable by up to
2.33-fold here, up to 10-fold in the ddPCR literature,
[de Lima 2021](https://doi.org/10.1016/j.xgen.2021.100064)), and a within-array
position expressed as fractional distance from the array centre rather than a
base offset.

That last coordinate is the practically important one, because the centre-high
homogeneity profile means **position within an array predicts how well a variant
there can be placed at all**. A variant at fractional position 0.5 sits in sequence
with A ≈ 0.49 at the HOR period — roughly half of all 21-mers recur one HOR away —
whereas the same variant at 0.05 sits at A ≈ 0.16. Reporting a variant as
"chr20:28,100,000" conveys none of this, while "chromosome 20 active HOR array,
16-monomer unit, fractional position 0.5, local homogeneity 0.49" states directly
that the placement is one HOR-length from being ambiguous. For the programme's
proposed methods, this argues that a posterior over placements should be
parameterised by HOR phase and array position rather than by base coordinate, and
that copy count should be carried as an explicit parameter rather than implied by
an interval length.

## Addendum: assembly artefact, register drift, and the separation profile

Three results were added after the main analysis, in response to a correction
about the pilot region. All figures and numbers below are on substrate screened
for modelled sequence.

### The reference's largest "irreducible satellite run" is modelled rDNA

The region seeded to this phase as the longest contiguous irreducible satellite
run, chr13:5,780,001–9,340,000, is neither satellite nor assembled. CHM13's own
annotation calls all 3.56 Mb of it **rDNA**, and consecutive 46,970 bp units are
bit-for-bit identical: Hamming distance **exactly 0 over 46,970 bases**, with
70 of 74 consecutive unit pairs identical — 3.29 Mb of 3.56 Mb, or 94.6%.
Consistently, `A(46,970) = 0.9383` and is still 0.9366 at three units: 94% of all
21-mers recur exactly one unit away. Real satellite never does this.

All five acrocentric rDNA arrays are affected, in varying proportion:
chr13 93.2%, chr14 85.7%, chr22 75.0%, chr15 33.3%, chr21 27.8% of consecutive
unit pairs bit-identical, totalling **5.80 Mb of the 9.93 Mb rDNA-annotated span**.
The prior phase labelled all 988 10-kb windows across these arrays "satellite"
(chr13 356, chr21 250, chr15 219, chr22 92, chr14 71),
so the mislabel is systematic rather than confined to one region.

I screened every array underpinning this track by the same exact-Hamming test:
**57 of 57 alpha-satellite arrays pass as genuinely assembled** (42 trio arrays
across three assemblies, 15 acrocentric alpha-HOR arrays), and 11 of the parent's
12 irreducible runs pass. No result in the main body rests on modelled sequence.

A methodological note worth recording: my own spectral estimate of the rDNA unit
(47,800 bp) was wrong, because the lag grid I used straddled the true value at
46,950 and 46,975 bp and the argmax landed on a neighbouring alias. `A` at those
grid points is 0.003 and 0.001 against 0.938 at the true unit. Exact string
comparison settled it where the spectrum could not — an argument for screening
with Hamming distance rather than with any spectral statistic.

### Sequence is conserved across whole arrays; only the register drifts

Measuring base identity between tiles separated by an exact multiple of the repeat
unit gives 0.2622 at separations ≥ 500 kb across the seven verified-assembled runs
— barely above the ~0.25 expected for unrelated sequence. But allowing a small
phase shift raises it to **0.9669**, with a median required shift of 1,280 bp,
less than one repeat unit. At 1 Mb separation in chr7 the shifted identity is
0.982. The sequence is therefore near-identical across an entire megabase array;
what changes with distance is the *phase*, not the content.

Two alternatives were tested. Best-of-N shift searching inflates identity by
selection, so the identical procedure was applied to mismatched pairs: chr7 against
the confident control gives 0.3348, against composition-matched shuffled chr7
(simulated) 0.3305, against a different satellite array 0.6064, and the confident
control against itself 0.3397. The 0.97 figure is specific to real same-array
comparisons. And a constant error in my unit estimate would accumulate linearly
with separation; the signed shift shows no such growth in any of four regions
(all p > 0.20) and stays bounded within about one unit, so drift is not a
cumulative estimation error.

This has a direct consequence for the programme: a method anchored on a nominal
repeat period sees ~26% identity where the true identity is ~97%. The failure is
one of *register*, not of homology — which is a different and more tractable
problem than sequence divergence.

### The flat separation profile, confirmed and qualified

On the seven verified-assembled runs the pooled profile is flat as the parent
reported: median decay exponent −0.0124 over 50 kb–4 Mb, `|slope| < 0.15` in
**7/7**, CI including zero in 6/7, and a median decline of only 3.7% across ~1.4
decades. Phase-resolved (in-phase pairs only) it is flatter still: median −0.0082,
CI including zero in **7/7**. Pre-registered P7 is therefore supported on
artefact-free substrate.

**Correction to an earlier version of this section.** I previously wrote that the
pooled statistic is non-diagnostic, on two grounds that were both wrong, and the
corrected analysis strengthens rather than qualifies P7.

First, I reported that in-phase pairs on the modelled chr13 region decay 61-fold
while the pooled mean stays flat. That decomposition used a repeat unit of
47,800 bp — the aliased value diagnosed above, where A = 0.0146 against 0.938 at
the true 46,970 bp. An 830 bp per-unit error scrambles the in-phase/anti-phase
label at megabase separations, and the output carried the tell-tale symptom that
"anti-phase" similarity exceeded "in-phase" at 1–2 Mb. Recomputed with
U = 46,970 bp, in-phase similarity on that region is **flat**: 0.04725 / 0.05628 /
0.05344 / 0.05429 / 0.04838 across the five separation bins — a 0.98-fold change
end to end, not 61-fold — and anti-phase similarity now sits below in-phase at
every bin (0.00064–0.00066), as it should. The same decomposition on the seven
verified-assembled regions is likewise flat, with a mean in-phase change of
−3.5% from the 50–200 kb bin to the 200 kb–1 Mb bin. Pooled and phase-resolved
profiles therefore **agree**, and the "pooled flatness is a phase-averaging
artefact" claim is withdrawn.

Second, I cited two simulated arrays as showing that both a distance-dependent and
a distance-independent array yield flat pooled profiles. That misread my own
simulation: Model A (no distance dependence by construction) is flat
(0.00072 / 0.00071 / 0.00071 / 0.00076), but Model B (random-walk divergence,
strong distance dependence) **declines about 12-fold** (0.00208 / 0.00168 /
0.00080 / 0.00017). The simulation therefore shows the opposite of what I claimed:
the pooled statistic *does* separate the two models, so a flat pooled profile is
positive evidence *against* distance dependence. Figure 4 panel e's own title
stated this correctly while the prose did not.

The net effect is that pre-registered P7 is supported by the pooled statistic, by
the phase-resolved statistic, and by a simulated positive control that the pooled
statistic passes.

Finally, the pre-registered reconciliation test P9 passes. The decay implied by the
measured centre-high position profile alone is small — median −0.024, range
−0.145 to −0.002, `|b_pred| < 0.2` in 14/14 as registered — so the position profile
and the separation profile are independent, mutually compatible measurements, and
the committed falsification condition was not triggered in any array.

### Two further corrections: the withdrawn knee, and plateau height

The ~50 kb knee I previously derived is **withdrawn**. It came from fitting a
correlation length to the modelled chr13 region and observing that 4.6 ξ ≈ 50 kb
reproduced the parent's reported drop. Re-measuring the same statistic on the seven
verified-assembled regions, that drop does not exist: mean change across the first
separation bin is **+1.29%**, and similarity *rises* from 0–10 kb to 10–50 kb in
4 of 7 regions (against −18.6% in the modelled pilot). There is no knee and no
characteristic correlation length in the clean data, only flatness at every
separation measured.

**Plateau height is partly a repeat-unit-size effect and should not be reported as
a purely structural parameter.** Across 8 regions the plateau spans 39-fold, but it
correlates strongly with repeat unit size (Spearman ρ = −0.905, p = 2.0 × 10⁻³;
log-log slope −0.758, R² = 0.952, n = 8). That R² is heavily levered by the single
large-unit acrocentric region: among the 7 pericentromeric regions alone the spread
is 3.5-fold, ρ = −0.857, p = 0.014, R² = 0.899. My mechanistic explanation for the
correlation — that a 1 kb tile spans ~3 copies of a 340 bp unit but a third of a
3 kb unit, so plateau height is "copies per tile" in disguise — was **tested and
falsified**: setting tile = 2 × unit for every region, so every tile spans equal
copies, does not collapse the spread (3.5-fold → 5.0-fold) and leaves ρ vs unit
size unchanged at −0.857. So plateau height genuinely covaries with unit size for a
reason this design does not identify, and it is not simply tile/unit geometry.
Plateau height also does not track register-corrected sequence identity
(ρ = −0.536, p = 0.215, n = 7), whereas unit size does (ρ = +0.821, p = 0.023) —
another reason to treat the plateau as a composite rather than a clean structural
descriptor.

### The mechanism constraint, stated on the right observable

Flat Jaccard is register-blind: it measures k-mer set overlap, which the register
result shows is preserved even where positional identity collapses. The observable
that bears on sequence divergence is therefore *register-corrected* identity versus
separation. Measured on the seven verified-assembled regions with a best-shift
correction within ±1.6 repeat units, it is both high and flat: mean identity
**0.9600**, per-region slope per decade of separation with a 95% CI that includes
zero in **7 of 7** regions (median −0.0191, steepest −0.1014). Individual regions
range from 0.922 (chr19) to 0.990 (chr6).

That is the strong form of the mechanistic constraint. Local unequal crossing-over
acting only between neighbouring repeats predicts that copies 1 Mb apart should be
measurably more diverged than adjacent ones; they are not, to within the resolution
of this measurement. The constraint sits alongside, and does not contradict, the
centre-high position profile: homogeneity varies with *position in the array* while
showing no dependence on *separation between copies*. Both are consistent with a
process that homogenises the array as a whole more strongly toward its interior, and
inconsistent with one whose reach is set by a fixed genomic distance.

## Limitations

NA19240 is an assembly and CHM13 is a reference, so collapse or mis-assembly in
NA19240 remains an alternative explanation for every structural difference reported
here, including all five P2 harmonic disagreements. Using both haplotypes as an
internal control mitigates but does not remove this: the chromosome-10 maternal
6-monomer reading, for instance, could equally be a genuine variant array or a
collapsed one, and this design cannot distinguish them. The acrocentric comparison
in NA19240 rests on unplaced `*_random` contigs — these are chromosome-scale (up to
100 Mb) so the test is real, but neither haplotype has a chromosome-scale *placed*
acrocentric contig, so chromosome assignment relies on the assembly's own
`chromAlias` mapping rather than on independent evidence.

Statistical limits: n = 14 chromosomes for all trio-level paired tests, which is
why P3 misses significance despite a large effect in most arrays. The spectral
correlation statistic is computed over d = 500–30,000 bp, chosen to span several
HOR harmonics; it was not tuned against the outcome, but no other lag range was
tested, so the reported effect sizes are specific to that window. `argmax` period
detection is fragile where several harmonics are comparably strong, which is the
proximate cause of P2's falsification. The monomer-scan approach used in an early
pass aliased on two arrays (194 bp on chromosome 17 maternal, 158.2 bp on
chromosome X) and was replaced by the global fit and the independent harmonic-ladder
estimator; the aliased values appear in no reported statistic.

Finally, on novelty: category (c) here means "not found in the literature I
retrieved through PubMed searches recorded in `novelty_assessment.csv`". The
searches that returned zero hits for a centre-to-edge homogeneity profile are
recorded verbatim in that file. Absence of retrieval is weaker than absence in the
field, and a targeted search by a satellite-biology specialist could plausibly
surface prior work on either candidate.

## Negative and null results

The pre-registered P2 was falsified as written (5/14 disagreements against a
threshold of 3). P3 met one pre-registered threshold and missed the other: median CV(period) came
in at 0.0000 against the registered < 0.02 (MET), while median CV(length) was
0.1445 against the registered > 0.15 (missed), and the paired test gives
p = 0.148. P4 returned a clean null with
a CI spanning zero. And the raw-tile-Jaccard route to a fractal claim, which the
parent's controls had already undermined, is not used anywhere in this track — the
period spectrum was adopted precisely because it is size-independent by
construction. None of these are presented as successes; two of them (P4 and the
inadmissibility of raw tile-Jaccard) are among the more informative outcomes.
