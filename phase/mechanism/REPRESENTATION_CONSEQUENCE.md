# The representation consequence, and the honest counter-case

## Which of the two cases holds, on evidence

The task asked us to decide between two outcomes: phase is real and structured, and a phase
parameter belongs in the representation; or phase is a bookkeeping artefact of where an annotation
starts each unit, and the finding is a caution about coordinate comparison rather than a new
parameter.

**Our evidence supports a position that is neither of those two, and it is more specific than
both.** The three relevant measurements:

1. **The bare existence of arbitrary phase is a known bookkeeping fact, not a discovery.** HORmon
   defines the higher-order repeat as a "canonical (cyclic) order of monomers" — cyclic, therefore
   defined only up to rotation (PMID 35545449) — and where a start is designated, the anchor is
   explicitly operational (EcoRI "operationally defines" D17Z1 monomer 1, PMID 27510565). Anyone
   comparing two HOR copies at a coordinate offset that is an exact multiple of the unit is relying
   on a convention the field never fixed. On this point the counter-case is correct.
2. **But the offset is not arbitrary; it is structured on the monomer lattice.** Non-zero register
   increments fall within ±9% of a monomer multiple in **1.0000 [1.0000, 1.0000]** of cases across
   8 HOR intervals and 388 increments, against a matched null of 0.186, with circular concentration
   |R| ≈ 0.999. The offset is therefore quantised, and quantised at the monomer, not at the HOR
   unit (HOR-period lattice: 0.5742 [0.3469, 0.9429]).
3. **And the register is locally stable, changing at a measurable rate.** Within a coherent run the
   register barely moves: median within-run range **37 bp = 0.2 monomers** over runs averaging
   ~130 units. Monomer-scale changes occur at **0.0561 [0.0490, 0.0641]** per HOR unit (Wilson,
   n=3,585 one-unit steps across 12 HOR intervals) — about one every 18 units, ~36 kb. The rate is
   strongly array-dependent: 0/254 steps on the chr18 array, 100/192 on the chr6 array.

**Verdict.** A phase parameter is warranted, but **not** as a per-array constant and **not** as a
per-copy free value. The right primitive is a *piecewise-constant register with monomer-quantised
breakpoints*: phase is constant over stretches of tens of kilobases and steps by whole monomers at
discrete boundaries. That is a much cheaper object than one phase per copy, and it is a
falsifiable structural claim rather than a bookkeeping convention.

**What we do NOT claim about the process.** The offset does not accumulate directionally — the MSD
exponent for HOR is 1.2124 [1.1127, 1.2801], excluding 2.0 — but that CI also excludes 1.0, and no
family's CI contains 1.0 (HSat3 is 1.7519 [1.6269, 1.8730]). The offset is therefore
super-diffusive but sub-ballistic, and we deliberately do **not** name it an unbiased random walk:
that would assert a process our exponents do not support. For representation purposes what matters
is the measured breakpoint rate and local stability below, both of which hold regardless of which
process generates them.

## What a phase-aware representation needs

Concretely, per satellite array:

- `unit_period_bp` — realised period, **non-integer** (median 2035 bp for the HOR arrays here). It
  must be stored as a float: rounding it to an integer is what manufactures spurious drift (see
  `mechanism_tests.csv`, row 4).
- `monomer_bp` — realised monomer spacing, also non-integer (our pooled estimate across 29
  alpha-satellite intervals is 170.680 bp, 95% bootstrap CI [170.499, 170.866], 5000 resamples).
- `register_segments[]` — an ordered list of `{start, end, phase_monomers}`, where `phase_monomers`
  is an integer count. Median segment length here is ~18 HOR units (~36 kb) in HOR arrays, but with
  wide between-array variation, so the list is short.
- `register_confidence` — per segment, the identity achieved at the chosen phase. Needed because in
  some families the register is not recoverable at all (below).
- `register_definable` — a boolean. **This is the field the counter-case demands.** In HSat1A and
  HSat3 our alias test fails (ratio 1.31× and 0.94× vs null), meaning there is no recoverable
  register; a phase field there would be a fabricated number.

## How a caller would compute them

1. Estimate the period by shift-identity profile (FFT autocorrelation on a one-hot encoding), then
   **refine it so the median local increment is zero** — this step is not optional; without it a
   non-integer period produces an apparent register drift of purely arithmetic origin.
2. Walk the array one unit at a time, recording the increment that maximises identity between
   consecutive unit-separated windows, and close a segment whenever identity falls below a floor
   (we used 0.55) or the increment hits the search edge.
3. Emit a segment per coherent stretch, with the integrated phase in monomer units.
4. Report `register_definable = false` when step 2 cannot produce runs, rather than emitting a
   default. This is the sentinel-contamination trap: 13 of our 79 intervals were not unwrappable
   and 16 more had no trackable register, and those rows carry missing values, never zeros.

## What a clinical report would say differently

Instead of "variant at chr18:16,xxx,xxx differs from reference", a phase-aware report would say
that the observed sequence matches the array's consensus unit at a register offset of *k* monomers
from the reference annotation's frame, and that after register correction the residual difference
is *x* bases. In our HOR measurements the difference between those two statements is the difference
between an apparent identity of 0.264 and an actual identity of 0.984 — i.e. between "unrelated
sequence" and "the same repeat unit read from a different monomer". Reporting the former as a
variant is a false positive of the representation, not of the sequencing.

**Clinical caveat.** Nothing here is validated for diagnostic use; these are structural
measurements on two reference assemblies, and any clinical application would need its own
validation. Interpretation of a specific patient's variant remains a matter for a qualified
clinical geneticist with the full case context.

## What breaks if phase is ignored

- Coordinate-anchored comparison of two copies in the same array returns ~0.26 identity where the
  true relationship is ~0.98 — indistinguishable from unrelated sequence.
- Any per-base divergence estimate inside these arrays is dominated by register, not substitution.
  The prior phase's "sequence divergence with separation" is largely this effect.
- An aligner or caller that anchors on the annotation's unit start inherits a convention that the
  annotation itself defines only up to rotation.

## Connection to the programme's proposed methods

- **PosteriorPath** — the register segment boundary is exactly a change-point; the piecewise-constant
  structure we measured is what a path posterior over these arrays should be allowed to switch
  between, and the measured change rate (0.0561 per unit) is a prior on the switch frequency.
- **FamilyFlow** — should carry `register_definable` per family, because the boundary we found is a
  *family* boundary: long-unit families (HOR, bSat, HSat1B, HSat2, dHOR, monomeric alpha) admit a
  register; HSat1A and HSat3 do not.
- **ChainConf** — the per-segment `register_confidence` is the natural input; a chain crossing a
  register breakpoint should be penalised, and a chain inside a segment should not.

## The honest counter-case, stated in full

If someone argues that all of this is bookkeeping, the strongest version of their case is: the
monomer lattice result is *predicted by* the existing unequal-crossing-over literature (PMID
27510565 reports HOR variants differing by an integral number of monomers), so we have quantified a
known mechanism rather than found a new one; and the "phase rescue" itself follows from the cyclic
definition of a HOR. We accept both points — they are why our novelty table classifies those two
findings as *confirms-known* and *extends-known* rather than new. What survives as candidate-new is
narrower: the non-directional character of the offset (with an exponent that excludes both the
directed-drift and the unbiased-walk value), the arithmetic origin of apparent drift, the
graded family boundary, and the local stability that makes a compact segment representation
possible.
