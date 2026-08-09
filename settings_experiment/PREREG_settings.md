# Pre-registration: which aligner settings drive the instability blocks?

*Written 2026-08-08, BEFORE any sweep output was produced or inspected.*

## The question

116 Mb of the human reference is classified "hard to align" purely because the placement of a
high-quality assembly changes when minimap2 settings change. The sequence itself looks ordinary. This
experiment asks: **is the disagreement caused by a consistent, identifiable subset of settings?**

## Why it matters

If a consistent subset is responsible, then a substantial share of what is currently counted as
unalignable human reference is a property of how alignability is measured, not of the genome. If
instead every setting disagrees with every other in an unpatterned way, the difficulty is real and
lives in the data.

## The eight settings

| name | command | what it varies |
|---|---|---|
| `asm5` | `-x asm5` | preset tuned for ~5% sequence divergence |
| `asm10` | `-x asm10` | preset tuned for ~10% divergence (the reference arm) |
| `asm20` | `-x asm20` | preset tuned for ~20% divergence; k=19 w=10, different seeding |
| `asm10_z10` | `-x asm10 -z 400,50` | raise z-drop: extend alignments further before giving up |
| `asm10_zlow` | `-x asm10 -z 100,50` | lower z-drop: terminate extension sooner |
| `asm10_rwide` | `-x asm10 -r 100000,1000000` | widen chaining bandwidth |
| `asm10_rnarrow` | `-x asm10 -r 500,20000` | narrow chaining bandwidth |
| `asm10_g` | `-x asm10 -g 20000` | raise max gap for chaining |

Each is verified independent before use: no two may produce an identical set of primary alignment
blocks on a test region. A prior run in this project found one nominal arm was byte-identical to
another, which would have inflated the apparent breadth of the sweep. Indexes are built from FASTA
per run rather than reused, because a prebuilt minimap2 index silently overrides command-line `-k`
and `-w`; asm20 uses w=10 while asm5 and asm10 use w=19 (verified directly from minimap2: asm5
`kmer size: 19; skip: 19`, asm10 `19; 19`, asm20 `19; 10`).

## What counts as a placement, and as agreement

For each 10 kb reference window and each setting, the **placement** is the triple (query contig,
strand, projected query position) of the primary alignment covering that window. Two settings
**agree** on a window when they report the same contig, the same strand, and projected positions
within **100 kb**. Tolerance rather than exact coordinates is required: linear interpolation across a
long alignment block accumulates indel-induced drift, and a prior run using hard coordinate buckets
scored unanimous agreement as disagreement, inflating one class four-fold.

A setting that produces **no** alignment for a window is recorded as absent, not as disagreement;
presence/absence is analysed separately from placement disagreement.

## Hypotheses, fixed in advance

**H1 — consistent subset.** A fixed subset of settings disagrees with the majority, and it is
*the same subset* across all 12 blocks. Prediction: pairwise agreement clusters into two groups, and
the block-by-setting map shows vertical stripes (setting-driven), not horizontal ones.

**H2 — structural difference.** Disagreement is driven by the block *boundaries* — a large
rearrangement between this genome and the reference that settings resolve differently — while
interiors agree. Prediction: disagreement concentrates within a few windows of block edges.

**H3 — unpatterned.** No consistent subset and no boundary concentration; settings disagree
idiosyncratically window by window. This is the "difficulty is real" outcome.

## Falsification criteria, fixed in advance

- **H1 is supported** only if the same setting subset accounts for the majority of disagreement in at
  least 10 of the 12 blocks. Fewer than 10 falsifies it as a general explanation.
- **H1 is falsified** if the mean pairwise agreement between settings within the instability blocks
  shows no bimodality — specifically if a two-cluster split of the agreement matrix does not separate
  settings better than a random two-way split of the same settings (permutation test, 1,000 draws).
- **H2 is supported** only if disagreement rate within 5 windows of a block edge exceeds the interior
  rate by a factor of 2 or more, with a non-overlapping bootstrap interval.
- Any result must survive the **control**: matched confidently-aligned regions on the same
  chromosomes, of the same size distribution, analysed identically. If the same setting subset
  "disagrees" there too at a similar rate, the finding is about the settings in general and not about
  these blocks.

## What this experiment cannot settle

It cannot show that any particular placement is *correct*. It measures which settings disagree, not
who is right. Establishing correctness would need orthogonal evidence — a different sequencing
technology, or an independent assembly of the same individual. It is also one individual, one
reference, and one aligner; a consistent subset here would be a property of minimap2's parameter
space, not a general fact about alignment.
