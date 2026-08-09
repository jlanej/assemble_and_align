# Four kinds of hard-to-align region, side by side

### Centromeres, telomeres, alpha satellite and acrocentric short arms, shown as dot plots and labelled by origin

*2026-08-09 · no prior background assumed*

---

## What this shows

About one base in seven of the human reference cannot be confidently aligned even from a high-quality
assembly of a healthy person. This document takes the regions most often named as the difficult ones —
centromeres, telomeres, alpha satellite and the short arms of the acrocentric chromosomes — and shows
what each actually looks like, with every panel labelled by which satellite family the reference
annotates there.

A **dot plot** here compares a region against itself: the region is cut into tiles, and each pair of
tiles is shaded by how much sequence they share. A dark square away from the diagonal means those two
parts of the region contain much the same sequence. Ordinary unique DNA gives a bare diagonal.

![Category map]({{artifact:e41abcf6-1a7b-46a8-ad16-4e4e681e0cf2}})

*Figure 1. Where the five categories sit, and how much sequence each contributes.*

## The categories overlap, so they are assigned in order

These four names are not mutually exclusive: 86% of hard-to-align sequence on acrocentric short arms
is also satellite, and alpha satellite is itself centromeric. Every region is therefore assigned to
exactly one category, in this fixed order:

**1 — Model-filled rDNA.** Sequence the reference represents with a repeated model rather than assembled
reads. Taken out first, because it is not observation.

**2 — Acrocentric short arm.** The first 12 Mb of chr13, 14, 15, 21 or 22.

**3 — Telomeric.** Within 500 kb of a chromosome end.

**4 — Alpha satellite.** More than half the region annotated `hor`, `dhor` or `mon`.

**5 — Other centromeric satellite.** More than half annotated as any other satellite family.

Together these cover **243.5 Mb, 59% of all hard-to-align sequence**.

---

## The panels

![Grouped dot plots]({{artifact:ab730414-e6b5-4118-a9f4-e051dbdac8c4}})

*Figure 2. One row per category. Within a row, panels run left to right in order of how much sequence
their structural class contributes to that category, so the leftmost panel is the most representative
one. Each panel names the region, its size, its structural class, and the satellite family annotated
there. The two densest arrays are drawn on a compressed shading scale, marked in the panel, because at
the common scale they saturate to solid black.*

**Alpha satellite (63.0 Mb).** The dense lattice, and the most
internally repetitive sequence in the set — median self-similarity
0.238, two orders of magnitude above the others. The leftmost
panel is a 2.6 Mb higher-order repeat array where essentially every position resembles many others.
98% of this sequence has more than one equally good placement.

**Other centromeric satellite (113.1 Mb).** The largest category by
sequence, and the most varied: HSat3 arrays with visible block structure, an HSat1A array, and a
majority of small regions with no internal repetition at all (median self-similarity
0.002). Half of it — 51% —
was never placed by the assembly at all.

**Acrocentric short arms (21.9 Mb).** A mixture rather than a
type: a 3.3 Mb alpha-satellite array, a beta-satellite block, and stretches with no repeat structure.
This category has the highest instability of the four real ones
(59% of its sequence changes placement with aligner settings).

**Telomeric (5.1 Mb).** The smallest category and the least like the others.
Mean region size 63 kb, median self-similarity
0.002 — the same as ordinary sequence — and only
15% uncovered against about half for the satellite categories. **Every one
of the 23 chromosomes has a hard-to-align region within 500 kb of an end**, but these are small and
mostly not repetitive: they are hard because their sequence has near-copies elsewhere in the genome,
which a self-comparison cannot show.

**Model-filled rDNA (40.4 Mb), shown separately and greyed.** All five
regions lie on acrocentric short arms. In this sequence consecutive repeat units are bit-for-bit
identical, because the reference represents these arrays with a model rather than assembled reads. Any
statistic computed over it describes the model. It is shown so a reader can see what it looks like,
and kept out of every comparison above.

---

## What the panels are and are not evidence of

A dot plot of a region against itself shows repetition **inside** that region. It cannot show that a
region resembles somewhere else in the genome — which is the actual reason most of the telomeric and
dispersed-paralogy regions are hard. Where a panel looks empty, the difficulty is real but lives
outside the frame.

The three percentages on each panel come from aligning one assembly (NA19240, maternal haplotype,
Human Pangenome Reference Consortium) to T2T-CHM13v2.0 under eight minimap2 settings: what fraction of
the region's windows were never placed, had more than one equally good placement, or changed placement
between settings. "Hard" throughout means contested, not wrong — nothing here shows any assembly is
incorrect.
