# A visual primer to hard-to-align DNA

### What the difficult parts of the human genome look like, and why there are two kinds

*2026-08-07 · about a 10-minute read · no prior background assumed*

---

## The one-paragraph version

Reading a person's genome means taking DNA fragments and working out where in the human reference
each one belongs. For most of the genome this is easy. For about **one base in seven it is not** — the
sequence is either repeated so faithfully that several positions fit equally well, or it is perfectly
ordinary sequence whose position is nonetheless pinned down less precisely than the measurement
assumed.
This document shows what both look like, using a single picture type you can learn in two minutes.

---

## 1. The one picture type you need

A **dot plot** compares a piece of DNA against itself. Slide a window along the sequence; every time a
short stretch of letters reappears somewhere else, put a dot at the coordinates of both occurrences.
Nothing else is happening — it is a map of "what recurs where."

Because every position matches itself, there is always a diagonal line from corner to corner. **The
diagonal is not information.** Everything interesting is off it.

The six sequences below were built with known structure, so you can check the reading against the
construction.

![Reading key]({{artifact:d57dec88-7265-4f5d-bdab-93b283f28b6b}})

*Figure 1. Six synthetic sequences, each 6 kb, compared against themselves. Black dots mark a 31-letter
word recurring in the same orientation; red marks the reverse-complement. Built with a fixed random
seed; the repeat unit and block sizes are exactly as stated.*

Four things to take from it:

**Empty except the diagonal** means every stretch of sequence is unique. This is what most of the
genome looks like, and it is the easy case.

**Evenly spaced parallel diagonals** mean a tandem repeat — the same unit, over and over. The gap
between lines is the length of the repeating unit. In the perfect-tandem panel the unit is 300 bp, and
the lines sit 300 bp apart.

**Two spacings at once** mean a hierarchy: a small unit repeated inside a larger unit that is itself
repeated. The synthetic panel has a 171 bp monomer inside a 1,026 bp higher-order unit, and the
dominant off-diagonal offsets come out at exactly 1,026, 2,052, 3,078, 4,104 and 5,130 bp. This is the
architecture of human centromeres.

**An isolated square off the diagonal** means one block of sequence appears twice. If the square runs
the other way and is red, the second copy is flipped — an inverted duplication.

That is the whole vocabulary. Everything below is these four patterns in real DNA.

---

## 2. What "hard to align" means here, concretely

Take a very good assembly of a healthy person's genome — one built from long sequencing reads, good
enough that most chromosomes are reconstructed end to end. Now try to place it against the reference.
Chop the reference into 10,000-base windows and ask, for each window, four yes/no questions:

| question | what a "no" means |
|---|---|
| Did anything from the assembly land here at all? | the sequence is missing or unplaceable |
| Was there a single clear best place for it? | several positions fit about equally well |
| Did it land in one continuous piece? | the placement is shattered or contradictory |
| Do you get the same answer with different aligner settings? | the result depends on your software choices |

A window that answers "yes" four times is **confidently aligned**. Anything else is not. Running this
over the whole reference: **86.4% confident, 8.1% unclear, 5.5% failed.** Joining up the
non-confident windows that touch each other gives **1,341 regions covering 414 Mb** — roughly one
base in seven of the human reference, from a good assembly of a healthy person.

Two things this measurement is *not*. It does not say the assembly is wrong in those regions — only
that its placement is contested. And "different aligner settings" means eight reasonable
configurations of the same standard tool, not deliberately broken ones.

---

## 3. The eight patterns

Sorting those 1,341 regions gives eight recurring types. Six are defined by what their dot plots look
like; the remaining two — the ones whose sequence shows nothing — are defined instead by *which* of the
four questions they fail. One
typical example of each is below. Each is the region closest to its class's median on the four failure
percentages, the sequence-shape measures, **and region size**, so no panel is an unusually large or
unusually clean member of its class.

![The eight classes]({{artifact:65c53df7-7ad5-49ea-ab27-ec4b9ce7fba3}})

*Figure 2. One typical region per class, compared against itself. These are coarse-resolution views:
the region is cut into tiles and each pair of tiles is scored by how much sequence content they share,
so a dark square means "these two parts of the region look alike." Percentages give the fraction of the
region's windows failing each of the questions in §2.*

An important limitation to notice while reading Figure 2: **the four classes with red borders cannot
be told apart by this picture at all.** Their off-diagonal similarity is 0.0008 or below — visually
identical near-empty squares. They are separated by *why* they fail, not by what a self-comparison
shows, because their repeated content lives elsewhere in the genome or the difficulty is not in the
sequence. A dot plot is the right tool for the top row and the wrong tool for the bottom row.

Reading them in order of how much of the genome they cover:

**Instability, no sequence signal** (116 Mb) — blank. The DNA is unremarkable, the assembly covers it, and the placement is unambiguous. Essentially all of it fails the last question: change the settings and the reported position moves. Section 4 shows what that movement turns out to be. Continuity is the one caveat, and it is not a clean split: 94 Mb of the 116 places in one continuous piece throughout, a further 21 Mb does so for most but not all of its windows, and 11 small regions totalling 0.2 Mb largely fail. Weighted by sequence, 0.4% of the class lands out of order ("non-colinear"). This is the largest surprise in the whole analysis and §4 is about it.

**Mosaic transition** (111 Mb) — also near-blank, but for the opposite reason. There is no internal repetition *within* the region, yet its placement is contested, because its close relatives live elsewhere in the genome. A dot plot of a region against *itself* cannot show you that.

**Homogenised HOR array** (97 Mb) — the dense lattice. *Satellite* is DNA made of a short unit repeated thousands of times; a *higher-order repeat* (HOR) is the centromeric version, where a block of several such units is itself the repeating thing. Copies here are so alike that essentially every position matches many others. Maximum ambiguity.

**Heterogeneous satellite** (30 Mb) — the same lattice, degraded. Copies have drifted apart, so the pattern is patchy rather than uniform.

**HSat3, uncovered** (28 Mb) — a different satellite family, with structure interrupted by blank bands. Distinctive because coverage failure dominates it: 87% of this class's sequence was never placed at all, the highest of any class. (The panel in Figure 2 shows 61%, because that is one typical region rather than the class total.) Satellite suffers this generally — 57% for the HOR arrays, 49% for heterogeneous satellite — but nowhere as heavily.

**Dispersed paralogy** (28 Mb) — many small regions, faint scattered specks. *Paralogues* are near-copies of a stretch of DNA sitting at different places in the genome; these are the duplicated blocks whose copies are elsewhere, so the self-comparison is nearly empty.

**Mixed / unattributed** (3.4 Mb) — ordinary-looking sequence that is simply **absent from the assembly**: the median region here has 100% of its windows never placed, with no ambiguity and no instability. It fits neither of the two branches in §4, so it is kept as its own category rather than forced into a neighbour.

**Graded decay, short period** (0.4 Mb) — smallest class. A short repeating unit whose similarity falls off steeply with distance: nearby copies are alike, distant ones are not.

---

## 4. The part that reframes the problem

Two of those classes cover most of the difficulty, and they fail for different reasons.

![Two mechanisms]({{artifact:4ef4a715-8a05-4c5a-a76c-540c6f9c3c4f}})

*Figure 3. Left to right: ordinary confidently-aligned sequence; an ambiguity-driven region; an
instability-driven region; and the failure profile of the two groups, **weighted by megabases rather
than by region count**. Off-diagonal similarity is the mean tile-pair score, i.e. how much a region
resembles itself away from the diagonal.*

**295 Mb is ambiguity-driven.** These are the repeats. **96%** of that sequence has more than one
equally good placement. You can see the problem: the dot plot is full of structure, and that structure
*is* the ambiguity — when a thousand positions look alike, no aligner can tell you which one is right.
This sequence is often hard in other ways too: 41% of it is never placed at all and 48% also changes
with settings.

**116 Mb is instability-driven, and it looks like nothing at all.** Mean off-diagonal similarity
**0.011**, against **0.008** for ordinary sequence that aligns perfectly well. Side by side they are
indistinguishable. **99%** of this sequence gets a different answer when aligner settings change, while only
3% is ambiguous, 0.1% is uncovered and 0.4% is non-colinear.

The two groups are not clean opposites — ambiguous sequence fails several questions at once. What
separates them is that the instability group fails essentially nothing else — 3% ambiguous, 0.1%
uncovered, 0.4% out of order — while failing reproducibility almost universally. That last failure
turns out to be a matter of precision rather than of conflicting answers; the rest of this section
shows why.

That difference matters practically. Ambiguity-driven difficulty is a property of the genome, and no
amount of better software removes it — the information genuinely is not there. Instability-driven
difficulty is not visibly a property of the sequence at all, and testing it directly (below) showed it
is mostly a property of the measurement rather than the DNA. **Calling both "hard to align" hides that they need opposite fixes.**

Honesty about the second one: **it has since been tested directly, and it is largely a measurement
artefact.** Re-running the alignment under all eight settings across 99.3% of this sequence
(11,497 windows in the 12 largest regions) showed that the settings never disagree about *which*
piece of the person's genome a window came from — not once, in any window. They disagree only about
where along that piece it sits, by a median of 151 kb and never by more than 0.9 Mb.

Two answers were counted as "the same place" only if they fell within 100 kb of each other. That
threshold decides the result: at a 1 kb threshold agreement is 1.5%, but ordinary confidently-aligned
sequence only reaches 5.8% — no setting reproduces a position to the kilobase anywhere in the genome.
At 1 Mb both reach 100%. The 100 kb choice sits in the range where the two groups differ most.

The reason is that the two settings cut the genome into alignment blocks at different places, so the
same window is measured against a different stretch of sequence and lands at a different offset. That
happens almost everywhere — for 99.1% of windows here and 97.0% of ordinary confidently-aligned
windows — so it explains the effect but not why these regions are worse. Only one parameter does this:
the long-join bandwidth, which controls how far apart two alignment segments can be and still be
joined. Narrowing it alone reproduces the whole effect; narrowing the other bandwidth parameter
changes nothing. Separately, six of eighteen settings tested turned out to produce identical output,
so a score counting "how many settings agree" was counting the same answer more than once.

So this 116 Mb is not sequence that aligners place in two different spots. It is sequence where the reported position
varies by more than the 100 kb the measurement allowed for. What remains unexplained is *why* the positions move further here than in ordinary sequence: the
blocks are cut differently almost everywhere, so that alone does not single these regions out. A
companion report documents the experiment in full.


---

## 5. What to take away

**A dot plot is a map of what recurs where.** Diagonals mean tandem repeats, their spacing is the
repeat unit, off-diagonal squares mean duplicated blocks, red means inverted.

**About one base in seven of the human reference cannot be confidently aligned** even from a good
assembly of a healthy person.

**That difficulty is two different phenomena.** 295 Mb is genuinely ambiguous repetitive sequence;
116 Mb looks entirely ordinary and fails almost entirely on reproducibility — which turned out to be
mostly a measurement artefact, not competing placements.

**A region can be hard without looking hard.** The largest single class by sequence has dot plots
indistinguishable from sequence that aligns fine. Visual inspection alone would miss it entirely.

**"Hard" means contested, not wrong.** Nothing here shows an assembly is incorrect — only that tools
disagree about where its sequence belongs. For the instability class, even that turns out to overstate
it: the tools agree on which piece of DNA is involved and differ only on the position estimate.

---

*Every number here is measured, not estimated. The measurements come from one assembly (NA19240, a
Yoruban individual sequenced by the Human Pangenome Reference Consortium; the classification shown
here uses the maternal copy) aligned to the finished human reference T2T-CHM13v2.0 with minimap2
under eight settings, of which five turn out to be genuinely distinct. A companion
technical report documents every threshold, uncertainty interval and limitation; nothing in this
document depends on having read it.*
