# Why 116 Mb of the human genome looks unalignable, and what is actually going on

### Testing whether particular alignment settings are responsible

*2026-08-08 · about a 15-minute read · no prior background assumed*

---

## The one-paragraph version

When you align a person's assembled genome to the human reference, about **one base in seven** cannot
be placed confidently. Most of that is repetitive DNA where several positions genuinely fit equally
well. But **116 Mb of it is different**: the sequence is unremarkable, it aligns cleanly, and yet the
answer changes when you change the alignment software's settings. That is either a real property of
the genome or an artefact of how we measure. This document tests which, and the answer is neither of
the two things I expected: **the settings never disagree about which piece of DNA a window came from,
only about where along that piece it sits — and the disagreement is an arithmetic artefact of how
"the same place" was defined.**

---

## 1. What the question is

A **reference genome** is a standard human sequence used as a coordinate system. An **assembly** is a
particular person's genome, reconstructed from sequencing data into long pieces called **contigs**.
Aligning one to the other means deciding, for each stretch of reference, which piece of the person's
genome corresponds to it.

The alignment software used here is **minimap2**, and like most such tools it has adjustable
settings. Three matter for this experiment:

**Presets** (`asm5`, `asm10`, `asm20`) tune the aligner for sequences expected to differ by roughly
5%, 10% or 20%.

**Z-drop** controls when the aligner gives up extending an alignment through a bad patch.

**Chaining bandwidth** controls how far apart two matching seeds can be and still be joined into one
alignment. **Long-join bandwidth** is a second, larger distance governing whether two already-built
alignment segments are merged. Both are set by the same option, `-r`, which is why they are easy to
confuse — and only the second one changes where sequence is placed.

**Three words this report keeps strictly separate.** They are easy to run together, and the whole
result depends on the difference.

*A setting* is one configuration of the aligner — one specific combination of preset, z-drop and
bandwidth values. Eight were used for the original classification; eighteen were tested here.

*Two settings **differ*** when they produce different output at all. This is a fact about the
software, and §3 shows that fewer of them differ than was assumed.

*Two settings **disagree about a window*** when both place it, but not in the same spot. This is the
quantity the classification was built on. It says nothing about which one is right — and this report
never claims any placement is correct or incorrect, only whether two settings landed in the same
place.

Earlier work classified every 10 kb window of the reference as confidently aligned, ambiguous, or
failed, using eight settings and asking whether they agreed. **116 Mb was flagged purely because
settings disagreed** — everything else about it looked fine. The obvious question: *which* settings?

---

## 2. How the experiment was designed, before any result existed

The design was written down and fixed before the alignments were run, because "which settings
disagree" is exactly the kind of question that invites finding a pattern after the fact. The
pre-registration is included as a companion file.

**Three competing explanations, each with a stated way to be wrong:**

**A consistent subset.** A fixed group of settings disagrees with the rest, in the same way
everywhere. Declared supported only if **the same subset accounted for most disagreement in at least
10 of the 12 blocks**.

**A structural difference.** Something about this person's genome differs from the reference — a large
inversion or insertion — and settings resolve its edges differently. Declared supported only if
disagreement near block edges ran at **twice** the interior rate or more.

**Genuinely unpatterned.** No subset, no edge effect; the difficulty is real.

**The control that makes the result mean anything.** Everything was run identically on **11,497
confidently-aligned windows on the same nine chromosomes**. If a setting misbehaves there too, it is
a globally odd setting, not evidence about these blocks.

---

## 3. Six of the settings turned out to produce identical output

Before measuring anything, I checked that the eight settings actually differ. Aligning the same data
under all eight and comparing the raw output byte for byte:

| group | settings | distinct? |
|---|---|---|
| 1 | `asm5`, `asm10`, z-drop raised, z-drop lowered, min-DP-score 200, secondary reporting on | **all six produce byte-identical output** |
| 2 | `asm20` | distinct |
| 3 | long-join bandwidth (each value tested) | distinct |
| 4 | chaining bandwidth narrowed alone | distinct output (18,619 blocks vs 18,563) |
| 5 | max gap, min minimizers, min chain score | each distinct |

Across **18 settings tested in total, 13 produce distinct alignments**.

**Of the original eight, only five produce different output**, and the wider set behaves the same way.
Changing the divergence preset between 5% and 10%, moving the z-drop threshold in either direction,
raising the minimum alignment score, or turning on secondary-alignment reporting all change nothing
at all on this data.

This matters for how the original score was computed. That score was the fraction of the eight settings
that placed a window in the same spot — so a window placed identically by `asm5`, `asm10` and both
z-drop variants scored 4/8, when those four are one answer counted four times. The real figure is 1/5.
The direction of the error is fixed: copies can only push a score *up*, never down. So this does not
mean any recorded disagreement was invented — it means agreement was easier to reach than the score
implied.

---

## 4. What the settings actually disagree about

![What a disagreement is]({{artifact:c8f25e8e-3ae0-45e9-8e7f-b0a7baf9b5b2}})

*Figure 1. Left: the anatomy of a disagreement. Right: how far apart the two answers are, for the
instability blocks (red outline) and for confidently-aligned control sequence (grey). Both
distributions are drawn from 11,490 and 11,495 windows respectively.*

Across all 11,497 windows in the 12 blocks, and all 11,497 control windows:

**Not one window was placed on a different contig by different settings.** Zero, in both groups. The
settings never disagree about which piece of the person's genome a stretch of reference came from.

**Strand disagreements: 5 windows out of 11,497.** Essentially none.

What they disagree about is position along the contig, and the disagreement is bounded:

| | instability blocks | confident control |
|---|---|---|
| median distance between answers | **151 kb** | 39 kb |
| 99th percentile | 853 kb | 449 kb |
| largest anywhere | 0.88 Mb | 0.64 Mb |

The blocks differ from ordinary sequence in **degree**, not in kind. The size of that difference is
not constant: at the 10th percentile of windows the blocks are 12× further apart, at the median 3.9×,
at the 99th percentile 1.9×.

---

## 5. Which setting, and the control that qualifies the answer

![Agreement matrices]({{artifact:3024e449-94ed-4de7-b996-9ff9b2ce707f}})

*Figure 2. Agreement between every pair of settings, inside the blocks (a) and in matched confident
sequence (b), and block by block (c). Numbers are the fraction of windows the pair placed in the same
spot.*

Six of the eight settings agree with each other on **99.2% or more** of windows; call them the
majority. The remaining two — the two bandwidth variants — depart from that majority, but for
different reasons, and only the control tells them apart:

**One parameter accounts for the whole effect, and it is not the one it appeared to be.** The setting
labelled "bandwidth narrowed" sets `-r 500,20000`, which changes two things at once: the chaining
bandwidth (500) and the long-join bandwidth (20,000). Running each separately separates them:

| what was narrowed | agreement with the default |
|---|---|
| both (the original setting) | 0.332 |
| chaining bandwidth only | **1.000 — every window within 100 kb of the default** |
| long-join bandwidth only | **0.332 — the entire effect** |

The long-join bandwidth controls how far apart two alignment segments can be and still be joined into
one. Testing it across a range confirms it drives the placements, though not smoothly: disabling it
gives 0.157 agreement, 20 kb gives 0.332, 50 kb gives 0.225, 200 kb gives 0.619, 500 kb gives 0.505.
The value is not monotonic, so this is a parameter that reorganises the alignment rather than
loosening or tightening it by degree.

![Extended settings]({{artifact:77539a35-b604-42d8-98e5-b2d874ed344e}})

*Figure 3. Every setting tested against the default. Left: five of the seventeen produce output
identical to the default. Right: agreement as the long-join bandwidth is varied, with the preset's own
value (100 kb) marked.*

**Widening both bandwidths is a different case.** It disagrees with the default everywhere: 42.5% in
control sequence versus 45.5% in the blocks — slightly *better* inside them. It is a setting that
behaves oddly across the whole genome, and without the control it would have looked block-specific.

**But the pre-registered test fails.** The narrow-bandwidth effect appears in **7 of the 12
blocks**, not the 10 required. The other 5 show agreement of 1.00 even under that setting — there is
no middle ground: a block is either heavily affected (agreement ≤ 0.50) or untouched. So a
single consistently-implicated setting is **not** a sufficient explanation, and it is reported as failing its own
criterion rather than rescued by relaxing it.

**The structural explanation also fails.** Disagreement near block edges runs at
0.50 against
0.53 in the interior — a ratio of
0.94,
where the criterion required 2.0 or more. Disagreement is spread evenly through these blocks, not
concentrated at their boundaries.

---

## 6. The threshold decides the answer

Two answers were counted as "the same place" if they fell within 100 kb. That is a wide margin, so
here is the full range, from 1 kb up to 2 Mb:

| answers count as agreeing if within… | instability blocks | confident control |
|---|---|---|
| 1 kb | 0.015 | 0.058 |
| 2 kb | 0.038 | 0.080 |
| 5 kb | 0.063 | 0.144 |
| 10 kb | 0.070 | 0.214 |
| 20 kb | 0.083 | 0.335 |
| 50 kb | 0.173 | 0.568 |
| 100 kb | 0.332 | 0.782 |
| 150 kb | 0.494 | 0.884 |
| 200 kb | 0.676 | 0.903 |
| 300 kb | 0.676 | 0.952 |
| 500 kb | 0.757 | 0.996 |
| 750 kb | 0.944 | 1.000 |
| 1.0 Mb | 1.000 | 1.000 |
| 1.5 Mb | 1.000 | 1.000 |
| 2.0 Mb | 1.000 | 1.000 |

![Tolerance]({{artifact:9aff1be8-8608-4864-a6db-a75e2838db89}})

*Figure 4. Left: agreement against the chosen threshold, with 95% intervals. Right: the distance
between the two answers at each percentile of windows, on a log scale.*

Three things follow.

**A strict threshold fails everywhere.** At 1 kb, agreement is 1.5% inside the blocks — but only 5.8%
in ordinary confidently-aligned sequence. No aligner setting reproduces a position to the kilobase,
anywhere in the genome. A tight threshold does not separate hard sequence from easy sequence; it
fails both.

**A loose threshold fails to discriminate.** At 1 Mb everything agrees, in both groups. There is no
window anywhere in these 116 Mb where two settings place sequence more than 0.88 Mb apart, on a
different contig, or on a different strand.

**The separation is widest in between.** At 50–150 kb the two groups are furthest apart — 17.3% versus
56.8% at 50 kb, 49.4% versus 88.4% at 150 kb. The 100 kb threshold sits inside that window, which is
why it produced a strong-looking result. It was chosen before these measurements and not tuned, but a
different reasonable choice would have given a different headline number.

The gap between the groups is not a constant factor either. At the 10th percentile of windows the
blocks drift 12× further than controls; at the 99th, 1.9×. Whatever distinguishes these regions
affects the *typical* window more than the worst one.

## 7. What this does and does not settle

**Settled:** the instability in these blocks is not competing placements. No contig conflicts, no
strand conflicts, no boundary effect, bounded drift, and it disappears entirely under a threshold
change. Of the three explanations set out in advance, the consistent-subset one is partly right —
one setting is clearly implicated — but fails its own threshold, and the structural one is falsified.

**Partly a measurement artefact.** Three of the eight settings were duplicates, and the disagreement
that remains is the effect of a fixed 100 kb threshold applied to a position estimate that varies by
more than that. Both point the same way: part of what was counted as unalignable here reflects how
alignability was measured rather than the DNA.

**Not settled: which answer is right.** This experiment measures whether settings agree, never
whether they are correct. All eight could be wrong together. Establishing correctness needs
independent evidence — a different sequencing technology, or an independent assembly of the same
person.

**Not settled: why the positions move further here.** The obvious explanation — that a position
estimated by interpolating across a long alignment accumulates error, so longer alignments drift more
— is wrong. Tested directly, the distance between the two answers is *negatively* correlated with the
length of the enclosing alignment block (Spearman ρ = −0.168, p = 3×10⁻⁵, n = 600). What does happen
is that the two settings cut the genome into blocks at different places, so a window is measured
against a different stretch of sequence under each: the enclosing block has different boundaries for
99.1% of windows in the blocks. But it is 97.0% in ordinary sequence too, so that explains the
mechanism without explaining the excess. This is the open question.

**Scope.** One individual (NA19240, a Yoruban genome sequenced by the Human Pangenome Reference
Consortium), one reference (T2T-CHM13v2.0), one aligner, one haplotype, and 10 kb windows. A
consistent finding here is a fact about minimap2's parameter space on this data, not a general law.

---

## 8. What to take away

**Six of eighteen settings produced identical output.** A score counting how many settings agree will
read high if several of them are the same setting under different names. Check that a sweep varies
what you think it varies.

**One parameter matters: the long-join bandwidth.** Presets, z-drop, minimum score and secondary
reporting changed nothing on this data. Narrowing the chaining bandwidth alone changed the alignment slightly but moved no window
appreciably.
Narrowing the long-join bandwidth alone reproduced the entire effect.

**A control removed one of the two suspects.** Widening the bandwidth looked
block-specific until the same measurement was run on ordinary sequence.

**The instability is imprecision, not disagreement.** Nothing here places sequence in two different
places; it places it in one place, to within about a megabase.

**A threshold created the phenomenon it was measuring.** Move it from 100 kb to 1 Mb and the 116 Mb
of instability disappears. The threshold was reasonable and pre-specified — it was still doing the
work.

---

*All alignment outputs are cached: each setting's result is keyed by its exact command line in
`sweep/cache/manifest.tsv`, so re-running the analysis recomputes only settings that changed. Every
number here is measured. The eight settings, the agreement definition, the three hypotheses
and their falsification criteria were fixed in writing before any alignment was run; that document is
included alongside this one. Underlying per-window placements for all 8 settings, both for the blocks
and the matched control, are released as data files.*
