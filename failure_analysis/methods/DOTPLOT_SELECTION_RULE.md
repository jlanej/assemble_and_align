# Pre-registered exemplar selection rule — dot-plot track

Written and frozen **before any dot plot was rendered or inspected**. Pool sizes were
measured first (they are needed to define the cells) but no sequence was extracted and no
plot was drawn before this file was committed.

## Rationale

Dot plots are persuasive, which makes them easy to abuse. If exemplars are chosen by
flipping through plots and keeping the striking ones, the resulting figure demonstrates
only that striking regions exist. To avoid that, exemplars here are chosen by a
**deterministic medoid rule** — the window closest to its own cell's centre on the
evidence axes that define the cell — so each panel is *typical of its class*, not extreme.

## Target cells

| id | class | definition |
|----|-------|-----------|
| A  | CONFIDENT | context=unique, C1-C4 all true, s2s1_locus < 0.01, aligned_frac >= 0.99 |
| B  | UNCLEAR   | violated set == {C2_unambiguous} exactly (pool 9,467) |
| C  | UNCLEAR   | violated set == {C4_stable} exactly (pool 11,363) |
| D  | UNCLEAR   | violated set == {C2,C4} exactly (pool 2,332) |
| E  | FAILED    | fired set == {F1_no_placement} exactly (pool 4,582) |
| F  | FAILED    | F2_contradictory fired (pool 3,075; exact-{F2} pool 2,224) |
| G  | FAILED    | F3_shattered fired (pool 143 total — whole-genome rarity class) |
| H  | FAILED    | s2s1_locus >= 0.99 (pool 10,248) |
| I  | UNCLEAR   | s2s1_locus >= 0.99 (pool 4,032) |

## Eligibility filters (applied to every cell, pre-stated)

1. Reference window N-fraction < 0.05 in CHM13v2.0. A window that is mostly N produces an
   empty dot plot by construction and would misrepresent the mechanism.
2. Cells that require an assembly counterpart (A,B,C,D,F,G,I) require `top_qname` non-null.
   Cell E (F1_no_placement) is *defined* by the absence of a placement — 51.03% of FAILED
   windows have no `top_qname` at all — so E is shown self-versus-self plus a targeted
   re-alignment search, and this is stated in the caption.
3. No two exemplars may come from the same CHM13 chromosome unless a cell's eligible pool
   is confined to one chromosome (prevents an accidental single-locus story).

## Ranking within a cell

Evidence vector **v** = (aligned_frac, s2s1_locus, stable_frac, n_qnames, n_blocks).
For each cell, compute the cell median m and cell IQR q per component (IQR floored at a
small epsilon to avoid divide-by-zero on degenerate components). Rank candidates by

    d = sum_j | (v_j - m_j) / q_j |          (L1 distance to the cell medoid)

ascending. Rank 1 is the exemplar. The top 20 per cell are written to
`dotplot_candidates.csv` so the choice is auditable.

## Single pre-stated tie-break

Within the **medoid top-20 only**, prefer a window overlapping a protein-coding gene from
the hg38->CHM13 lifted gene table, and among those prefer a member of a known paralogous
family. This is an interpretability preference applied inside an already-central subset; it
cannot pull the exemplar to an extreme of the evidence distribution. The medoid rank of the
finally chosen window is recorded for every cell so any shift is visible.

## Declared non-goals

- No threshold is tuned here. All class labels and criteria come from the pre-registered
  trichotomy of the previous phase and are used as given.
- Dot plots are **descriptive**. No performance number is computed from the exemplars, so
  there is no train/test leakage to control for.
- k=31 throughout for cross-panel comparability. Consequence, verified analytically and
  empirically: the palindrome channel is *always empty* at odd k, because an odd-length DNA
  k-mer can never equal its own reverse complement. Palindromes are therefore not plotted
  and their absence is not evidence about the sequence.
