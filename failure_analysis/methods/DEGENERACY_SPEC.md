# DEGENERACY_SPEC.md — what "no single true alignment" means, and how each kind is measured

**Pre-registered.** Written and saved before any of the measurements in Steps 2–3 were run.
The only quantities inspected beforehand are those the parent supplied in the brief (the
`s2/s1` regime tabulation) and its reproduction from `trichotomy_mat_primary.parquet`, which
is a verification, not a new measurement.

Substrate: NA19240 (HPRC release2 v1.0.1, maternal primary arm unless stated) against
T2T-CHM13v2.0. Unit: the same 305,492 fixed 10 kb CHM13 windows used by the trichotomy.
Every cut below is labelled DESCRIPTIVE (fixed a priori from the quantity's meaning) or
VALIDATED (chosen on held-out data). No cut in this document is VALIDATED; all are
DESCRIPTIVE, and any predictive performance reported against one is reported with the
threshold-free statistic (AUC) alongside, plus a chromosome-holdout split.

## 0. The claim under test

The hypothesis is *not* "alignment is hard here". It is stronger and different: that for some
loci **the object "the correct alignment" does not exist** — not as a fact about tool quality
but as a fact about the sequence. A hypothesis that strong needs to be decomposed, because
there are four logically distinct ways it can be true and they have different consequences.

A region is **DEGENERATE** if the map from (reference window, assembly) to alignment is
not a function to a single answer — i.e. two or more answers are indistinguishable *by the
criterion in question*. The four criteria below are the four senses of "indistinguishable".

## 1. (a) SCORE DEGENERACY — several placements, (near-)equal score, one fixed objective

*Definition.* Under a FIXED scoring objective, ≥2 placements of the same reference window
exist whose alignment/chaining scores differ by less than a margin δ.

*Measurement.* Windowed geometry (the 10 kb CHM13 window is the QUERY, the NA19240 assembly
is the target — this is the only geometry in which a score ratio is a per-locus quantity;
see TRICHOTOMY_SPEC addendum 1). Two operationalisations:

- **D1 — ratio form.** `s2s1_locus` = best-secondary chaining score / primary chaining score,
  already computed for all 305,492 windows. Regimes (DESCRIPTIVE, taken unchanged from the
  parent's tabulation so they are not re-chosen here): `<0.10` clear winner; `0.10–0.50`
  modest competitor; `0.50–0.90` near-tie; `0.90–0.99` effective tie; `≥0.99`
  **indistinguishable**.
- **D2 — enumeration form.** Re-run minimap2 on the window sequences with secondary
  reporting opened up (`-N 100 -p 0.02 --secondary=yes`) and count, per window,
  `n_near_optimal(τ)` = number of distinct placements whose own chaining score `s1_i ≥ τ ·
  max_i s1_i`, at τ ∈ {0.99, 0.95, 0.90} (DESCRIPTIVE). Distinct = different target sequence,
  or same target sequence but position separated by > 100 kb (the trichotomy's TOL, reused
  deliberately so placement identity means the same thing in both phases).

*Criterion for "score-degenerate".* `n_near_optimal(0.99) ≥ 2`.

*Why D2 and not only D1.* D1 says a tie exists. D2 says how large the tie set is. "Two equal
options" is a coin flip that a better algorithm could plausibly break with more context;
"fifty equal options" is a different scientific claim — there the answer is a set, and no
amount of algorithm improvement collapses it. The distribution of `n_near_optimal` is
therefore the primary new measurement of this track.

*Known confound, declared in advance.* `s2s1_locus` was clipped to 1.0 where the raw ratio
exceeded 1 (multiple primaries each with its own `s1`). So the `≥0.99` bin mixes true
near-ties with clipped >1 values. The count of windows at exactly 1.000 will be reported
separately from the count in [0.99, 1.000), and D2 — which recomputes scores from scratch and
never clips — is the arbiter.

## 2. (b) OBJECTIVE SENSITIVITY — the optimum moves when the scoring function moves

*Definition.* The argmax placement is not stable under change of objective. If which locus
"wins" depends on the gap penalty, then "the true alignment" is a property of the penalty
matrix, not of the sequence pair.

*Measurement.* Realign the same window queries under K objectives spanning both preset and
explicit gap-cost changes: `asm5`, `asm10`, `asm20`, and `asm10` with gap-open/extend
perturbed (`-O` and `-E` scaled up and down). For each window with a primary placement under
**all** K objectives, PLACEMENT_DISAGREE = 1 if the argmax placement is not identical across
all K, where identical = same target sequence, same strand, projected target position within
TOL = 100 kb (DESCRIPTIVE, reused from the trichotomy for comparability).

*Criterion for "objective-sensitive".* PLACEMENT_DISAGREE = 1.

*Distinction that must be preserved.* The parent already showed presets change *segmentation*
(median block length 5.11×) with almost no change in *coverage* (+0.48 pp). Segmentation
change is not objective sensitivity. Only a change in WHICH LOCUS WINS counts here, which is
why the metric is argmax identity and not block geometry.

## 3. (c) REPRESENTATIONAL NON-UNIQUENESS — one placement, several equally valid CIGARs

*Definition.* The placement is unique but the base-level correspondence is not: the same
sequence pair admits multiple alignments of (near-)equal score that differ in where indels are
placed. This is degeneracy even when the score optimum is unique in *value*, and it is the
mechanism behind indel-in-a-repeat left/right-shifting.

*Measurement.* For a random sample of windows stratified by context and by degeneracy regime,
take the window and its single best assembly locus (± flank) and realign that FIXED sequence
PAIR under G gap-cost settings. From each CIGAR build the injective partial map
ref_pos → query_pos. Then, for each pair of settings:

- `col_agree` = fraction of reference positions aligned in BOTH settings that are assigned to
  the SAME query position. `1 − col_agree` is the representational instability.
- `max_shift` and the 95th percentile of |Δquery_pos| over disagreeing positions — the
  distance the representation moves. This extends the prior phase's SV-breakpoint spread
  (62.7 bp easy / 143 bp segdup at p95) from breakpoints to every aligned column.
- `score_spread` = (max − min) alignment score / max, to establish that the alternatives are
  in fact near-tied rather than one being simply worse.

*Criterion for "representationally non-unique".* `col_agree < 0.99` between at least one pair
of settings whose scores are within 1% (DESCRIPTIVE).

## 4. (d) COMBINATORIAL AMBIGUITY — copy assignment in a family of k copies

*Definition.* Where a locus belongs to a family of k ≥ 2 near-identical copies, an alignment
must additionally decide WHICH copy maps to WHICH. The number of assignments whose total
score is within δ of optimal grows super-linearly in k. Where that count is large, "one true
alignment" is not merely hard to find, it is not a well-posed question.

*Measurement.* Copy structure is taken from `{mat,pat}.segdups_eichler.bed`, which is on
NA19240's OWN coordinates (the correct input — reference-coordinate segdups would beg the
question). For each family: measured copy number k and measured inter-copy identity from the
annotation's own fracMatch field. The count of near-optimal assignments is then an
**analytic combinatorial estimate**, not a measurement, and is labelled as such in every
column name (`*_est`), axis label and caption. It is grounded in measured k and measured
identity: the expected score penalty for swapping two copies of length L at pairwise
divergence d is ≈ 2·L·d·(match+mismatch cost), and an assignment is counted near-optimal when
that penalty is below δ·score. Reported as log10 of the count versus k, with the measured
(k, identity) joint distribution shown alongside so the reader sees which part of the space is
actually occupied.

*Criterion.* Reported as a continuous estimate; no binary criterion. A window is flagged
`combinatorial_regime` (a MEASURED flag) if it lies in a segdup family with measured k ≥ 3
and measured min inter-copy identity ≥ 0.98.

## 5. STEP 3 — is degeneracy a property of the SEQUENCE or of the TOOL?

This is the decisive test and it is the one that can fail. Pre-registered structure:

**Aligner panel.** minimap2 2.31 (ours), MUMmer4 nucmer/`--maxmatch` (ours, different
objective: maximal exact anchors + banded extension, no chaining-score heuristic), winnowmap
(HPRC, another group, weighted minimizers explicitly designed to reduce repeat ambiguity),
minigraph-cactus chains (HPRC, another group, graph-based).

**Per-tool degeneracy call.** Defined per tool so that "degenerate" means the same thing:
≥2 placements of the window that the tool itself does not separate.
- minimap2: `n_near_optimal(0.99) ≥ 2` (D2).
- MUMmer4: ≥2 distinct target loci (>100 kb apart or different sequence) each covering ≥50%
  of the window in `show-coords` output of a `--maxmatch` run.
- winnowmap: from the CHM13-coordinate BAM by ranged remote access — ≥2 primary records from
  different query names overlapping the window by ≥50%, OR MAPQ = 0 on the overlapping
  record (winnowmap sets MAPQ 0 exactly when it cannot separate placements).
- minigraph-cactus: ≥2 distinct chains covering ≥50% of the window.

**The pre-registered honesty constraint.** winnowmap and minigraph-cactus were run by HPRC
with asm5-class settings that do not traverse satellite. Where BOTH are SILENT in a
satellite/centromeric window, that silence is a SHARED BLIND SPOT and is **not** evidence of
either agreement or disagreement. Such windows are assigned `EXTERNAL_UNINFORMATIVE` and are
counted in their own bin. **The fraction of the tied set that is EXTERNAL_UNINFORMATIVE is a
headline number reported in the abstract, not a footnote.** It is expected to be large,
because the tied set is 81.4% satellite; if it is large, the correct conclusion is that
external tool-independence CANNOT be established for most of the tied set, and that must be
stated as the result rather than papered over with the aligners that do speak.

**The independent line of evidence that has no blind spot: alignment-free.** A
sequence-intrinsic measure computed on the CHM13 window with NO aligner involved:
- `kmer_multiplicity` — genome-wide multiplicity of the window's 31-mers, from a FracMinHash
  scaled sketch (scale s: 1 in s k-mers retained by hash value) over all of CHM13. This is a
  SUBSAMPLE and will be labelled as such, with s stated.
- `self_kmer_frac` — fraction of the window's own 31-mers that recur within the window
  itself (exact, not sketched): internal tandem structure.
- `entropy`, `gc`, `longest_perfect_repeat_unit` — supporting descriptors.

*Pre-registered prediction.* If degeneracy is sequence-intrinsic, an alignment-free measure
computed without any aligner will separate the tied set from the non-tied set with AUC well
above 0.5. If degeneracy is a minimap2 artefact, alignment-free k-mer structure should carry
little information about it. AUC is reported on a chromosome-holdout split (odd chromosomes
fit / even chromosomes report) so that no threshold or model is tuned on the reported data.
**Falsification condition, stated in advance: AUC ≤ 0.60 on held-out chromosomes would be
evidence against the sequence-intrinsic hypothesis and would be reported as such.**

## 6. Output classification

Every one of the 305,492 windows receives a `degeneracy_class`, assigned by first-match
precedence over the four types (a window can be several; the full boolean vector is retained
in separate columns, the single class is for convenience):

1. `IRREDUCIBLE` — score-degenerate (D1 ≥ 0.99 AND/OR D2 n_near_optimal(0.99) ≥ 2) **and**
   corroborated as not-minimap2-specific by at least one independent line (another tool's
   degeneracy call, or alignment-free k-mer multiplicity above the CHM13 genome-wide 99th
   percentile). This is the set the clinical claim rests on and is deliberately the hardest to
   enter.
2. `SCORE_TIED_UNCORROBORATED` — score-degenerate but tool-independence could not be
   established (typically `EXTERNAL_UNINFORMATIVE`). **Not** merged into IRREDUCIBLE.
3. `OBJECTIVE_DEPENDENT` — not score-tied, but the argmax placement moves between objectives.
4. `REPRESENTATION_ONLY` — unique, objective-stable placement, but base-level representation
   unstable (measured on the sample; extrapolated only where explicitly labelled).
5. `RESOLVED` — none of the above.

## 7. What will NOT be claimed

- No claim that a degenerate window is unassemblable, mis-assembled, or biologically
  interesting. Degeneracy is a statement about the alignment problem, not the genome's
  content or the assembly's correctness.
- No claim of tool-independence in satellite from winnowmap/cactus silence (§5).
- No per-base error rate. If a region has no unique correct alignment, a per-base
  correct/incorrect rate is not defined there — that is the point of the track, and inventing
  one would contradict it.
- The combinatorial counts are estimates, never presented as measurements.
- Single sample, single reference, one assembler pipeline. Nothing here is a population claim.
