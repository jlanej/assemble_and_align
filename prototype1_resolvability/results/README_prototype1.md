# Prototype 1 — a-priori per-locus resolvability / risk map (GRCh38)

Can we tell, from reference annotation alone and before any sequencing, which loci an
assembly-to-reference pipeline will get wrong — and can we say it as a calibrated
probability rather than a flag? This is the computational test of the evidence-phase
finding that 26 of 34 canonical failure modes have no per-locus calibrated confidence.

Everything below is measured on GRCh38 (all 19,369 RefSeq-Select genes on primary
chromosomes). Read-length and accuracy parameters are literature-typical inputs, not
measurements of this study, and every conclusion's sensitivity to them is reported.

## What was built

**Annotation inputs (step A).** The pre-existing `gene_features_hg38.parquet`
(segdup / tandem-repeat / satellite / LINE coverage, CMRG labels, gap distance) was
extended with four measured feature blocks:

| block | file | what is new |
|---|---|---|
| sequence composition | `seq_features_hg38.parquet` | GC fraction, min/max GC in any 1 kb window, longest homopolymer, fraction of bases in runs ≥ 6 and ≥ 10 bp, N fraction — one pass per chromosome over gene body ± 10 kb |
| k-mer uniqueness | `kmer_features_hg38_k21/k51.parquet` | genome-wide **exact** multiplicity of a hash-defined 1/12 sample of k-mer space, for k = 21 and k = 51: unique fraction, median/p90 multiplicity, fraction with multiplicity ≥ 2 and ≥ 5, and longest run of consecutive non-unique k-mers |
| paralog partner structure | `paralog_structure_hg38.parquet`, `panel_paralog_partners.csv` | the actual partner intervals from genomicSuperDups: distinct partner loci (merged within 10 kb), identity to the most similar and second-most similar partner, gene-body-overlap-weighted identity, copy-number estimate, intrachromosomal fraction |
| tandem-repeat unit identity | `str_identity_hg38.parquet` | TRF `perMatch` (adjacent-unit identity) of the longest overlapping array — the parquet previously had array length and copy number but no identity, so the assignment term could not be evaluated for VNTRs |

The k-mer sampling deserves a note because it is easy to misread. We sample k-mer
*space*, not k-mer *positions*: a k-mer is kept iff `splitmix64(canonical_kmer) % 12 == 0`.
Because the predicate depends only on sequence, every occurrence of a kept k-mer is
kept, so the multiplicity reported for a kept k-mer is its **exact** multiplicity over
the indexed reference. Only the *set* of k-mers we can report on is a 1/12 subsample,
so a per-locus unique fraction is an unbiased estimate with binomial error
`sqrt(f(1-f)/m)`; median m is 3,544 sampled 21-mers per locus, so that error is ≲ 0.008.
The index covers the 24 primary chromosomes plus chrM; ALT/decoy/patch contigs are
excluded deliberately, since they are redundant copies of primary sequence and counting
them would inflate multiplicity for reasons unrelated to diploid assembly.

**Resolvability model (step B).** Built on the existing `resolvability.py`, with four
substantive changes.

1. *Read-length distributions re-derived from published (mean, read-N50) pairs*
   (`platforms_calibrated.py`). The inherited `(median, sigma)` parameters implied an
   ONT-UL library with **mean** read length 106 kb. Re-deriving from (mean 30 kb,
   N50 100 kb) reduces P(read > 250 kb) from 0.094 to 0.016 — a 5.8-fold change in
   exactly the tail that decides whether a 200 kb duplication can be spanned.

2. *Error-aware assignment* (`assign_model.py`). The original assignment term asked
   only whether a read carries ≥ 2 positions that differ between copies, which is
   satisfied almost everywhere and does no work. But a read cannot use a difference it
   may have miscalled: at ONT R10.4.1 accuracy the per-base error rate (7e-3) *exceeds*
   the SMN1/SMN2 divergence (1.3e-3). We model assignment as signal detection — at each
   marker site the read votes correctly with probability 1-e, for the wrong copy with
   probability e/3, and uninformatively otherwise — and require a net vote ≥ 3.

3. *Three candidate ambiguous elements per locus, evaluated separately.* A segmental
   duplication (length = longest overlapping segdup record, identity = fracMatch to the
   most similar partner), a tandem array (length = longest TRF array, identity = TRF
   perMatch), and a **marker-free run** (length = longest measured run of non-unique
   51-mers, identity derived from the measured unique fraction). The locus takes the
   branch with the *lowest* P(resolve) and records which. They are not multiplied:
   that would treat one physical ambiguity, described three ways, as three hazards.

4. *Two routes to resolution.* A locus is resolved if reads **span** the element into
   unique anchors, **or** if reads can be **tiled** across it by marker-based
   assignment:

   ```
   P(resolve) = 1 − [1 − P(span)] · [1 − P(tile)]
   P(span)    = P(Poisson(λ_span) ≥ 3)
   P(tile)    = P(assign) ^ n_steps,   n_steps = max(1, element_length / E[read])
   ```

   The tiling exponent is load-bearing. Assigning one internal read does not resolve a
   200 kb duplication — the assembler must place every read across the walk, so the
   element decomposes into ~n_steps read-length windows that must each succeed. Two
   earlier formulations were wrong in opposite directions and are documented in the
   source: requiring reads to be both spanning *and* assignable makes a 400 bp
   perfectly-identical array look maximally hard (one read crosses it end to end),
   while adding the spanning and internal rates before the Poisson tail makes
   everything look resolvable (at 40× the internal rate clears k=3 even at
   P(assign) ~ 1e-3).

The anchor requirement is inflated by measured flank non-uniqueness,
`A_eff = 5000 / max(uniq_frac_51, 1/6)`, so a locus in repetitive flanks needs a longer
anchor. Designs evaluated: Illumina 2×150 30×, HiFi 20×/30×, ONT R10.4.1 30×, ONT-UL
30×/40×/60×, ONT-UL best-case 40×, and a pooled HiFi 30× + ONT-UL 30× design (spanning
rates add; the tile route takes the better arm; the pooled design is asserted at
runtime to be no worse than either of its own arms).

**Calibration and validation (step C).** Two empirical labels:

- **GIAB CMRG** membership (332 of 19,369 genes). Scored genome-wide *and* restricted to
  a ClinVar-derived clinically relevant universe (8,781 genes with ≥ 1 P/LP allele or a
  curated gene–disease relationship), because CMRG curation only ever considered
  clinically relevant genes — scoring it genome-wide puts thousands of never-curated
  hard genes (OR, GOLGA, PRAME, NBPF families) in the negative class.
- **Cross-reference placement ambiguity** (`xr_hard`, 724 of 19,369), measured rather
  than curated: each gene ± 10 kb aligned from GRCh38 to T2T-CHM13v2.0 with
  `minimap2 -x asm5 -N 50 -p 0.05 -c`. The dominant continuous term is minimap2's own
  chain-score ratio s2/s1 — how close the best competing placement in CHM13 comes to the
  chosen one — which is populated even at MAPQ 60 where no secondary record is emitted.
  A locus is called hard if it is unplaced, MAPQ 0, s2/s1 ≥ 0.5, alignment-score margin
  < 0.02, or primary coverage < 0.90. On the stratified panel this label separates the
  three hard strata from easy controls at AUC 0.905.

Calibration uses **out-of-fold isotonic regression** (10-fold stratified). Isotonic is
monotone, so ROC AUC is identical to the raw mechanistic risk and calibration adds no
discrimination. A two-parameter logit link (Platt) is also reported and is badly
miscalibrated where it matters: on the 738 loci with non-zero risk its ECE is 0.194
versus 0.053 for isotonic. ECE is therefore reported both overall and restricted to
those 738 loci, because the overall figure is dominated by the ~18.6k loci with no
ambiguous element sitting in one well-fitted mass point.

## Headline results

| quantity | value |
|---|---|
| AUC, mechanistic risk vs measured CHM13 ambiguity | **0.975** [0.967–0.982], n = 19,369, 724 positive |
| AUC, same, clinical universe only | 0.960 [0.942–0.976], n = 8,781, 221 positive |
| AUC, mechanistic risk vs GIAB CMRG (clinical universe) | 0.545 [0.520–0.572], n = 8,781, 248 positive |
| AUC, segdup coverage alone vs CHM13 ambiguity | 0.967 [0.958–0.976] |
| AUC, logistic regression on 49 raw features vs CHM13 ambiguity (10-fold OOF) | 0.988 [0.982–0.993] |
| Brier, calibrated mechanistic vs CHM13 ambiguity | 0.0114 (prevalence-only model: 0.0360) |
| ECE on the 738 non-zero-risk loci | 0.053 isotonic / 0.194 two-parameter logit |
| Top-risk-decile odds ratio for CHM13 ambiguity | **297** (Woolf 95% CI in `model_comparison.csv`) |
| Robustness of AUC over 36 settings of k_min, d_min, anchor model | 0.967–0.979 |

**The two labels are nearly independent.** Genome-wide, CMRG membership and measured
CHM13 ambiguity have Fisher OR 0.88 (p = 0.88); within the clinical universe OR 1.66
(p = 0.14). GIAB CMRG is a curation-priority set, not a hardness ranking, and treating
it as ground truth for difficulty is a category error.

**The statistical model's advantage on CMRG is curation knowledge, not difficulty
knowledge** (`cross_label_transfer.csv`). A logistic fit on CMRG reaches AUC 0.826
in-sample but transfers to the measured hardness label at **0.546** — chance. Fitted on
the measured label it reaches 0.991 in-sample and transfers to CMRG at 0.649. The
parameter-free mechanistic model, fitted to neither, scores 0.975 on the measured label
and 0.545 on CMRG. So on the label that reflects physical difficulty the mechanism
captures nearly all the available signal (0.975 vs 0.991 for a 49-feature fit), and the
apparent superiority of the statistical model on CMRG does not survive transfer.

**Read length, not paralog assignment, is the binding constraint — the reverse of the
inherited claim.** The route decomposition (`route_decomposition.csv`) counts, per
design, how many loci reads cannot span and how many of those the assignment route
rescues:

| design | cannot span | of those, assignment-rescued | residual P(resolve) < 0.5 |
|---|---|---|---|
| Illumina 2×150 30× | 14,100 | 10,937 | 2,455 |
| HiFi 30× | 1,996 | 1,848 | 107 |
| ONT R10.4.1 30× | 1,190 | 543 | 382 |
| ONT-UL 30× | 248 | 33 | 23 |
| ONT-UL 40× | 134 | 20 | 11 |
| ONT-UL 60× | 24 | 0 | 4 |
| ONT-UL best-case 40× | 10 | 0 | 0 |
| HiFi 30× + ONT-UL 30× (pooled) | — | — | 9 |

Assignment is what carries short-read and HiFi designs (10,937 and 1,848 loci rescued);
by 40× ONT-UL only 134 loci cannot be spanned at all, and the assignment route rescues
20 of them. The inherited claim that spanning saturates below ~1 Mb so assignment
becomes binding was an artefact of the overstated read-length tail: with published
(mean, N50) the spanning term is still doing the work at every realistic design.

**What sequencing can and cannot buy.** Doubling coverage 30× → 60× on the same ONT-UL
library takes the residual hard set from 23 to 4 genes; going from HiFi 30× to ONT-UL
30× at *equal* coverage takes it from 107 to 23. Doubling read-N50 from 100 kb to 200 kb
at fixed 40× takes it from 11 to 0. Sweeping per-base accuracy from 0.99 to 0.9999 at
fixed read length changes the residual set not at all (11 → 11 loci below 0.5 in
`sweep_accuracy.csv`) — for the loci that remain hard, length is the lever and accuracy is not.

**Per-stratum medians** (`per_class_summary.csv`, 40× ONT-UL calibrated risk): easy
control 0.002 (n = 20), curated hard 0.595 (n = 29), VNTR extreme 0.809 (n = 15), segdup
extreme 0.899 (n = 15), all genes 0.002 (n = 19,369).

## Files

**Exports**
- `locus_risk_hg38.bed` — BED9, one row per gene, score = calibrated risk × 1000,
  itemRgb blue→orange ramp, sorted by chromosome then start
- `gene_risk_table.csv.gz` — 19,369 × 133: all features, P(resolve)/P(span)/P(assign)
  per design, limiting element, dominant term, route regime, calibrated risk, labels
- `highest_risk_clinical.csv` — top 200 clinically relevant genes by calibrated risk
- `panel_risk_table.csv` — the 79-gene stratified panel, all designs
- `per_class_summary.csv`, `route_decomposition.csv`, `model_comparison.csv`,
  `cross_label_transfer.csv`, `robustness_grid.csv`, `sweep_n50.csv`,
  `sweep_accuracy.csv`, `reliability_*.csv`, `calibration_params.json`
- `gene_risk_full.parquet` — full working table (checkpoint)

**Code** — `build_seqfeatures.py`, `build_kmer_uniqueness.py`,
`build_paralog_structure.py`, `build_str_identity.py`, `build_xref_ambiguity.py`,
`platforms_calibrated.py`, `assign_model.py`, `span_fast.py`, `resolvability_engine.py`,
`calibrate.py`, `sensitivity.py`, `run_prototype1.py`, `export_tracks.py`,
`cross_label_transfer.py`, `fig1_phase_diagram.py`, `fig2_risk_validation.py`,
`fig3_design_comparison.py`, plus `figstyle.py` / `adjust_leaders.py` helpers.

## Limitations

1. **No assembly was run.** Every P(resolve) is a model prediction, not an observed
   assembly outcome. The validation is against reference-to-reference alignment
   ambiguity and GIAB curation, not against measured per-locus assembly errors. HPRC
   year-1 haplotype FASTAs 404'd, so the natural test — assemble, align, count errors —
   was not available in this session.
2. **Read-length and accuracy parameters are literature-typical, not measured.** They
   are inputs. `sweep_n50.csv` and `sweep_accuracy.csv` quantify the dependence, and the
   headline ordering (length dominates, accuracy does not) is stable across the swept
   range, but absolute hard-gene counts move by ~50× across the N50 sweep.
3. **k-mer uniqueness is genome-wide in multiplicity but subsampled in k-mer space**
   (1/12), and indexed against primary chromosomes plus chrM only — not ALT/decoy
   contigs, and not a pangenome. Per-locus unique fractions carry binomial error ≲ 0.008
   at the median locus but more at small loci.
4. **The cross-reference label is a lower bound on difficulty and is not independent of
   the features.** It is measured with an aligner (minimap2) whose chain scores respond
   to the same repeat structure the model's features describe, so the 0.975 AUC should
   be read as "the model reproduces what an aligner finds ambiguous", not as "the model
   predicts assembly error". It also inherits minimap2's parameterisation: a different
   preset would move the label.
5. **Two of the four label universes are small.** `cmrg_clinical` has 248 positives and
   `xref_hard_clinical` 221; the CI on those AUCs is correspondingly wide.
6. **`n_steps` treats windows as independent.** Real assembly graphs correlate across a
   repeat, so the tile-route probability is likely pessimistic for long elements.
7. **The pooled HiFi+ONT-UL design takes the better arm on the tile route rather than
   combining markers across arms.** This is conservative — it does not assume the two
   libraries' markers can be jointly phased — so the pooled design's advantage is a
   lower bound.
8. **Gene-level, not base-level.** A risk score per gene ± 10 kb cannot say which exon
   is unreliable. A per-base track is the natural next step and the features (k-mer
   multiplicity, marker-free runs) are already computed per base internally.
9. **CMRG SV and small-variant BED files give identical gene-level labels** in this
   feature build (both 332 genes), so `cmrg_sv` and `cmrg_smv` are not independent
   labels here despite being distinct region sets.
