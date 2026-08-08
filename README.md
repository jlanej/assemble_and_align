# assemble_and_align

**Assembly-to-reference alignment: failure modes, a-priori resolvability, and a calibrated-confidence programme.**

Research artifacts from an end-to-end study of where assembly-to-reference alignment goes wrong,
how much of that failure is predictable *before* sequencing, and what a calibrated-confidence
pipeline would have to look like. Motivation is clinical: alignment and representation errors
produce false-positive *de novo* calls, false-negative pathogenic SVs, and misattributed variants
in paralog-rich medically relevant genes.

Start with **[`report/assembly_alignment_review.pdf`](report/assembly_alignment_review.pdf)** (34 pp).

---

## Headline results

| | Result |
|---|---|
| **Calibration deficit** | Only **6 of 207** verified claims describe a signal calibrated to a probability. 26/34 canonical failure modes carry no per-locus calibrated confidence; 10 are both high-severity and invisible to standard QC; 7 never surface anywhere. |
| **Difficulty is forecastable** | A **parameter-free** mechanistic model (spanning × assignment probability) over 19,369 GRCh38 genes reaches **ROC AUC 0.975** (95% CI 0.967–0.982) against a curation-free hardness label; isotonic-calibrated Brier **0.0114** vs 0.0360 prevalence-only. |
| **GIAB CMRG is not a hardness label** | The same score gets **AUC 0.545** against CMRG membership. A model *fitted* to CMRG transfers to measured hardness at **0.546 — chance**. CMRG is a curation-priority set. |
| **Read length is the binding constraint** | Not paralog assignment. Correcting a **5.8×** overstatement of the ONT-UL read-length tail reversed this programme's own earlier conclusion. At equal coverage HiFi 30× → ONT-UL 30× removes ~5× more at-risk loci than doubling coverage; per-base accuracy 0.99 → 0.9999 changes **nothing**. |
| **Identical sequence, different answers** | With the sequence pair held fixed, **22.9%** of SNVs at easy-control loci (CFTR/BRCA2/SCN1A) are not reproduced across 24 reasonable minimap2 settings — rising to **72.8%** in VNTR loci. |
| **Tool ≫ parameter** | Pairwise Jaccard 0.941 within minimap2 vs **0.498 across aligners**. Caller variance is a separate, comparable error term. |
| **Reliability is measurable — conditionally** | Held-out-setting ensemble agreement: **AUC 0.957, ECE 0.008** (minimap2/paftools SNV, n=1,069,824). The identical construction on MUMmer4/show-diff gives **AUC 0.414 — worse than chance**. Exchangeability is a precondition, not an assumption. |

---

## Layout

```
report/                       Final report (PDF + markdown), 145 verified references
  figures/                    All 8 publication figures at 300 dpi
taxonomy/                     34-mode failure taxonomy, 207 merged claims, gap shortlist
  evidence/                   Four raw evidence files (sequencing / assembly / QC / alignment)
spec/                         5 novel-method specs; validation plan + roadmap
prototype1_resolvability/     A-priori per-locus resolvability model
  src/                        Feature builds, resolvability engine, calibration, export
  figures_src/                Figure generation
  results/                    Risk tracks, panel tables, validation metrics
    large/                    Genome-wide parquet/gz outputs
prototype2_sensitivity/       Alignment-representation sensitivity experiment
  src/                        Corpus build, 32-setting sweep, analysis, figures
  results/                    Instability tables, ensemble eval, regressions
    large/                    Per-variant parquet
experiment_na19240/           Real-assembly follow-up (see section below)
tools/                        Markdown→PDF renderer used for the report
docs/                         Approved research plan
```

## Key outputs

- **[`prototype1_resolvability/results/locus_risk_hg38.bed`](prototype1_resolvability/results/locus_risk_hg38.bed)** — genome-wide calibrated per-locus risk track (GRCh38), ready for a browser or `bedtools intersect`.
- **[`prototype1_resolvability/results/highest_risk_clinical.csv`](prototype1_resolvability/results/highest_risk_clinical.csv)** — ranked highest-risk medically relevant genes.
- **[`taxonomy/failure_mode_taxonomy.csv`](taxonomy/failure_mode_taxonomy.csv)** — machine-readable: each mode's origin, visibility stage, detection signal, tool coverage, calibration status, residual gap, and citations.
- **[`prototype2_sensitivity/results/instability_by_class.csv`](prototype2_sensitivity/results/instability_by_class.csv)** — instability per locus class × caller × variant type with Wilson CIs.
- **[`spec/novel_methods_spec.json`](spec/novel_methods_spec.json)** — five method specs (PosteriorPath, SupportGate, FamilyFlow, EnsembleTriage, ChainConf), each with algorithm sketch, cost, truth data, evaluation design, scope limits, and principal risk.

---

## Follow-up experiment: a real assembly (NA19240 → T2T-CHM13)

The two prototypes above share one structural weakness: **no assembly was ever built.** A follow-up
experiment closes that gap using a real de novo assembly — NA19240 (Yoruban, 1000G YRI trio child),
HPRC release2 v1.0.1, both haplotypes — aligned to T2T-CHM13v2.0 across 305,492 × 10 kb windows with
a minimap2 sweep plus MUMmer4, and two *independently produced* HPRC alignments (winnowmap,
minigraph-cactus) as external arbiters.

Start with **[`experiment_na19240/na19240_alignment_experiment.pdf`](experiment_na19240/na19240_alignment_experiment.pdf)**.

| | Result |
|---|---|
| **The trichotomy** | Alignment is CONFIDENT over **86.43%** [86.31–86.55] of the reference, UNCLEAR over **8.10%** [8.01–8.20], FAILED over **5.46%** [5.38–5.54]. Roughly **1 bp in 7** of the human reference is not confidently alignable from a high-quality assembly of a healthy individual. |
| **Unclear ≠ milder failed** | FAILED is 85.45% satellite; UNCLEAR is 44.61% unique and 21.62% segdup. Segdup odds ratio **8.72** [7.94–9.57] of being UNCLEAR rather than FAILED. Different regimes, different remedies. |
| **Attribution limit** | **56.96%** [56.21–57.71] of failed windows (95.1 Mb) cannot be attributed between genuine biological divergence and aligner failure. Only 1.41% is confidently biological. |
| **Haplotype control** | Two haplotypes of the same individual reproduce CONFIDENT 97.47% of the time but UNCLEAR only **50.46%** — a coin flip on the class that most needs a reliable flag. κ=0.670. |
| **Prospective validation** | Prototype 1's a-priori score, computed with no knowledge of this assembly, reaches AUC **0.955** [0.925–0.981] against a minimap2 label but **0.882** [0.812–0.959] against an independent minigraph-cactus label (n=3,385 loci). The honest external number is 0.882; top-decile OR falls from 297 to 14.6–40.8. |
| **Calibration is the failure point** | Restricted ECE **0.026** against a same-method label vs **0.343** against an independent one. The ranking transfers across alignment methods; the probability does not. Overall ECE (0.003 / 0.023) conceals this ~15×. |
| **Reference-free prediction works** | 21-mer multiplicity computed on the assembly alone reaches AUC **0.991** [0.990–0.992] on held-out chromosomes, but costs **2.14×** one alignment run — more than aligning twice, so not viable as triage. The deployable tier is the annotation HPRC already ships: AUC **0.971** at **0.004×** — ~600× cheaper for 0.020 less AUC, and a consumer builds nothing. |
| **Hypotheses that partly failed** | A real assembly did **not** destabilise SNV calling (lower in all four classes) but **did** modestly destabilise small-indel calling at easy-control (+3.1 pp) and hard-curated (+2.8 pp) loci. Contig fragmentation was **not** the mechanism (0/3,385 loci unplaced). minimap2 presets govern **segmentation, not alignability** (asm5→asm20: block length 5.11×, union coverage +0.48 pp). |

### Layout

```
experiment_na19240/
  na19240_alignment_experiment.pdf/.md   Synthesis report across all three tracks
  fig_na19240_synthesis.png              Six-panel headline figure
  track1_trichotomy/                     Confident/unclear/failed classification, genome-wide
    TRICHOTOMY_SPEC.md                     Pre-registered class definitions
  track2_clinical/                       Prospective test of the a-priori score
    PREREGISTRATION.md                     Outcome definitions written before computing them
  track3_reffree/                        Reference-free prediction + exchangeability test
  */large/                               Genome-wide parquet/BED outputs
```

### Method findings worth knowing before you build on this

- **s2/s1 does not transfer between alignment geometries.** minimap2 emits `s2` per *chain*, so with
  whole-contig queries the median per-record ratio saturates at 1.000 and carries no per-locus
  information. Re-running with 10 kb windows as queries recovers it (median 0.0061). The two
  geometries differ **164×** in median ambiguity.
- **A more permissive parameter is not monotonically more permissive**: widening chaining bandwidth
  (`-r 100000,1000000`) *lost* 120 Mb of union coverage relative to the asm10 default.
- **Two sweep settings were no-ops**: `-x asm10 -z 200,100` ≡ `-x asm10`, and `-x asm5 -k 19 -w 19`
  ≡ `-x asm5` — the presets already set those values.
- **No tool is an oracle.** The two externally produced aligners agree with each other (κ=0.698) no
  better than either agrees with our minimap2 consensus (0.646, 0.608).
- **Exchangeability is outcome-dependent.** Agreement within a parameter family measures
  *reproducibility*; cross-tool agreement is better for detecting *placement error*. The two tracks
  reached apparently opposite conclusions and §5 of the report reconciles them rather than
  choosing one.

### Additional limitations for this experiment

- One sample, one assembler: nothing separates properties of this assembly from properties of the
  HPRC pipeline, and n=1 gives no population variance.
- The placement labels measure *contested placement*, not demonstrated error. No orthogonal truth
  set says these loci are wrong.
- NA19240 is female, so 17 chrY panel genes (including the *CDY1*/*DAZ*/*BPY2* ampliconic set) were
  dropped by name rather than reported as passing.
- Trichotomy thresholds are descriptive, not validated.
- **There is still no per-locus ground truth for assembly correctness.** That needs orthogonal
  experimental validation and remains Phase 1 of the roadmap.

## Reproducing

Environment: see [`environment.yml`](environment.yml) (conda; minimap2, MUMmer4, samtools/bcftools,
svim-asm, k8, plus the Python stack).

```bash
conda env create -f environment.yml && conda activate asmalign
bash scripts/fetch_data.sh          # UCSC hg38 + hs1 sequence, annotation tracks, GIAB CMRG truth
python prototype1_resolvability/src/run_prototype1.py
python prototype2_sensitivity/src/corpus_build.py && python prototype2_sensitivity/src/sweep.py
python prototype2_sensitivity/src/analyze.py
```

Reference data (~4 GB) is **not** committed — `scripts/fetch_data.sh` retrieves it from UCSC and
NCBI. Prototype 2's sweep takes ~3.2 h wall on 10 cores. The NA19240 experiment additionally needs
the HPRC release2 assemblies (~1.8 GB, both haplotypes); `scripts/fetch_na19240.sh` retrieves those
plus the shipped annotation and the two external alignments.

## Scope and limitations — read before citing

- **No assembly was built in either prototype.** Prototype 1 *predicts* difficulty and validates
  against reference-to-reference placement ambiguity; Prototype 2 measures *representation
  instability* with truth unknown. Neither measures assembly accuracy directly. Closing that gap
  is Phase 1 of the roadmap.
- Prototype 1's validation label is **not statistically independent** of the model's features —
  both respond to the same repeat structure. Read AUC 0.975 as "reproduces what an aligner finds
  ambiguous", which is weaker than "predicts assembly error".
- Instability ≠ inaccuracy. A call can be perfectly stable and wrong.
- The 96-locus corpus supports the **ordering** claims and non-overlapping CIs, not precise
  per-class effect sizes. Loci are not independent.
- Read-length parameters are literature-typical inputs, not measurements of a specific run.

## Provenance

The evidence base comprises 207 quantitative claims from **145 unique primary sources**, each
retrieved and verified during the study via PubMed/PMC, bioRxiv/medRxiv and OpenAlex — no citation
was written from memory. Full source list in [`report/references.csv`](report/references.csv);
per-claim citations in [`taxonomy/claims_merged.csv`](taxonomy/claims_merged.csv).

Data sources: UCSC golden-path GRCh38 (hg38) and T2T-CHM13v2.0 (hs1) sequence and annotation;
GIAB HG002 CMRG v1.00 truth sets.

---

## Failure analysis: the good, the unclear and the failed

A focused analysis of *where* and *why* alignment fails, and whether the failing regions have a
single true alignment at all. Three tracks: a reimplementation-grade methods specification plus an
interactive karyogram; dot-plot exemplars showing the mechanism; and a formal test of alignment
degeneracy.

| Result | Number |
|---|---|
| **No single best placement** | 4.67% of the reference (14,280 windows, 142.8 Mb) has best and second-best placements with indistinguishable chaining scores (s2/s1 ≥ 0.99); **zero** are CONFIDENT. |
| **Degeneracy is sequence-intrinsic** | An alignment-free measure (canonical 31-mer multiplicity, **no aligner anywhere**) predicts the tied set at held-out AUC **0.9881** on chromosomes never used for fitting (n = 141,837), against a pre-registered falsification threshold of ≤ 0.60. A better aligner cannot fix this. |
| **Irreducible fraction** | 3.738% [3.671-3.805] = 114.2 Mb at the p95 k-mer cut; **31–148 Mb across p90–p99**. Report the range, not a point. |
| **How many answers** | Of 10,664 enumerated tied windows, 41.5% have ≥ 2 near-optimal loci (max 22), 68.8% have ≥ 2 offsets (max 67), 3% are **byte-identical in score** — the winner is minimap2's tie-break, not the data. |
| **Acrocentric interchromosomal degeneracy** | The competitor is on a *different chromosome* in 39.58% [37.93-41.25] of tied acrocentric windows vs 1.10% elsewhere, odds ratio **58.7** [46.68-73.91]. |
| **UNCLEAR is two populations** | Ambiguity-driven windows reproduce between haplotypes 78.5% of the time; instability-driven ones 17.9%. Ambiguity is a property of the *reference locus*; instability of the *individual assembly*. Different fixes. |
| **Clinical** | 114 clinically reported genes overlap the degenerate class, 14 the irreducible class. ***SMN2*** **is 100% degenerate and 100% irreducible; *SMN1* is 100% degenerate** — the spinal muscular atrophy locus, reached without any curated hardness list. |
| **Objective decides the answer** | Changing only the minimap2 preset moves the chosen placement in 17.09% of tied windows (median shift 800 kb, max 102 Mb). |
| **Honesty number** | 44.69% of the tied set (63.8 Mb) is a **shared blind spot** where every external arbiter is silent. Tool-independence is untestable there and is not claimed. |
| **Negative results** | Representational non-uniqueness is essentially absent (p95 shift 5 bp) — degeneracy lives in *placement*, not CIGAR representation. And the four FAILED criteria have **no** visually distinct dot-plot signatures (context η² = 0.642 > criterion η² = 0.466, n = 320). |

### Layout

```
failure_analysis/
  failure_analysis_report.pdf/.md   the synthesis
  fig_degeneracy_synthesis.png      6-panel headline figure
  methods/     METHODS_trichotomy.md   reimplementation-grade class definitions
               DEGENERACY_SPEC.md      four degeneracy types, pre-registered
               DOTPLOT_SELECTION_RULE.md
  karyogram/   karyogram_na19240.html  INTERACTIVE, offline, no dependencies (4.5 MB)
               fig_karyogram_static.png
               failure_anatomy.csv     criterion co-occurrence by context/chromosome
  dotplots/    fig1_triptych.png       good/unclear/failed, best vs runner-up
               fig2_mechanism_gallery.png, fig3_degeneracy.png
               dotplot_regions.csv     exemplar coordinates + interval provenance
  degeneracy/  degeneracy_windows.parquet  every window classified
               large/degeneracy_windows.bed.gz
               clinical_genes_degenerate.csv, tool_independence.csv, + 14 tables
```

**Open `failure_analysis/karyogram/karyogram_na19240.html` in any browser** — it is fully
self-contained (canvas-rendered, zero external references, works from a `file://` URL offline).
Toggle class / cause / the s2/s1 degeneracy view; click any region for its evidence row.

Dot plots use the exact-k-mer implementation from `long_read_visualization`
(forward / reverse-complement / palindrome classification following wotplot, Fedarko 2023,
*JOSS* 8(92):6012), validated on five behavioural tests before use and left unmodified.

---

## Structural geometry: describing the hard regions without alignment

The prior phases described the genome's irreducible regions *extrinsically* — by how aligners fail
on them. This phase describes them *intrinsically*, using self-comparison only, with **no aligner
anywhere**. Four tracks: scaling laws and fractality; the visual geometry and a motif taxonomy;
comparative structure and mechanism against NA19240; and whether structure predicts anything.

| Result | Number |
|---|---|
| **Not fractal** | A discrete repeat hierarchy beats a power law by median ΔBIC = 677,312, winning 36/48 sub-windows vs 0/48. D_box = 1.128 [1.106, 1.152] but R² = 0.957 < the pre-registered 0.99 floor, and D_box moves with fit range (0.998 (narrow) / 1.128 (prereg) / 1.282 (upper)). |
| **An integer lattice instead** | Monomer 170.008 bp [169.857, 170.189], n = 42 periods — **excludes the canonical 171 bp**. HOR = exactly n monomers, n ∈ {2, 4, 5, 6, 8, 15, 16, 16}, max deviation 21 bp. |
| **Flat at high similarity** | Decay exponent median -0.0157 over 1.9 decades; plateau 0.542 vs 0.00084 in unique controls (646×). Segdups decay 8.61× faster — a clean dissociation. |
| **Register drift, not divergence** | At ≥ 500 kb separation, identity at an exact unit multiple is 0.2622; after a sub-unit phase shift (median 1,280 bp) it is 0.9669. |
| **Six motifs, no aligner** | All 179 surveyed regions classified; Cramér's V = 0.694 against the alignment-derived degeneracy class, specificity 1.000. |
| **Cytogenetics from geometry** | Acrocentric pairs 13–21 and 14–22 give mean r = 0.6083 vs 0.0216 for other pairs (p = 1.7e-06) — the classical pairing, recovered unprompted. |
| **Candidate new: centre-high homogeneity** | Interior − edge = +0.3001 [0.2339, 0.3672], n = 42, quadratic wins 34/42. Edge dilution excluded. |
| **Prediction: a pre-registered null** | Within-window structure adds ΔAUC +0.00053 [-0.00032, +0.00143] over k-mer multiplicity at 39.6× the cost. **Except** interchromosomality: +0.06328 [+0.05373, +0.07307]. |

**The reference artefact everyone should know about.** 9.35% of IRREDUCIBLE windows
[8.83–9.90%] are **modelled, not assembled** — bit-identical sequence recurring within
±250 kb, from CHM13's rDNA models. The largest contiguous irreducible satellite run
(chr13:5.78–9.34 Mb) is 94.7% modelled. Two intuitive screens fail to detect this; see
`structure/structure_report.md` §1.1 for the one that works.

```
structure/
  structure_report.pdf/.md    the synthesis
  scaling/                    SCALING_SPEC.md (pre-registration), fractality verdict, DFA, spectra
  geometry/                   motif taxonomy, acrocentric cross-comparison, scale ladder
  biology/                    KNOWN_BASELINE.md (verified citations), novelty_assessment.csv
  prediction/                 PREDICTION_SPEC.md (pre-registration), the null and the exception
```

Two bulk matrices (`structure/geometry/large/`, `structure/prediction/large/`, ~160 MB) are
gitignored and regenerable from `structure_engine.py` and `extract_structural.py`.

---

## Phase indeterminacy: does register drift generalise across satellite families?

The structural phase found that in one alpha-satellite array, apparent divergence between distant
copies was a reading-frame offset rather than real divergence. This phase asked whether that
generalises, and whether a phase parameter belongs in how these loci are represented. Four tracks:
a family-resolved survey, a visual/dot-plot track, mechanism plus literature positioning, and an
operational test.

| Result | Number |
|---|---|
| **It does not generalise** | Of 10 cenSat families (98 screened N-free intervals, 2,203 probe pairs), exactly **one** — alpha-satellite HOR — passes the pre-registered rule: excess over a composition-matched null **0.6345** [0.3330, 0.6925], rescued identity 0.9305. The non-satellite control gives **0.0000** [−0.0015, +0.0020]. |
| **The family label is the wrong variable** | A single binary structural fact — does the profile resolve a multi-monomer unit (period ≥ 500 bp)? — beats the 10-level family label with one tenth the parameters: R² **0.824** (AIC -181.2) vs 0.481 (AIC -57.2). The 17 qualifying intervals span 5 families. |
| **It is not "drift"** | 10 of 11 families show no accumulation with separation — CI on the rate contains zero, including HOR itself (-139.5 bp/Mb [-680.9, 389.6]). **One exception, reported as such:** HSat1B's family-level CI excludes zero (822.8 bp/Mb [23.5, 1244.7]) on n=3 intervals with **0 of 3 individually significant**, so it reflects between-interval spread, not demonstrated within-array accumulation — and HSat1B fails the rescue rule anyway. Correct name: **phase indeterminacy**. |
| **Mechanism: a whole-monomer walk on a circle** | Local register increments are on the monomer lattice (**1.0000** [1.0000, 1.0000], n = 8 informative intervals / 388 increments, shuffled null 0.1859) while the global marginal is uniform (sd ratio 0.9652 [0.8768, 1.032]). Pooled MSD exponent 1.2124 (95% bootstrap CI 1.1127 to 1.2801) excludes both 1.0 and 2.0, but only 3 of 12 HOR intervals have a genuine bootstrap CI (9 have a single run), so this is the phase's weakest claim. |
| **Period rounding manufactures drift** | An apparent 967.5 bp/Mb accumulation on chr18 collapsed to 45 bp/Mb on refining the period by **1.13 bp** to 2035.077 bp. Across 10 arrays: 542.5 → 27.5 bp/Mb (Wilcoxon p = 0.00195). |
| **Operational verdict: NULL** | All three pre-registered adoption criteria fail. Breakpoint concentration at unit multiples ≤ +0.0133 vs a +0.05 bar; coordinate stability +0.0296 [+0.0003, +0.0503]; compactness loses to 2-bit+xz on **0/64** sequences. |
| **Clinical reach is zero** | **0 of 8,781** clinically reported genes overlap a phase-operating family (Wilson 95% [0, 0.000437]); only 9 of 19,369 genes overlap *any* cenSat family. |
| **Novelty, honestly positioned** | HOR is defined in the literature as a **cyclic** order of monomers — defined only up to rotation — so arbitrary phase is already implicit in the standard definition. Of 6 assessed findings: 1 confirms-known, 1 extends-known, 3 candidate-new, **1 rejected by our own test** (discrete founder-phase classes). |

Two corrections to the parent's own pilot are recorded in the report: a bSat result that was a
period **aliasing** error (fundamental 68 bp, not 1,973 bp), and an "arbitrary register" conclusion
that was an artefact of the bounded search. Both were caught by the sub-agent tracks.

```
phase/
  phase_report.pdf / .md        the full report, methods and all
  fig_phase_synthesis.png       6-panel synthesis
  survey/                       PHASE_SPEC.md (pre-registration), per-family excess, period calls
  visual/                       phase-surface, family gallery, polar phase, validation figures
  mechanism/                    KNOWN_BASELINE_PHASE.md, lattice/alias/MSD tests, novelty assessment
  representation/               REPR_SPEC.md, the three-criterion null, clinical intersection
```

**Practical takeaway:** do not build a phase-aware representation. But the phase statistic is a good
**artefact detector** — identity of exactly 1.000000 at a period > 10 kb found all five model-filled
rDNA arrays with no false positives on real satellite, at 0.0086× one alignment run. Any survey
computing statistics over reference satellite should run it first.
