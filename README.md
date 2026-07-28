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
tools/                        Markdown→PDF renderer used for the report
docs/                         Approved research plan
```

## Key outputs

- **[`prototype1_resolvability/results/locus_risk_hg38.bed`](prototype1_resolvability/results/locus_risk_hg38.bed)** — genome-wide calibrated per-locus risk track (GRCh38), ready for a browser or `bedtools intersect`.
- **[`prototype1_resolvability/results/highest_risk_clinical.csv`](prototype1_resolvability/results/highest_risk_clinical.csv)** — ranked highest-risk medically relevant genes.
- **[`taxonomy/failure_mode_taxonomy.csv`](taxonomy/failure_mode_taxonomy.csv)** — machine-readable: each mode's origin, visibility stage, detection signal, tool coverage, calibration status, residual gap, and citations.
- **[`prototype2_sensitivity/results/instability_by_class.csv`](prototype2_sensitivity/results/instability_by_class.csv)** — instability per locus class × caller × variant type with Wilson CIs.
- **[`spec/novel_methods_spec.json`](spec/novel_methods_spec.json)** — five method specs (PosteriorPath, SupportGate, FamilyFlow, EnsembleTriage, ChainConf), each with algorithm sketch, cost, truth data, evaluation design, scope limits, and principal risk.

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
NCBI. Prototype 2's sweep takes ~3.2 h wall on 10 cores.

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
