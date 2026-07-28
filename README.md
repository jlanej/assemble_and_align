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
