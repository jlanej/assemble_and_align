# Assembly-to-Reference Alignment: Failure Modes, A-Priori Resolvability, and a Calibrated-Confidence Programme

*End-to-end review from sequencer to clinical call, with two computational prototypes and five method specifications.*

**Date:** 2026-07-27
**Evidence base:** 207 quantitative claims extracted from 145 verified primary sources
**Scope:** GRCh38/T2T-CHM13 human genome; long-read haplotype-resolved assembly; clinical variant interpretation

---

## Executive summary

The field can build a near-perfect human genome assembly and still cannot tell you which parts of it to trust. That is the gap this report characterises, quantifies, and proposes to close.

Three findings drive everything else.

**1. The pipeline's dominant failure mode is silence, not error.** Merging 207 verified claims into 34 canonical failure modes shows only **6 of 207 claims describe a signal calibrated to a probability**. 26 of 34 modes carry no per-locus calibrated confidence at all; 10 are simultaneously high clinical severity and invisible to standard QC; **7 are never surfaced anywhere in the pipeline**. The field reports genome-wide averages — QV, switch-error percentage, N50 — from which a clinician cannot answer the only question that matters: *is this gene reliable in this sample?*

**2. Difficulty is predictable before sequencing, and predictable as a probability.** A parameter-free mechanistic model over all 19,369 GRCh38 genes — spanning probability × paralog-assignment probability, computed from reference annotation alone — reaches **ROC AUC 0.975** (95% CI 0.967–0.982) against a curation-free hardness label, with isotonic-calibrated Brier 0.0114 against 0.0360 for a prevalence-only model. Difficulty is a computable property of the reference plus the sequencing design, available before a single read is generated.

**3. Identical sequence yields different answers.** Holding the sequence pair *fixed* (T2T-CHM13 locus sequence versus GRCh38) and varying only aligner and parameters, **22.9% of SNV calls at easy control loci are not reproduced by all 24 minimap2 settings** — rising to **72.8% in VNTR-rich loci**. That is not noise: it is an unreported, tool-dependent error term riding on every assembly-derived callset. An ensemble-agreement score predicts which calls are unstable at **AUC 0.957 with expected calibration error 0.008**, so the instability is measurable and correctable — but only within an exchangeable ensemble, a caveat established by a negative result below.

Taken together: assembly-and-alignment reliability is *forecastable* up front and *measurable* after the fact, yet essentially none of it reaches the clinical report. Five methods are specified to close that chain, ordered by leverage per unit effort, with numeric go/no-go criteria.

**A methodological note on how this report treats its own claims.** One of this programme's own intermediate conclusions was overturned by its own prototype. An early parameterisation held that read-length spanning saturates and paralog assignment is the binding constraint; re-deriving read-length distributions from published (mean, read-N50) pairs rather than an inherited (median, σ) showed that parameterisation overstated the ONT ultra-long tail 5.8-fold, and the conclusion reversed. That correction is documented in §4.3 rather than quietly removed, because it demonstrates the general point: in this domain, conclusions of the form "X is no longer the bottleneck" are decided by distributional parameterisation and must be stated with the parameterisation attached.

---

## 1. Why this matters clinically

Alignment error is not a cosmetic problem. It produces false-positive *de novo* calls in trios, false-negative pathogenic structural variants, and misattributed variants between genes and their pseudogenes — in precisely the paralog-rich loci where clinically actionable variation concentrates: *SMN1/SMN2*, *PMS2/PMS2CL*, *STRC*, *CYP2D6*, *GBA1/GBAP1*, *HBA1/HBA2*, *IKBKG*, *OPN1LW/MW*, *RHD/RHCE*, *NEB*.

The distinguishing feature of these failures is that they do not look like failures. A collapsed segmental duplication yields a contig with normal coverage, no graph tangle, and normal consensus quality. The canonical case in our taxonomy — `pseudohaplotype_collapse_mosaic` — is described in the source literature as having no coverage anomaly, no graph tangle and normal QV [95,119]. Nothing in the assembly declares it wrong.

Because the error is silent, it is inherited downstream without challenge. §2 traces that inheritance.

---

## 2. The end-to-end failure taxonomy

We retrieved primary literature across four tracks — sequencing/basecalling, assembly/phasing/scaffolding/polishing, assembly QC and standards, and alignment/representation/clinical impact — extracting 207 claims with quantitative values and verified citations, then clustered their 205 ad-hoc failure labels into **34 canonical failure modes** by causal mechanism.

Each mode is annotated with where it *originates*, where it *becomes visible*, whether standard QC flags it, its clinical severity, and whether the error is random (averaged out by coverage) or systematic (survives consensus and becomes an assembly error).

![End-to-end error propagation map]({{artifact:851a175c-dde4-4995-a00f-26941fb82998}})

**Figure 1.** Failure modes plotted from origin (dot) to the stage where they become visible (arrowhead). Dashed arrows reaching the right margin are modes never surfaced anywhere in the pipeline. Line weight is proportional to leverage score (clinical severity × silence × calibration deficit). Red = silent under standard QC; orange = partially flagged; blue = routinely flagged.

The structural result is visible in the figure's shape: **56% of modes are silent**, and high-severity modes cluster in the upper-left — originating early, surfacing late or never. Errors are born at the sequencer and the assembler; they are discovered, if at all, after alignment has already committed to a representation.

### 2.1 Random versus systematic is the load-bearing distinction

29 of 34 modes are **systematic** — reproducible across reads, therefore surviving consensus. This is why deeper sequencing does not fix them and why per-base quality scores are the wrong instrument: a systematic error is a *confident wrong answer*. Homopolymer-length miscalls [13,53,65,67,92,100,108,128], methylation-induced basecalling artifacts [23,31,53,57], and reference false duplications [6,8,34,70,77,86,92,93,104,110] all persist regardless of coverage.

### 2.2 The calibration deficit

Across the whole evidence base, calibration status distributes as: **102 claims describe an uncalibrated signal, 47 partial, 52 not applicable, and 6 calibrated.** Existing QC tools detect error classes well and quantify them poorly. Merqury and yak report a genome-wide QV; Flagger and NucFreq flag windows; asmgene reports gene-level completeness. None emits a per-base posterior an aligner or variant caller could consume.

The recurring phrase in the residual-gap column, appearing independently across all four evidence tracks, is that unreliability is reported as a genome fraction or genome-wide average rather than a per-locus posterior — so an assembly consumer cannot ask whether a specific gene is reliable without re-running the tool.

### 2.3 The top-leverage modes

Ranking by clinical severity × silence × calibration deficit, weighted by evidence volume:

**1. QC metric blind spot for repeat/duplicated regions** (`qc_metric_blind_spot`)  
Originates *assembly_qc*, becomes visible *never_silent*; silent, severity high, systematic; 20 claims [8,15,16,22,30,33]. k-mer, QV, and coverage-based QC metrics saturate or lack power in repetitive, duplicated, or homozygous regions, systematically under-detecting real errors there.

**2. Clinically relevant locus lacking reliable assembly/alignment support** (`unresolved_clinically_relevant_locus`)  
Originates *assembly*, becomes visible *clinical*; silent, severity high, systematic; 7 claims [11,25,29,41,54,62]. A medically actionable gene or region remains structurally unresolved or under-supported through the pipeline yet is still used for clinical variant calling without flags.

**3. Reference false duplication / collapse artifact** (`reference_false_duplication_collapse`)  
Originates *assembly*, becomes visible *alignment*; silent, severity high, systematic; 16 claims [6,8,34,70,77,86]. A region that is truly single-copy is erroneously represented as duplicated (or vice versa) in the reference, causing reads to mismap or coverage to split/inflate.

**4. Scaffolding misjoin or misorientation** (`scaffolding_misjoin_orientation`)  
Originates *scaffolding*, becomes visible *assembly_qc*; silent, severity high, systematic; 4 claims [3,84,102,131,140]. Insufficient unique linkage density, library-type mismatch, or uncorrected input errors cause scaffolders to join, order, or orient contigs incorrectly.

**5. Homozygosity/low-heterozygosity phasing blind spot** (`homozygous_tract_phasing_blindspot`)  
Originates *phasing*, becomes visible *never_silent*; silent, severity high, systematic; 8 claims [30,48,55,56,59,63]. Long homozygous or low-heterozygosity tracts lack the markers needed to detect switch errors, so mis-assignment across the tract goes undetected and looks clean.

**6. Liftover / cross-reference representation failure** (`liftover_representation_failure`)  
Originates *variant_representation*, becomes visible *clinical*; silent, severity high, systematic; 3 claims [32,69,86,97,117,141]. Converting variant coordinates or alleles between reference builds or graph/linear representations loses or flips strand, allele, or gap information silently.

**7. Reference-projected benchmark circularity** (`benchmark_reference_circularity`)  
Originates *assembly_qc*, becomes visible *never_silent*; silent, severity high, systematic; 6 claims [15,33,35,41,76,88]. Variant/assembly benchmarks are built by projecting onto or excluding hard regions relative to a reference, so evaluated performance excludes the very loci most likely to fail.

**8. Pseudohaplotype / haplotype-collapse mosaic consensus** (`pseudohaplotype_collapse_mosaic`)  
Originates *assembly*, becomes visible *never_silent*; silent, severity high, systematic; 1 claim [95,119]. Long homozygous or repetitive tracts get assembled as a mosaic switching between parental haplotypes, yielding a clean-looking but chimeric contig.

**9. Gene/pseudogene or paralog variant misattribution** (`pseudogene_paralog_misattribution`)  
Originates *alignment*, becomes visible *clinical*; silent, severity high, systematic; 3 claims [14,27,32,52,91,123]. Reads or variants from a paralog or pseudogene are misassigned to the clinically relevant gene copy (or vice versa) due to sequence near-identity and reference collapse, causing wrong clinical calls.

**10. Homopolymer/indel systematic miscall** (`homopolymer_indel_systematic`)  
Originates *basecalling*, becomes visible *variant_representation*; silent, severity high, systematic; 5 claims [13,53,65,67,92,100]. Platform-specific basecalling limitations (e.g., ONT homopolymer ceiling) produce systematic insertion/deletion errors in long homopolymer or tandem-repeat contexts.

Full machine-readable taxonomy with detection signals, tool coverage, residual gaps and per-mode citations: `failure_mode_taxonomy.csv`.

### 2.4 Two findings that reframe the QC problem

**Benchmark circularity.** Several sources converge on a methodological trap: assembly quality is commonly assessed by projecting onto a reference, so errors shared between the assembly and the reference are invisible by construction [15,33,35,41,76,88,92,106,124,134]. A method reported at 99.9% precision genome-wide may sit near 94% in clinically relevant genes, and a substantial number of medically relevant genes have no benchmark coverage at all. Genome-wide precision figures are not transferable to the loci where errors matter.

**QC blind spots are concentrated where clinical risk is.** The top-ranked mode, `qc_metric_blind_spot` (20 claims), is precisely the failure of QC in repeats and duplications — the same regions that carry the clinically important paralogous genes [8,15,16,22,30,33,34,63]. QC is weakest exactly where it is needed most.

---

## 3. Prototype 1 — a-priori per-locus resolvability

**Question.** Can we predict, *before sequencing*, which loci will be unreliable — and express it as a calibrated probability rather than a heuristic flag?

### 3.1 Model

For each of 19,369 RefSeq-Select genes (gene body ± 10 kb) the model computes two independent resolution routes and combines them:

- **Spanning route.** A repeat or duplication of length *R* requires a read of length ≥ *R* + 2*A*, where *A* is the unique anchor needed on each side. Expected spanning reads follow from the read-length survival function and coverage; resolution probability is Poisson, P(≥ k_min spanning reads).
- **Assignment route.** Spanning is insufficient when near-identical copies compete: a read must also carry enough distinguishing differences to be assigned to the correct copy. Two copies at identity *p* diverge at rate (1 − *p*) per base, so a read of length *L* carries ~*L*(1 − *p*) informative differences; P(assign) = P(Binomial(*L*, 1 − *p*) ≥ d_min), marginalized over read length. As *p* → 1 this goes to zero regardless of read length — the irreducible-ambiguity regime that no amount of sequencing fixes.

The model has **no fitted parameters**. Features came from segmental duplications, TRF tandem repeats, RepeatMasker satellites, GC/homopolymer composition, measured paralog partner intervals, and exact k-mer multiplicity (k=21 and k=51, computed over a hash-defined 1/12 sample of k-mer space, so multiplicity is exact and only the reportable k-mer set is subsampled).

### 3.2 A curation-free hardness label — and why GIAB CMRG is not one

Validation needs a hardness label that does not depend on the model's own assumptions. We derived one by aligning every gene window from GRCh38 to T2T-CHM13v2.0 (`minimap2 -x asm5 -N 50 -p 0.05`) and scoring placement ambiguity via minimap2's own chain-score ratio *s2/s1*. A locus that cannot be unambiguously placed between two finished, high-quality references is empirically hard, independent of any curation. This label costs under an hour of compute from two public FASTAs and flags 724 of 19,369 genes.

The critical property: **it is populated even where MAPQ is 60 and no secondary alignment is reported.** *STRC* is the clean example — MAPQ 60 but *s2/s1* = 0.76. Counting reported secondary alignments misses this entirely; the chain-score ratio does not.

Against that label the parameter-free model reaches **ROC AUC 0.975 (95% bootstrap CI 0.967–0.982)**, PR-AUC 0.80 against a 3.7% base rate, and a **top-risk-decile odds ratio of 297**.

Against **GIAB CMRG membership the same score reaches only AUC 0.545** (0.520–0.572; n=8,781 clinically relevant genes, 248 positive). The two labels are near-independent (Fisher OR 1.66, p=0.14 within the clinical universe). A cross-label transfer experiment settles the interpretation:

| Model | Fitted on | AUC on measured hardness | AUC on CMRG |
|---|---|---|---|
| Mechanistic (no fitting) | neither | **0.975** | 0.545 |
| 49-feature logistic regression | CMRG | 0.546 (chance) | 0.826 (in-sample) |
| 49-feature logistic regression | measured hardness | 0.991 (in-sample) | 0.649 |

A statistical model fitted to CMRG transfers to measured hardness *at chance*. **GIAB CMRG is a curation-priority set, not a hardness ranking, and using it as ground truth for locus difficulty is a category error** — one worth flagging because it is a natural and tempting choice.

### 3.3 Read length is the binding constraint — a corrected conclusion

This programme's own earlier parameterisation concluded that spanning probability saturates below ~1 Mb at realistic ultra-long coverage, making paralog *assignment* the binding constraint. That conclusion was wrong, and the reason is instructive.

The inherited read-length model used (median 55 kb, σ = 1.15), implying a mean read length of 106 kb and P(read > 250 kb) = 0.094. Re-deriving the lognormal from published (mean 30 kb, read-N50 100 kb) gives mean 30 kb and P(read > 250 kb) = 0.016 — a **5.8-fold overstatement of the upper tail**. Because P(span) for a 200 kb duplication lives entirely in that tail, this single correction reverses the conclusion.

Counting loci that reads cannot span, per design (n = 19,369 each):

| Design | Cannot span | Assignment route rescues | Residual hard (P(resolve) < 0.5) |
|---|---|---|---|
| Illumina 2×150, 30× | 14,100 | 10,937 | 2,455 |
| HiFi (Revio), 30× | 1,996 | 1,848 | 107 |
| ONT R10.4.1, 30× | 1,190 | 543 | 382 |
| ONT-UL, 30× | 248 | 33 | 23 |
| ONT-UL, 40× | 134 | 20 | 11 |
| ONT-UL, 60× | 24 | 0 | 4 |

The assignment route rescues 1,848 of the HiFi-unspannable loci but only 20 at ONT-UL 40× — because by then almost nothing remains for it to rescue. **The general lesson: whether spanning or assignment binds is decided by the read-length distribution's upper tail, i.e. by parameterisation, not by argument.** Any claim of this form must be published with its distributional assumptions attached.

![Span-versus-assign phase diagram]({{artifact:8bd76d73-78c1-469c-b925-767f2d00eeba}})

**Figure 2.** Modelled P(resolve) over ambiguous-element length and divergence from the nearest paralogous copy, with the 79-gene stratified panel located in that space. The panel loci separate cleanly by stratum, and the extremes are named.

### 3.4 What sequencing can and cannot buy

- At **equal coverage**, switching HiFi 30× → ONT-UL 30× takes the residual hard set from 107 to 23 genes — a larger gain than doubling coverage on either library (23 → 4).
- Doubling read-N50 from 100 kb → 200 kb at fixed 40× takes 11 → **0**.
- Sweeping per-base accuracy from 0.99 → 0.9999 at fixed read length changes it **not at all** (11 → 11).

For the loci that remain hard, **length is the lever; coverage and accuracy are not.** This is directly actionable for study design.

Median calibrated risk at 40× ONT-UL by stratum: easy control **0.0017** (n=20), curated hard **0.5946** (n=29), VNTR extreme **0.8087** (n=15), segdup extreme **0.8986** (n=15).

![Risk validation and calibration]({{artifact:dada0e26-024d-4837-9e39-b125d60f50b6}})

**Figure 3.** Calibrated risk by locus stratum with discrimination and calibration panels. Out-of-fold isotonic calibration gives Brier 0.0114 versus 0.0360 for a prevalence-only model.

![Sequencing design comparison]({{artifact:6511350d-9f3e-4da1-a8b9-340d4e355b7a}})

**Figure 4.** P(resolve) per stratum across nine sequencing designs — what each design buys, per locus class.

### 3.5 Calibration reporting, and a metric warning

Out-of-fold isotonic calibration (10-fold stratified; monotone, so AUC is unchanged) gives **Brier 0.0114** against 0.0360 prevalence-only. Restricted to the 738 loci receiving a non-trivial prediction, **ECE is 0.053** for isotonic versus 0.194 for a two-parameter logit link.

**Overall ECE is the wrong metric here and reporting it alone would hide the problem.** It is dominated by ~18.6k trivially-easy loci sitting in one well-fitted mass point: the logit-link model showed overall ECE 0.016 while being overconfident to ECE 0.194 exactly on the loci where the score is actually used. Any calibration claim for a score with a large easy mass point must report ECE restricted to non-trivial predictions.

Robustness: AUC spans 0.967–0.979 (median 0.974) across 36 combinations of k_min (1/3/5), d_min (1/3/6) and anchor model.

The residual hard set is small and **nameable**: chrY ampliconic families (*CDY1*, *DAZ3/4*, *BPY2*), *PCDH11X/Y*, *CNTNAP3*, and RGPD/NBPF/GOLGA expansions.

### 3.6 Limitations

**No assembly was run.** Every P(resolve) is a model prediction, not an observed assembly outcome; validation is against reference-to-reference alignment ambiguity, not measured per-locus assembly errors. The cross-reference label is also not statistically independent of the model's features — it is produced by an aligner responding to the same repeat structure the features describe, so AUC 0.975 should be read as *"the model reproduces what an aligner finds ambiguous"*, which is weaker than *"the model predicts assembly error"*. Read-length parameters are literature-typical inputs, not measurements of any specific run. The score is **gene-level**, and a diagnostic pipeline needs base-level. Two modelling errors were found late by inspecting predictions against known loci and corrected; that they existed suggests others may remain.

---

## 4. Prototype 2 — alignment-representation sensitivity

**Question.** With the sequence held identical, how much does the variant callset depend on the choice of aligner and its parameters — and would an agreement score have flagged the unstable calls?

### 4.1 Design: isolating representation from sequence

The corpus fixes the sequence pair and varies only the algorithm. For 96 loci we took T2T-CHM13 locus sequence as the "assembly" and GRCh38 as the reference — two finished, high-quality genomes. Any callset difference between settings is therefore **purely a representation/algorithm artifact**; the underlying sequence difference is constant by construction. This measures *representation instability*, not assembly error, and that isolation is the point.

The panel spans easy controls (20 zero-segdup genes including *CFTR*, *BRCA2*, *SCN1A*), curated hard loci, segdup extremes, VNTR extremes, plus 17 deliberate controls at loci with documented GRCh38 collapse or false duplication.

Scale: **32 aligner settings × 3 independent callers**, 36.5 Mb GRCh38 / 44.4 Mb CHM13, **2,751,832 raw calls collapsed to 508,429 consensus variants, with 0 failures across 10,752 alignment/calling runs.**

### 4.2 Instability is large, graded, and ordered by repeat content

Fraction of consensus variants *not* reproduced by all 24 minimap2 settings (Wilson 95% CIs non-overlapping between adjacent classes):

| Locus class | n loci | SNV n | SNV unstable | Fragile (<75% of settings) | Called by exactly 1 |
|---|---|---|---|---|---|
| Easy control | 20 | 7,779 | **22.9%** | 7.1% | 2.1% |
| Hard curated | 29 | 10,158 | 32.7% | 11.3% | 5.8% |
| Segdup extreme | 15 | 2,721 | 42.3% | 33.4% | 22.5% |
| Known collapsed | 9 | 5,622 | 50.6% | 27.9% | 5.0% |
| VNTR extreme | 15 | 14,636 | **72.8%** | 31.6% | 12.0% |

**The easy-control figure of 22.9% is the floor, not the noise.** Even in zero-segdup, clinically central genes, roughly a fifth of SNV calls depend on which reasonable parameter setting was chosen. Small indels track the same ordering (20.9% → 65.6%).

Agreement is **graded, not binary** — which is what makes a continuous reliability score possible rather than a binary filter.

![Instability by locus class]({{artifact:d89a9459-8d33-4d63-a159-db4a4d4b6b2c}})

**Figure 5.** Representation instability by locus class with n stated per class. Sequence is identical across all settings; only the algorithm varies.

![Agreement tiers]({{artifact:71ef05f0-54fc-4463-8c2b-79682add14ad}})

**Figure 6.** Graded agreement tiers rather than a binary stable/unstable split.

### 4.3 Tool choice dominates parameter choice

Pairwise Jaccard of per-setting call sets:

| Comparison | Mean Jaccard | Pairs |
|---|---|---|
| Within minimap2 (parameter variation) | **0.941** | 276 (range 0.703–1.000) |
| Within MUMmer4 (parameter variation) | 0.646 | 28 |
| **Across the two aligners** | **0.498** | 192 (range 0.172–0.630) |

The concordance matrix separates into two blocks by algorithm. Under nucmer's 8 settings, 88.5% of SNV consensus variants (n=412,032) are unstable, with delta-filter stringency the dominant lever. Choosing a different aligner changes the answer roughly twice as much as any parameter choice within one aligner.

**Caller variance is separable from aligner variance and comparable in size.** On the *same* minimap2 alignments, small indels are 37.4% unstable under paftools (n=10,727) but 84.8% under svim-asm (n=184); SVs 75.5% (n=864) versus 70.8% (n=976). A single "pipeline uncertainty" number conflates two distinct error terms that must be decomposed.

### 4.4 Breakpoints are less precise than they are reported to be

For consensus variants seen by more than one setting, 95th-percentile position disagreement:

| Class | SV p95 spread | Small indel p95 |
|---|---|---|
| Easy control | 62 bp (n=47) | 4 bp |
| VNTR extreme | 111 bp (n=490) | 17 bp |
| Segdup extreme | 135 bp (n=25) | 10 bp |

Maximum observed SV spread 587 bp; small indel 188 bp. **Base-precise SV breakpoint reporting is over-precise in repeat-rich loci** — a breakpoint should carry a confidence interval, not a single coordinate.

![Breakpoint spread and concordance structure]({{artifact:3ee96bcf-1087-4567-8322-def50498925a}})

**Figure 7.** Breakpoint-spread distributions by class, and the setting-by-setting concordance matrix showing separation into algorithm blocks.

### 4.5 The ensemble score works — and the negative result that bounds it

We scored each call by agreement among the *other* settings and asked whether a genuinely held-out setting reports it (label and score disjoint by construction — not a self-fulfilling metric):

| Aligner / caller | Variant class | AUC (95% CI) | AP | ECE | Brier | n (variant × held-out setting) |
|---|---|---|---|---|---|---|
| minimap2 / paftools | SNV | **0.957** (0.956–0.957) | 0.982 | **0.008** | 0.036 | 1,069,824 |
| minimap2 / paftools | Indel | 0.949 | 0.986 | 0.006 | 0.027 | 257,448 |
| minimap2 / paftools | SV | 0.939 | 0.954 | 0.018 | 0.066 | 20,736 |
| minimap2 / svim-asm | SV | 0.950 | 0.961 | 0.019 | 0.061 | 23,424 |
| MUMmer4 / show-snps | SNV | 0.685 | 0.690 | **0.273** | 0.171 | 3,296,256 |
| MUMmer4 / show-diff | SV | **0.414** | 0.644 | **0.417** | 0.254 | 30,096 |

Within minimap2 the score is **strongly discriminative and genuinely calibrated** — ECE 0.008 for SNVs means the agreement fraction can be read directly as a probability.

**But calibration is not automatic, and this is the most important caveat in the report.** The identical construction over MUMmer4's 8 settings gives AUC 0.685 with ECE 0.273, and for show-diff breakpoints **AUC 0.414 — worse than chance — with ECE 0.417.** An ensemble is only a probability estimator when its members are **exchangeable**; MUMmer4's parameter settings are not (delta-filter stringency imposes a systematic nesting, so agreement measures stringency, not correctness). Calibration must be demonstrated per (tool, caller, variant-class) stratum and never assumed.

![Ensemble score performance]({{artifact:ade1c0bc-3665-43c9-a83f-f5d8be3dc140}})

**Figure 8.** ROC, precision–recall and reliability for the held-out-setting ensemble score, by caller and variant class.

### 4.6 What predicts instability — including an honest negative

Spearman correlation against per-locus unstable fraction, features measured over the *actual aligned window* (n=96 loci):

| Feature | ρ (SNV) | 95% CI | p |
|---|---|---|---|
| STR coverage | **+0.301** | +0.102 / +0.486 | 0.0029 |
| Segdup coverage | −0.025 | −0.237 / +0.194 | 0.81 (null) |

**Repeat content, not paralog identity, is the stronger marginal correlate** — a negative result for the paralog hypothesis at this resolution, and worth stating plainly. The association survives controls, and segdup coverage *does* become significant multivariably: OLS n=96, SNV R² = 0.404 versus 0.291 for controls alone (log locus length + log variant count), ΔR² = 0.113, F-test p = 0.0013; w_str_cov β = +1.046 (p = 2.8×10⁻⁴), w_segdup_cov β = +0.166 (p = 0.027). Indels: R² 0.380 versus 0.235, ΔR² 0.145, p = 2.7×10⁻⁴.

### 4.7 Cost, and why triage is required

Measured wall time over the 96-locus corpus, decomposed by stage (total 11,391 s):

| Component | Seconds | Note |
|---|---|---|
| One default run (minimap2 `-x asm10` PAF + paftools) | **64** | 0.66 s/locus |
| minimap2-only 24-setting ensemble (PAF + paftools) | 1,528 | **24.0× a default run** |
| Full 32-setting × 3-caller sweep | 11,391 | **179× a default run** |
| — of which svim-asm calling | 6,723 | 59% of total budget |

Ensemble cost is **linear in the number of settings**, so the minimap2-family multiple is essentially the ensemble size (24.0× for 24 settings). The full sweep is far more expensive (179×) because svim-asm alone consumes 59% of the budget.

A ~24× multiple is affordable for a gene panel and expensive genome-wide — which is precisely the argument for using Prototype 1's a-priori risk score to triage *where* to spend the ensemble, and for preferring the cheap caller where exchangeability holds.

*Note on cost accounting:* the prototype's own summary quoted a 30.9× full-sweep multiple against a 369.1 s "single default setting" baseline. That baseline is arithmetically total ÷ 32 settings — an average cost per setting across all stages, not the cost of one default run — which makes the resulting multiple circular. The figures in the table above are re-derived from the per-stage timings and are the ones to use.

### 4.8 Clinical cross-reference and limitations

24.2% of unstable SNV calls and 24.7% of unstable indel calls fall in the curated-hard or GIAB CMRG gene set. Within the 11 CMRG loci present, 26.0% of SNV consensus variants are unstable (n=4,702) versus 49.0% outside — **lower inside CMRG only because the corpus deliberately over-samples extreme VNTR loci that CMRG does not cover.** That is a corpus-composition effect and must not be read as evidence CMRG loci are safe.

**Limitations.** This measures representation instability, not assembly error — no assembly was built, and the "truth" is unknown for these differences, so instability is *not* the same as inaccuracy (a call could be stable and wrong). The corpus of 96 loci supports the ordering claims and the non-overlapping CIs but not precise per-class effect sizes. Loci are not statistically independent. The CHM13-versus-GRCh38 sequence pair is one specific divergence regime; a real sample's assembly would carry additional error the corpus excludes by design.

---

## 5. Novel methods specification

Five methods, ordered as they appear in the roadmap rather than by ambition. Each is specified with an algorithm sketch, the truth data it needs, its evaluation design, honest scope limits, and the scientific risk that it fails.


### 5.1 PosteriorPath — Marginalized Per-Base Alignment Confidence

*Replaces single-best-path alignment with a per-base posterior probability of correct placement, computed by marginalizing over the suboptimal chain/path space instead of reporting MAPQ alone.*

**Addresses.** qc_metric_blind_spot, unresolved_clinically_relevant_locus, liftover_representation_failure, benchmark_reference_circularity — MAPQ and QV are aggregate/binary signals that go silent exactly where placement is ambiguous; Prototype 1 shows the chain-score ratio s2/s1 already carries strong ambiguity signal (AUC 0.975) even when MAPQ reports 60, meaning the standard QC field is structurally blind to the failure it should catch.

**Algorithm.**

Model: for a query window q, let the aligner (minimap2 -x asm5-class or equivalent seed-chain-extend engine) enumerate the top-K chains {c_1..c_K} with chain scores {s_1..s_K}, s_1>=s_2>=...  Define a Boltzmann-like posterior over placements: P(c_i | q) = exp(s_i/T) / sum_j exp(s_j/T), with T a temperature calibrated (see below) so that P is a genuine probability rather than a heuristic ratio. This subsumes s2/s1: as T->0, P(c_1) -> 1 iff s_1>>s_2, recovering the existing ambiguity signal as a special case of a properly normalized posterior. For per-base confidence rather than per-chain confidence, extend to a pair-HMM / partial-order alignment over the K chains' induced base-level paths: build a small POA graph from the K CIGAR-aligned representations of q against the corresponding reference intervals, run forward-backward over this graph with emission probabilities from base qualities, and marginalize to get P(base i maps to reference position r) for every base i. Inputs: read/contig-to-reference alignment records with secondary/supplementary alignments retained (not filtered), chain scores from the aligner's internal scoring (expose via a modified minimap2 API call or by re-scoring with the public chaining formula), base qualities. Data structures: a per-window chain-score vector, a POA graph (nodes = reference positions + insertion nodes, edges weighted by chain membership), a forward-backward DP table. Decoding: emit the MAP path as the primary alignment (as today) but attach P(base) per column from the marginal; for variant calling, propagate P(base) into genotype likelihoods as a multiplicative discount, i.e. treat the alignment posterior as a prior on 'this evidence exists at this position' before Bayesian genotyping. Output: a per-base confidence track (bigWig/BEDGraph-like) plus an augmented BAM tag (see PROV tag in Method E) carrying P(map) and the entropy of the chain-score distribution as a single QC scalar per read/base.

**Inputs required.** Query sequence (read or contig) FASTA/FASTQ; reference or reference-window FASTA; aligner internals exposing top-K chain scores (K>=5) and CIGARs per chain, not just the primary; base qualities where available (HiFi/ONT) or none (assembly contigs, in which case emission probabilities fall back to a flat/agreement-based prior).

**Output representation.** BAM/CRAM optional tag 'pc' (per-base confidence, run-length encoded float array aligned to CIGAR) + companion BEDGraph track chrom,start,end,P_map,entropy_bits; plus a per-window summary row: locus_id, s2_s1, temperature_T, mean_P_map, min_P_map, n_bases_below_0.5.

**Cost.** Dominated by top-K chain enumeration (K=5-10x the single-best chain cost, i.e. roughly the same order as one alignment pass, not a 30x sweep) plus POA forward-backward, O(K*L) per window for window length L; expect a small constant-factor overhead (2-5x) over a standard single-pass alignment run, far below the 24× minimap2-family ensemble cost measured for Method D.

**Truth data.** Development: the same GRCh38->T2T-CHM13v2.0 curation-free hardness label used in Prototype 1 (minimap2 -x asm5 -N 50 -p 0.05 alignments, s2/s1-derived ambiguity) across 19,369 genes, which exists today. Validation of per-BASE (not per-locus) calibration requires a base-level truth set — e.g. simulated reads from T2T-CHM13 with known true origin coordinate, or the Prototype 2 96-locus identical-sequence corpus (T2T-CHM13 vs GRCh38, 36.5/44.4 Mb) used as a positive control where true placement is known by construction — this partially exists (Prototype 2 data) but a dedicated base-level simulated benchmark must still be generated.

**Evaluation.** Primary: reliability diagram of P(base correct) vs empirical correctness on held-out simulated reads with known origin, reported separately for the non-trivial-prediction subset (per cross-cutting requirement) since most bases will sit in the trivial-easy mass point (cf. the ~18.6k easy loci pattern from Prototype 1). Metrics: Brier score and ECE restricted to non-trivial predictions (target: comparable to or better than Prototype 1's 0.0114 Brier / 0.053 restricted ECE). Baseline: raw MAPQ and raw s2/s1 ratio as comparators — the new score must strictly dominate s2/s1 in AUC against the hardness label (>0.975) since it is designed to subsume it, and must additionally provide calibrated (not just rank-ordered) probabilities, which s2/s1 alone does not.

**What it does not fix.** Does not fix cases where the read/contig itself is unsupported by underlying data (that is Method B's job) — a confidently-placed but fabricated base still gets high P(map) here. Does not resolve copy-number/paralog assignment ambiguity across a gene family (Method C). Does not address representation instability from downstream variant callers (Method D) — a well-calibrated alignment posterior can still feed an unstable caller.

**Principal risk.** Main risk: the top-K chain enumeration may not capture the true alternative placement when K is too small or when the true alternative involves a structurally different alignment (e.g. a large indel vs SNV cluster) not among the aligner's native chain candidates, silently under-estimating ambiguity. Early signal: if AUC against the curation-free hardness label falls materially below the existing s2/s1 baseline (0.975) after marginalization, the posterior construction is losing rather than subsuming signal, and K must be increased or the chain-generation step redesigned.


### 5.2 SupportGate — Assembly-Support-Aware Alignment and Call Gating

*Carries a per-base read/k-mer support signal from the assembly graph forward through alignment so that variant calls in unsupported contig sequence are automatically flagged or suppressed rather than reported with false confidence.*

**Addresses.** pseudohaplotype_collapse_mosaic, reference_false_duplication_collapse, false_duplication_retained_haplotig, qc_metric_blind_spot — these are the 'clean but wrong' modes (pseudohaplotype_collapse_mosaic explicitly has no coverage anomaly, no graph tangle, normal QV) where the contig is confidently aligned and confidently called but the underlying assembly evidence for that stretch is thin, absent, or a haplotype mosaic; alignment-side QC alone cannot see this because the defect is upstream, in the assembly graph.

**Algorithm.**

Model: define a per-base support function S(i) for contig position i derived from the assembly graph/read layout used to build the contig: S(i) = f(coverage depth d(i), k-mer multiplicity m(i) in the underlying read set, haplotype consistency h(i) — e.g. fraction of spanning reads agreeing with the consensus base at i, and graph-local complexity c(i) — bubble/tangle degree at the corresponding graph node). A simple first instantiation: S(i) = sigmoid(a1*log(d(i)) + a2*h(i) - a3*c(i) - a4*1[k-mer(i) multi-mapping]), with coefficients fit by logistic regression against the truth data below; a richer instantiation replaces this with an HMM over the contig where the hidden state is {well-supported, mosaic-collapsed, low-support} and emissions are (d(i), h(i), c(i)), decoded by Viterbi to get contiguous support-state segments rather than noisy per-base flicker. Inputs: the assembly graph (GFA) or, minimally, the read-to-contig alignment (BAM of reads back on the assembly) used in consensus generation; k-mer multiplicity spectra (e.g. from a k-mer database built over the input read set, meryl-style). Procedure: 1) compute d(i), h(i), c(i), k-mer-multiplicity(i) for every contig base; 2) run the HMM/Viterbi decode to segment the contig into support-state runs; 3) when the contig is subsequently aligned to a reference (Method A's posterior alignment or standard alignment), project the support-state track onto the alignment coordinates; 4) at variant-calling time, gate: a call at reference position r is only reported at standard confidence if the corresponding contig base(s) fall in a 'well-supported' segment; calls in 'mosaic-collapsed' or 'low-support' segments are demoted to a flagged/low-confidence tier rather than suppressed outright (avoiding silent loss of true variants). Output: a per-base support-state track co-registered with the alignment, and a per-call 'support_tier' annotation attached to the VCF.

**Inputs required.** Assembly graph (GFA1/2) or read-to-contig BAM from the assembly pipeline; raw read set or its k-mer database (for multiplicity spectrum); contig-to-reference alignment (from Method A or standard aligner).

**Output representation.** VCF INFO field 'SUPPORT_TIER={high,medium,low,unsupported}' plus 'SUPPORT_SCORE' (float, the HMM state posterior); companion BED track of contig support-state segments: contig,start,end,state,mean_depth,mean_kmer_multiplicity,mean_hap_consistency.

**Cost.** Proportional to one pass of read-to-contig realignment (already computed in most assembly pipelines as part of polishing/QC) plus an O(L) HMM decode per contig of length L; negligible incremental cost if read-to-contig alignments already exist from assembly, otherwise one additional alignment pass comparable in cost to the 63.7 s single-setting run measured in Prototype 2, scaled to genome size.

**Truth data.** Needed: contigs/regions with KNOWN mosaic-collapse or false-duplication status to train and validate the HMM emission model. This does not exist as a labeled corpus today for pseudohaplotype_collapse_mosaic specifically (flagged in the taxonomy as undetectable from the assembly alone without parental/ultra-long data) — trio-based assemblies with parental short-read/linked-read data provide a partial ground truth (mosaic bases will show parental-inconsistent phasing) and must be assembled into a labeled benchmark; this is a genuine data-generation task, not a reuse of existing corpora.

**Evaluation.** Metrics: precision/recall of support-state segmentation against trio-inconsistency-derived labels; calibration (reliability diagram, restricted-ECE) of SUPPORT_SCORE against true mosaic/collapse status per cross-cutting requirement 2. Baseline comparators: raw per-base QV (shown elsewhere to be an average that does not localize error, e.g. the 23,541-vs-349 QUAST discrepancy) and raw coverage-depth-only flagging. Must show support-state segmentation catches cases where QV is normal and coverage shows no anomaly (the defining property of pseudohaplotype_collapse_mosaic) — i.e. non-trivial sensitivity conditioned on normal-QV, normal-coverage subset.

**What it does not fix.** Does not fix reference-side representation instability (Method D) — a well-supported contig base can still be called unstably by different tools/parameters. Does not resolve paralog/copy-number assignment (Method C). Without parental or ultra-long-read data, some mosaic-collapse instances remain fundamentally undetectable (an honest limit inherited directly from the taxonomy entry), so SUPPORT_SCORE should be read as a lower bound on risk, not a guarantee of correctness.

**Principal risk.** Main risk: the support-state HMM may key mostly off coverage depth, which is already a known-blind signal for this exact failure mode (mosaic collapse has normal coverage by definition), yielding a model that just re-derives existing QC and misses the target failure entirely. Early signal: if precision/recall for detecting known trio-inconsistent mosaic segments is no better than a coverage-depth-only baseline, the k-mer-multiplicity and haplotype-consistency features are not adding information and the emission model needs redesign (e.g. incorporating strand-specific or ultra-long-read spanning evidence).


### 5.3 FamilyFlow — Copy-Number-Constrained Global Assignment for Paralogous Families

*Replaces greedy per-contig chaining with a global min-cost-flow assignment of contigs/reads to paralog copies that respects the family's known or estimated copy number.*

**Addresses.** pseudogene_paralog_misattribution, reference_false_duplication_collapse, unresolved_clinically_relevant_locus — Prototype 1 identifies the residual hard loci as specifically the paralog-rich families (chrY ampliconic CDY1/DAZ3-4/BPY2, PCDH11X/Y, CNTNAP3, RGPD/NBPF/GOLGA expansions) where greedy per-contig best-placement assignment is structurally wrong because it optimizes each contig independently rather than jointly across the family's known copy count.

**Algorithm.**

Model: for a paralog family F with n estimated copies (from prior copy-number estimation, e.g. read-depth or k-mer-based CN estimate) and m candidate contigs/alignment chains c_1..c_m each with a vector of chain scores s_{i,j} against candidate copy-locations j=1..n (from Method A's top-K chain output), formulate assignment as a min-cost flow problem: source -> contig nodes (capacity 1 each, m of them) -> copy-location nodes (capacity = expected multiplicity per copy, informed by the CN estimate) -> sink; edge cost from contig i to copy j = -log P(c_i belongs to copy j) derived from the chain score s_{i,j} (reuse Method A's Boltzmann-normalized posterior as the edge cost). Solve with a standard min-cost max-flow algorithm (e.g. successive shortest augmenting paths or network simplex) to get the globally optimal assignment respecting total copy-number capacity, rather than each contig independently picking its argmax chain (which can over- or under-populate copies, exactly the known failure mode behind reference_false_duplication_collapse). Where CN is uncertain, treat n as a random variable with a prior (e.g. from orthogonal read-depth CN calling) and solve the flow problem for a small range of candidate n, selecting by total flow cost + a CN-prior penalty term (a simple form of model selection over capacity settings). Inputs: per-contig top-K chain scores against all candidate copies in the family (from Method A), an independent CN estimate per family member (read-depth or k-mer-based), family membership definitions (precomputed list of known ampliconic/segdup families, e.g. from the residual-hard-locus catalogue). Output: a global assignment matrix (contig -> copy) plus a per-assignment confidence (dual/shadow-price-derived or re-normalized flow-path probability), and a flag for contigs that could not be assigned within capacity (residual/unassigned - itself diagnostic of a CN mis-estimate or missing contig).

**Inputs required.** Multi-way alignment/chain scores of all contigs in a family against all annotated copies (from Method A output or a dedicated all-vs-all aligner pass); independent copy-number estimate per family per sample (read-depth-based, e.g. from HiFi/ONT coverage, or k-mer-based); a curated list of known paralog families and their reference copy coordinates (chrY ampliconic genes, PCDH11X/Y, CNTNAP3, RGPD/NBPF/GOLGA — already nameable from Prototype 1's residual hard loci).

**Output representation.** A per-family assignment table: contig_id, assigned_copy_id, flow_cost, assignment_confidence, alternate_copy_id_2nd_best, score_gap; plus a BED-like per-copy summary: copy_id, n_contigs_assigned, expected_CN, observed_CN, CN_mismatch_flag.

**Cost.** Min-cost flow on a graph with m contigs and n copies (both small, typically <50 nodes per family for the named families) solves in low-order polynomial time (e.g. O((m+n)^3) worst case with network simplex, but practically near-instant given family sizes in the tens) — cost is dominated by the upstream all-vs-all chain-scoring pass, comparable to one extra alignment pass per family, negligible relative to genome-wide alignment cost.

**Truth data.** Development/validation requires families with independently known true copy-of-origin for each contig — e.g. long-read phased trio assemblies of the named ampliconic families, or simulated multi-copy loci with ground-truth origin labels. Partial truth may exist in T2T-CHM13/HG002-style curated assemblies of chrY ampliconic regions; a comprehensive labeled benchmark across all residual-hard families (chrY ampliconic, PCDH11X/Y, CNTNAP3, RGPD/NBPF/GOLGA) does not yet exist and must be assembled, likely via simulation plus the small set of existing manually curated resolutions.

**Evaluation.** Metric: per-contig assignment accuracy (fraction correctly assigned to true copy) compared against greedy-argmax-per-contig baseline, on the named residual-hard families; also report CN-mismatch-flag precision/recall (does the method correctly detect when observed assignment disagrees with expected CN, a proxy for reference_false_duplication_collapse detection). Must show improvement specifically on the pooled-hard-locus set that Prototype 1 measured as unresolved by read length/greedy assignment (e.g. the HiFi30x+ONT-UL30x pooled residual of 9 loci) — i.e. demonstrate that some fraction of these residual-hard loci become resolvable under global constrained assignment even when they remain unresolved under per-contig greedy chaining.

**What it does not fix.** Does not fix cases where reads/contigs are too short to span the repeat unit at all (Prototype 1's read-length binding constraint — no assignment algorithm recovers information that was never sequenced). Does not fix within-copy representation instability (Method D). Depends on an independent CN estimate; if that estimate is wrong, the capacity constraints are wrong and the flow solution will be confidently wrong rather than gracefully degraded.

**Principal risk.** Main risk: independent CN estimates (read-depth or k-mer based) are themselves unreliable in exactly these high-identity paralogous regions (the same regions where mapping is ambiguous), creating a circularity where the capacity constraint used to fix the assignment problem is derived from a measurement with the same underlying failure mode. Early signal: if CN-mismatch-flag precision is poor (many false CN-mismatch flags) specifically in the highest-identity families (e.g. chrY ampliconic), that indicates the CN prior itself is the weak link, not the assignment algorithm.


### 5.4 EnsembleTriage — Cost-Bounded Ensemble Representation-Reliability Scoring

*Produces a per-call reliability score from held-out-setting agreement within an exchangeable ensemble (minimap2-parameter or paftools-caller sweeps), pre-filtered by Prototype-1 a-priori risk to make the cost tractable and restricted to strata where the ensemble is empirically shown to be calibrated.*

**Addresses.** qc_metric_blind_spot, homopolymer_indel_systematic, unresolved_clinically_relevant_locus, benchmark_reference_circularity — these all involve a QC signal (single-setting variant call) that looks confident but is not reproducible across reasonable alternative representations; Prototype 2 directly measured that 22.9-72.8% of consensus variants are representation-unstable and that a held-out-setting agreement score is well calibrated for minimap2-based pipelines (paftools SNV AUC 0.957, ECE 0.008) but NOT for others (MUMmer4 show-diff SV AUC 0.414, worse than chance) — so the method must encode which ensembles are usable, not assume all are.

**Algorithm.**

Model: define an ensemble E of J exchangeable alignment/calling settings (e.g. the 24 minimap2 parameter settings x paftools, shown internally consistent with mean pairwise Jaccard 0.941) that are used to call variants independently. For each consensus variant v, define agreement(v) = (number of settings in E\{j} that call v) / (|E|-1) computed by TRUE leave-one-setting-out construction (label = does held-out setting j call v; score = agreement among the other |E|-1), exactly mirroring Prototype 2's validated construction. Fit an isotonic or logistic calibration map g: agreement(v) -> P(v is reproducible/real) per (aligner-family, caller, variant-class) stratum — separately, never pooled, because exchangeability and calibration do not transfer across tool families (MUMmer4's show-diff AUC 0.414 falsifies pooling). Gate the expensive full-ensemble computation using Prototype 1's a-priori risk score: only run the full |E|-setting sweep on loci whose parameter-free mechanistic risk score exceeds a threshold (e.g. top risk decile, OR 297 vs baseline); for low-risk loci, report the single default-setting call with a high-confidence tag directly (skipping the 24×-cost ensemble). Procedure: 1) score every locus with Prototype 1's risk model (cheap, already computed genome-wide); 2) for loci above threshold, run the minimap2-family ensemble (~24× cost, minimap2-only, avoiding the 59%-of-budget svim-asm caller where its exchangeability with other callers has not been established); 3) compute leave-one-out agreement per call; 4) apply the pre-fit per-stratum isotonic calibration map to get P(reproducible); 5) attach as a VCF annotation. Output: per-call REPCONF score plus the stratum used for calibration, so downstream consumers can check applicability.

**Inputs required.** Multiple alignment settings from a single validated exchangeable tool family (minimap2 parameter sweep, per Prototype 2's 24-setting design); a variant caller with demonstrated per-stratum calibration (paftools for SNV/indel, AUC 0.949-0.957); Prototype 1's a-priori risk score per locus (already computable genome-wide from GRCh38 gene coordinates, no additional sequencing needed) to gate which loci get the full ensemble.

**Output representation.** VCF INFO fields: REPCONF (float, calibrated P(reproducible), 0-1), REPCONF_STRATUM (string, e.g. 'minimap2+paftools+SNV'), REPCONF_N_SETTINGS (int, ensemble size used), REPCONF_GATE ('full_ensemble'|'default_only', indicating whether the locus passed the a-priori risk threshold for full evaluation).

**Cost.** Full minimap2-only ensemble = 24x a single default run (63.7 s baseline -> 1,528 s over the 96-locus corpus); gated by Prototype-1 risk score so that in practice only the top risk decile of loci (odds ratio 297 for hardness) receive the 24x treatment, while the remaining ~90% of loci run at 1x (default single-setting cost), giving an expected genome-wide cost far below the unrestricted 24x full 32-setting x 3-caller sweep measured in Prototype 2.

**Truth data.** Development uses the existing Prototype 2 corpus (96 loci, sequence held identical, 2,751,832 raw calls -> 508,429 consensus variants, 10,752 runs, 0 failures) — this already exists. Validation of the gating rule (does a-priori risk correctly identify which loci need the expensive ensemble) requires cross-referencing Prototype 1's risk scores against Prototype 2's measured instability fractions per locus class (both exist and can be joined today, since both use overlapping locus classes: easy_control, hard_curated, segdup_extreme, vntr_extreme).

**Evaluation.** Primary: reproduce the held-out-setting AUC/ECE per stratum (target: match or exceed paftools SNV AUC 0.957/ECE 0.008, paftools INDEL AUC 0.949, SV AUC 0.939) and explicitly report the negative control (MUMmer4 show-diff AUC 0.414/ECE 0.417) as a stratum that must be EXCLUDED from deployment, not averaged in. Must also report the aligner-vs-caller variance decomposition (within-minimap2 Jaccard 0.941 vs across-aligner 0.498) to justify restricting the exchangeable ensemble to a single tool family. Cost-accuracy tradeoff curve: reliability-score AUC as a function of gating threshold (fraction of loci sent to full ensemble) benchmarked against the ungated 24x sweep.

**What it does not fix.** Does not fix miscalibration in tool families where exchangeability has not been empirically demonstrated (any caller/aligner combination not tested falls back to 'unknown reliability', not to a default score). Does not reduce the true representation instability itself (72.8% in vntr_extreme remains real variability in what the correct call even is) — it only tells you how much to trust a given call, not which single call is correct. Does not address alignment posterior uncertainty at the base level (Method A) or assembly-support gaps (Method B).

**Principal risk.** Main risk: the a-priori risk gate (Prototype 1) and the representation-instability outcome (Prototype 2) are measuring related but distinct things (per-locus resolvability vs per-call representation instability), so the gate may pass many loci that are 'resolvable' by Prototype 1's definition but still highly unstable by Prototype 2's, or vice versa, undermining the cost savings claim. Early signal: low correlation between Prototype-1 risk decile and Prototype-2 measured instability fraction when computed on the shared locus classes (easy_control, hard_curated, segdup_extreme, vntr_extreme) would falsify the gating strategy and require recalibrating the threshold or using a joint/blended score instead of Prototype 1's score alone.


### 5.5 ChainConf — The A-Priori-to-Posterior Confidence Chain

*A single propagated probability, from pre-sequencing per-locus resolvability through post-assembly support and representation-reliability, carried as a standard tag through alignment and variant calling into an explicit clinical reporting gate.*

**Addresses.** unresolved_clinically_relevant_locus, benchmark_reference_circularity, qc_metric_blind_spot, and by composition every other listed mode — this method exists specifically because only 6 of 207 taxonomy claims describe a signal calibrated to a probability, 26/34 failure modes have no per-locus calibrated confidence, and 7 are never surfaced anywhere in the pipeline; ChainConf is the integration layer that makes the other four methods' scores reach the clinical report instead of terminating in intermediate files.

**Algorithm.**

Model: define a chain of three probabilistic signals per locus/call: P_a = Prototype 1's calibrated a-priori resolvability (pre-sequencing, from the isotonic-calibrated mechanistic risk model, out-of-fold Brier 0.0114); P_s = Method B's post-assembly support-state probability at the relevant contig positions (SUPPORT_SCORE); P_r = Method D's representation-reliability score (REPCONF) for the specific call, itself gated to only fire in strata with demonstrated calibration. Combine via a factorized posterior under a conditional-independence assumption (justified because the three signals are measured at genuinely different stages -- pre-sequencing mechanism, post-assembly graph support, post-alignment representation stability -- and empirically each captures a distinct error source, per Prototype 1/2's finding that mechanism generalizes where curation-fit does not, and that caller variance is separable from aligner variance): P_final = P_a * P_s * P_r, renormalized against an empirical joint-calibration curve fit on a held-out validation set (do not simply multiply and trust it — fit g(P_a,P_s,P_r) -> P_true via isotonic regression or a shallow calibrated GAM, since naive multiplication of three marginals is not guaranteed calibrated even if each marginal is). Decision rule / clinical gate: define three tiers by thresholding P_final against operating points chosen from the measured strata (e.g. tier 'reportable' if P_final analogous to the easy_control median calibrated risk band ~0.0017-0.002 complement, i.e. very low residual risk; tier 'flagged-for-orthogonal-confirmation' at intermediate P_final akin to curated-hard median 0.5946 or vntr/segdup extreme median 0.809-0.899 risk bands; tier 'not reportable without manual review' below a floor threshold). Every gated tier requires the underlying P_a, P_s, P_r to be individually present and non-default; a locus with any missing input signal (e.g. no assembly-support data available) is automatically downgraded to 'flagged', never silently defaulted to 'reportable'. Output: one composite tag plus the three components, so the gate is auditable, not a black box.

**Inputs required.** Prototype 1 output (per-gene P_a, precomputed genome-wide, no per-sample sequencing needed); Method B's per-base SUPPORT_SCORE track for the sample's assembly; Method D's REPCONF per call for the sample's alignment/calling run; a held-out validation cohort with known-true clinical variant status for fitting the joint-calibration map g().

**Output representation.** VCF/report-level composite field: CONFCHAIN_P (final calibrated probability), CONFCHAIN_TIER ({reportable, flagged_orthogonal, manual_review}), plus component breakdown CONFCHAIN_PA, CONFCHAIN_PS, CONFCHAIN_PR, CONFCHAIN_MISSING (bitmask of which components were unavailable and defaulted to conservative/flagged treatment). This is the file-format/tag proposal: per-base confidence from Method A's 'pc' tag feeds SUPPORT_SCORE computation, whose segment-level tier feeds Method D's REPCONF computation window, whose calibrated score feeds this final composite -- a single traceable tag lineage from alignment BAM through VCF to clinical report.

**Cost.** Composition cost is the sum of its parts' already-measured costs: Prototype 1's score is genome-wide precomputed (effectively free per sample, ~seconds); Method B's support-state HMM is one read-to-contig pass (already part of standard assembly QC); Method D's REPCONF is gated to the top risk decile at ~24x on that subset only. The joint-calibration fit g() itself is a cheap offline regression (isotonic/GAM on a few thousand validation points), negligible incremental cost. Total incremental cost beyond the four component methods is essentially zero (a lookup/multiply/renormalize step per call).

**Truth data.** Requires a validation cohort with independently confirmed true positive/negative clinical variant calls across the risk spectrum (easy_control through vntr_extreme/segdup_extreme strata) to fit and check the joint-calibration map -- partially available via GIAB CMRG-adjacent samples and the Prototype 2 96-locus corpus but a dedicated clinically-annotated joint validation set spanning all three signal types does not yet exist and must be assembled, likely by combining trio-confirmed variants (for P_s validation) with the existing hardness-labeled corpus (for P_a) and the representation-instability corpus (for P_r).

**Evaluation.** Primary: reliability diagram and restricted-ECE of P_final against true clinical-variant-correctness on the joint validation cohort, benchmarked against each component alone (P_a alone: AUC 0.975/CMRG-transfer 0.545 showing curation-mismatch risk; P_r alone: AUC 0.957/ECE 0.008 in its calibrated stratum) -- P_final must not underperform the best single component in its regime, and should improve over P_a alone specifically on loci where P_a and P_r disagree (the diagnostic case the chain exists to resolve). Report tier-level precision: what fraction of 'reportable' tier calls are actually correct, and what fraction of true positives get pushed to 'manual_review' unnecessarily (false-flag rate) -- this is the clinically-relevant operating characteristic, distinct from raw AUC. Explicitly test and report performance on the CMRG-flagged cross-reference set where 24.2-24.7% of unstable calls fall in curated-hard/CMRG genes, to check the gate does not systematically miss clinically prioritized loci.

**What it does not fix.** Does not fix any individual component's blind spots -- it inherits Method A's chain-enumeration limits, Method B's undetectable-without-parental-data mosaic cases, Method C's CN-estimate circularity, and Method D's tool-family exchangeability restrictions. Does not replace expert manual review for the 'manual_review' tier; it only makes the triage decision auditable and probabilistic rather than the current binary/absent state (only 6 of 207 catalogued claims are currently calibrated at all). Does not address failure modes with no per-locus signal proposed at all in this programme (e.g. phase_switch_error's spatial distribution, which per the taxonomy is not published as a per-locus track).

**Principal risk.** Main risk: the conditional-independence assumption behind P_final = P_a * P_s * P_r may be false in practice -- e.g. a locus with low P_a (hard to resolve a priori) may systematically also produce low-quality assembly graphs, making P_a and P_s correlated rather than independent, causing naive multiplication to over-state confidence in the tails. Early signal: if the fitted joint-calibration map g() deviates substantially from the naive product (i.e. isotonic regression on P_a*P_s*P_r vs true outcome shows large systematic correction needed), that is direct evidence the independence assumption is wrong and the combination rule must be replaced with a jointly-fit model (e.g. a small logistic regression on [P_a,P_s,P_r] jointly rather than a product of marginals).


### 5.6 Cross-cutting requirements

These apply to all five methods and follow directly from results in §3 and §4:

- Calibration (Brier, ECE, reliability diagrams) must be demonstrated per (tool-family, caller, variant-class, locus-stratum) combination and never assumed to transfer -- the programme's own measurements show transfer can fail completely (MUMmer4 show-diff SV AUC 0.414, worse than chance) even when a closely related construction succeeds spectacularly elsewhere (paftools SNV AUC 0.957).
- Overall/pooled ECE is not an acceptable standalone metric whenever a large trivial-easy mass point dominates the distribution (Prototype 1's ~18.6k trivially-easy loci pattern); every method must report ECE restricted to the non-trivial-prediction subset alongside (or instead of) the pooled figure.
- Curation-priority sets (GIAB CMRG, ClinVar pathogenic flags, existing gene panels) must never be used as ground-truth hardness or correctness labels -- Prototype 1 demonstrates a model fit to curation membership transfers to true mechanistic hardness at chance level (0.546), and the CMRG cross-reference in Prototype 2 shows apparent safety inside a curated set can be a corpus-composition artifact rather than a real effect.
- Every calibrated score in this programme must be reported with its measured generalization gap (in-sample vs out-of-fold/held-out/transfer performance), following the demonstrated pattern that in-sample fit (e.g. 0.826 or 0.991 in-sample) can catastrophically overstate out-of-distribution performance (0.546-0.649 transfer).
- Any method that depends on a distributional parameterization (e.g. read-length tails, copy-number priors) must state its parameterization explicitly and show sensitivity to it, since the programme's own earlier prototype reversed its central conclusion (span-vs-assign) purely by mis-parameterizing a lognormal tail (5.8x overstatement, mean 106kb vs actual 30kb).
- All per-locus/per-call confidence outputs must be traceable through a single tag lineage (alignment -> assembly-support -> representation-reliability -> clinical gate) rather than terminating as an intermediate, non-surfaced file -- directly responding to the taxonomy finding that 7 of 34 failure modes are never surfaced anywhere in the current pipeline and 26/34 have no per-locus calibrated confidence at all.

### 5.7 What would falsify this programme

Stated up front so the research is disconfirmable:

- If the parameter-free mechanistic risk score's AUC against the curation-free hardness label, when recomputed across a materially different reference pair (not GRCh38->T2T-CHM13v2.0) or a different aligner backbone, drops substantially below the measured 0.967-0.982 CI and does not recover under the same 36-combination robustness sweep design, the claim that 'mechanism generalizes where curation-fit does not' would be undermined.
- If a held-out-setting ensemble agreement score, when tested on a genuinely new tool family beyond minimap2/paftools and MUMmer4/show-snps/show-diff, consistently produces well-calibrated results (AUC>0.9, ECE<0.02) rather than the observed bimodal pattern (paftools-family well-calibrated, MUMmer4-family near/below chance), it would falsify the claim that exchangeability failure is a structural, tool-family-level property rather than an idiosyncrasy of the two families tested.
- If the a-priori risk gate (Prototype 1 score) shows low or no correlation with Prototype 2's measured per-locus representation-instability fraction on the shared locus classes (easy_control, hard_curated, segdup_extreme, vntr_extreme), the central premise of the confidence chain (Method E) -- that pre-sequencing mechanism, post-assembly support, and post-alignment representation stability are separable, chainable, roughly independent signals -- would be falsified.
- If read-length-tail sensitivity analysis on a new, independently measured read-length distribution (not the published mean-30kb/N50-100kb parameterization) again reverses the span-vs-assign conclusion by a similarly large factor, it would show the entire read-length-driven resolvability story is an artifact of parameterization choice rather than a stable, decision-relevant finding.
- If applying SupportGate (Method B) to trio-validated mosaic-collapse contigs shows no better sensitivity than a naive coverage-depth-only baseline, it would falsify the premise that graph-local/k-mer-multiplicity/haplotype-consistency features carry information beyond what QC already silently misses for the canonical clean-but-wrong failure mode.

---

## 6. Validation and truth-data plan

### 6.1 Truth resources

| Resource | Validates | Key limitations | Exists today |
|---|---|---|---|
| GIAB HG002 Q100 / T2T assembly | Base-level and structural correctness of an assembly/alignment against a diploid, near-error-free reference for a single well-characterized genome; suitable for SupportGa | Single individual/genome — does not capture population-level paralog copy-number diversity; Q100 curation itself required manual/parental data, so extending it to new loci is slow and expens | Exists today (public, GIAB release). |
| GIAB CMRG (Challenging Medically Relevant Genes) | A curated PRIORITY list of clinically relevant genes historically hard to call; useful as a clinical-relevance filter for utility metrics. | Measured in this programme to be a curation-priority set, NOT a hardness label: the parameter-free mechanistic score that reaches AUC 0.975 against true mechanistic hardness reaches only AUC | Exists today (public, GIAB release). |
| HPRC release assemblies (diverse diploid/pangenome assemblies) | Population-level diversity in paralog structure and copy number for FamilyFlow and representation-instability generalization beyond the 96-locus corpus. | Assemblies vary in QC/phasing quality across samples; not all loci have trio backing; copy-of-origin ground truth for ampliconic families is still largely inferred, not independently confirm | Exists today (public HPRC release), but per-locus copy-of-origin labels for paralog families mostly do not exist and would need derivation/curation. |
| T2T-CHM13v2.0 | Complete, gapless reference for computing reference-to-reference placement ambiguity (Prototype 1's curation-free hardness label) and for identical-sequence representatio | Single haploid-derived genome; does not capture population paralog-copy-number variance or represent a 'ground truth' for any other individual's assembly. | Exists today (public). |
| Reference-to-reference placement ambiguity (GRCh38<->T2T-CHM13v2.0, minimap2 -x asm5 -N 50 -p 0.05, s2/s1 chain-score ratio) | Curation-free, mechanistic per-locus hardness label — the ground truth against which Prototype 1's AUC 0.975 was measured. | Captures placement/mapping ambiguity between two reference sequences, not observed assembly error in a real sample; does not capture per-base calibration or assembly-graph support issues (Su | Exists today — computable in under 1 hour from two public FASTAs already in hand. |
| Simulated rearrangements / simulated multi-copy loci with ground-truth origin | Per-base calibration (PosteriorPath) and per-contig copy-of-origin accuracy (FamilyFlow) where no real-sample truth exists. | Simulation fidelity depends on parameterization choices (read-length tail, error model, copy-number priors) that the programme has already shown can reverse conclusions 5.8-fold if mis-speci | Must be generated; simulation pipelines exist as tools but the specific labeled corpora do not. |
| Orthogonal experimental validation (long-range PCR, optical mapping, Fiber-seq) | Independent, non-alignment-based confirmation of structure/copy-number/phasing at specific hard loci — the only truth source not derived from alignment or assembly itself | Low throughput, expensive per locus, cannot scale to genome-wide validation; best used for a small confirmatory subset of the highest-stakes residual-hard loci (the ~9-23 loci pooled hard se | Techniques exist today but must be newly generated per-locus; no existing labeled corpus at genome scale. |
| Trio/pedigree data (parental short-read/linked-read + proband) | De novo false-positive detection and mosaic/collapse status for SupportGate; distinguishes true biological signal from assembly artifact via Mendelian consistency. | Trio-inconsistency is a proxy, not a direct observation of collapse/mosaicism — flagged in the taxonomy that pseudohaplotype_collapse_mosaic is undetectable from assembly alone without paren | Partially exists (some HPRC/GIAB trios); a comprehensive labeled corpus across residual-hard families does not exist and must be assembled/generated. |

### 6.2 Truth data that does not exist and must be generated

**No per-locus OBSERVED assembly-error label exists anywhere in this programme — Prototype 1's hardness label is purely mechanistic (reference-to-reference placement ambiguity), and no actual assembly was ever run and checked against known truth at scale. This is the central limitation of the whole programme's a-priori risk claims.**  
*Generation design:* Run a real assembly pipeline (e.g. HiFi/ONT-UL de novo assembly) on multiple samples with independently known truth (trio-backed or T2T-verified), align resulting contigs back to truth, and score per-locus assembly correctness (collapse, misjoin, missing copy) directly — not inferred from reference alignment ambiguity.  
*Scale:* Start with the 19,369-gene set restricted to the ~2,455-9 residual-hard loci identified per platform (HiFi30x/ONT-UL30x pooled = 9 loci; full residual-hard superset up to ~2,455 for Illumina) across at least 5-10 samples with trio or T2T-quality truth, to get enough per-locus replicate observations to estimate a real observed-error rate.

**No labeled corpus of contigs/regions with KNOWN mosaic-collapse or false-duplication status exists for training/validating SupportGate's HMM emission model, specifically for pseudohaplotype_collapse_mosaic, which the taxonomy flags as undetectable from assembly alone.**  
*Generation design:* Assemble trio-backed samples (proband + both parents, short-read/linked-read or HiFi trio data) at ampliconic/segdup loci, use parental haplotype inheritance to independently confirm true copy number and flag assembly regions inconsistent with Mendelian expectation as mosaic/collapsed.  
*Scale:* On the order of 20-50 trios focused on the named residual-hard families (chrY ampliconic, PCDH11X/Y, CNTNAP3, RGPD/NBPF/GOLGA) to get enough positive (collapsed) examples, since true collapse events are rare per family.

**No comprehensive labeled benchmark of true copy-of-origin per contig exists across all residual-hard paralog families (only partial coverage in T2T-CHM13/HG002-style curated chrY assemblies) for FamilyFlow.**  
*Generation design:* Combine (a) long-read phased trio assemblies of the named ampliconic families with manual curation of copy-of-origin, and (b) simulated multi-copy loci built from real paralog sequence with programmatically assigned ground-truth origin labels for scale.  
*Scale:* Real curated data likely limited to single digits of families/samples; simulated data should cover all named families (chrY ampliconic, PCDH11X/Y, CNTNAP3, RGPD/NBPF/GOLGA) at >=100 simulated instances per family to get stable per-contig accuracy estimates.

**No dedicated clinically-annotated joint validation cohort exists spanning easy_control through vntr_extreme/segdup_extreme strata with independently confirmed true positive/negative clinical variant calls, needed to fit and check ChainConf's joint-calibration map.**  
*Generation design:* Recruit or retrospectively identify a cohort with confirmed clinical variant calls (via orthogonal methods: long-range PCR, optical mapping, Fiber-seq, or clinically adjudicated calls) spanning the full risk spectrum, and prospectively tag every call through the full alignment->support->representation->clinical-gate lineage for evaluation.  
*Scale:* Aim for at least 100-200 confirmed clinical loci per stratum (5 strata: easy_control, hard_curated, segdup_extreme, known_collapsed, vntr_extreme) to support per-stratum calibration claims, given the programme's own finding that a 96-locus corpus supports ordering but not precise per-class effect sizes.

### 6.3 Metric set


**Discrimination.**
- ROC AUC with bootstrap CI (as in Prototype 1's 0.975, CI 0.967-0.982)
- PR-AUC at stated base rate (Prototype 1: 0.80 at 3.7% base rate)
- Odds ratio at top risk decile (Prototype 1: 297)
- Held-out-setting AUC for ensemble agreement scores (Prototype 2: paftools SNV 0.957)

**Calibration.**
- Reliability diagrams (P(correct) vs empirical correctness), reported per (tool-family, caller, variant-class, locus-stratum)
- ECE restricted to the non-trivial-prediction subset (never pooled ECE alone) — Prototype 1's restricted ECE 0.053 vs pooled-misleading 0.194 pattern
- Brier score, out-of-fold (10-fold stratified) where applicable — Prototype 1: 0.0114 vs 0.0360 prevalence-only baseline
- In-sample vs out-of-fold/transfer generalization gap reported alongside every calibrated score (e.g. 0.826/0.991 in-sample vs 0.546/0.649 transfer)

**Clinical utility.**
- Sensitivity at fixed FDR within medically relevant loci (CMRG-overlapping and named residual-hard families)
- Number of reportable calls lost per true error prevented (call-suppression cost of any gating method)
- Fraction of unstable calls falling within curated-hard/CMRG gene set, explicitly checked for corpus-composition artifacts (per Prototype 2's 24.2%/24.7% finding)
- Median calibrated risk by clinical stratum (Prototype 1 pattern: easy_control 0.0017, curated_hard 0.5946, VNTR extreme 0.8087, segdup extreme 0.8986)

### 6.4 Experimental designs

**E1 — Base-level calibration of PosteriorPath**

- *Question:* Does the marginalized per-base posterior probability of correct placement match empirical correctness on reads of known true origin, in the non-trivial-prediction subset?
- *Design:* Simulate reads from T2T-CHM13 across easy/hard/segdup/VNTR strata with known true origin coordinates; run PosteriorPath alignment; bin predicted P(base correct) and measure empirical accuracy per bin, restricted to bases outside the trivial-easy mass point.
- *Sample size:* At least 5-10 million simulated bases stratified across the 5 loci-strata (easy_control, hard_curated, segdup_extreme, known_collapsed, vntr_extreme) to get stable per-bin estimates given expected heavy skew toward the easy mass point.
- *Primary endpoint:* Restricted ECE and Brier score on non-trivial-prediction subset.
- *Success:* Restricted ECE <= 0.053 and Brier <= 0.0114 (matching or beating Prototype 1 locus-level benchmarks), with generalization gap reported and <0.05 AUC drop from in-sample to held-out.
- *Failure:* Restricted ECE > 0.10 or Brier > 0.02, or an undisclosed/large generalization gap (analogous to the 0.826->0.546 CMRG transfer collapse).

**E2 — SupportGate detection of mosaic/collapse status**

- *Question:* Does the assembly-graph support signal detect pseudohaplotype_collapse_mosaic and false-duplication regions better than raw per-base QV or coverage depth?
- *Design:* Build trio-backed assemblies at ampliconic/segdup loci; derive Mendelian-inconsistency-based collapse labels; compare SupportGate's SUPPORT_SCORE segmentation against raw QV and raw coverage-depth baselines using precision/recall and restricted-ECE.
- *Sample size:* 20-50 trios covering the named residual-hard families, sized to capture enough rare true-collapse positive events for a usable precision/recall curve.
- *Primary endpoint:* Precision/recall of support-state segmentation vs trio-derived labels; restricted-ECE of SUPPORT_SCORE.
- *Success:* AUC improvement of >=0.05 over both raw QV and raw coverage-depth baselines, with restricted ECE demonstrated (not assumed) per stratum.
- *Failure:* No AUC improvement over either baseline, or calibration only holds in-sample and collapses on held-out trios.

**E3 — FamilyFlow copy-of-origin assignment accuracy**

- *Question:* Does global min-cost-flow assignment of contigs to paralog copies outperform greedy per-contig chaining on families with known true copy-of-origin?
- *Design:* Apply FamilyFlow and a greedy-argmax-per-contig baseline to the named residual-hard families using curated chrY/T2T-CHM13/HG002 truth plus simulated multi-copy loci with ground-truth labels; measure per-contig assignment accuracy and CN-mismatch-flag precision/recall.
- *Sample size:* All available curated real families (likely single digits) plus >=100 simulated instances per family for statistical power.
- *Primary endpoint:* Per-contig assignment accuracy vs greedy baseline.
- *Success:* >=10 percentage point improvement in assignment accuracy over greedy baseline on at least 3 named families, with CN-mismatch flagging showing usable precision (>=0.7) at recall >=0.5.
- *Failure:* No improvement over greedy baseline, or CN-mismatch flags too noisy to be clinically actionable (precision <0.3 at any usable recall).

**E4 — EnsembleTriage gating validity**

- *Question:* Does Prototype-1's a-priori risk score correctly identify which loci need the expensive representation-reliability ensemble, and does the resulting ensemble score stay calibrated per stratum?
- *Design:* Cross-reference Prototype-1 risk deciles against Prototype-2's measured instability fractions across all 96 loci; measure whether high-risk-decile loci concentrate the unstable calls, then reproduce held-out-setting AUC/ECE per (tool, caller, variant-class) stratum on the existing 508,429-consensus-variant corpus, explicitly testing whether MUMmer4 show-diff-like negative-control strata are correctly excluded.
- *Sample size:* Full existing 96-locus / 508,429-consensus-variant corpus (no new data needed for dev); scale-out validation on an independent 50-100 locus holdout panel recommended before deployment claims.
- *Primary endpoint:* Held-out-setting AUC/ECE per stratum, and precision/recall of the gating rule (top-risk-decile loci vs measured-unstable loci).
- *Success:* Gating rule captures >=80% of the highest-instability loci within the top risk decile/quartile, and ensemble AUC/ECE matches measured benchmarks (paftools SNV AUC>=0.94, ECE<=0.02) while correctly excluding negative-control strata.
- *Failure:* Gating rule misses a majority of high-instability loci, or ensemble metrics degrade materially outside the existing 96-locus corpus, or negative-control strata are not excluded automatically.

**E5 — ChainConf end-to-end clinical calibration**

- *Question:* Does the fully propagated confidence tag (P_final) outperform or at least match its best single component on true clinical-variant-correctness across the full risk spectrum?
- *Design:* Assemble/curate a clinically-annotated joint validation cohort spanning easy_control through vntr_extreme/segdup_extreme strata using orthogonal confirmation (PCR, optical mapping, Fiber-seq) plus CMRG-adjacent samples; propagate P_a (Prototype-1 risk), P_r (Prototype-2 ensemble reliability), and P_support (SupportGate) into P_final; compare reliability diagrams and restricted-ECE of P_final vs each component alone.
- *Sample size:* At least 100-200 confirmed clinical loci per stratum (5 strata), per the statistical-considerations sizing rationale below.
- *Primary endpoint:* Restricted-ECE and AUC of P_final vs true clinical-variant-correctness, benchmarked against each component alone.
- *Success:* P_final restricted-ECE no worse than the best single component in its calibrated regime, and AUC not below 0.975 in Prototype-1's domain or below 0.957/ECE 0.008 in Prototype-2's calibrated domain.
- *Failure:* P_final underperforms any single component in its own regime (e.g. worse than P_a's 0.975 AUC or P_r's 0.957/ECE 0.008), indicating the propagation/fusion step adds noise rather than value.

### 6.5 Statistical considerations

- Multiple testing: with 34 canonical failure modes, 5+ locus strata, and multiple (tool, caller, variant-class) combinations for calibration reporting, apply correction (e.g. Benjamini-Hochberg) across simultaneous stratum-level significance tests (e.g. the segdup/STR coverage regression coefficients) rather than treating each p-value in isolation.
- Non-independence of loci: paralogous families (chrY ampliconic, PCDH11X/Y, RGPD/NBPF/GOLGA) violate the independent-observations assumption behind naive CIs; use cluster-robust or family-level bootstrap resampling (resampling whole families, not individual loci) when computing CIs for any cross-family aggregate statistic.
- The existing n=96-locus corpus (Prototype 2) supports ORDERING claims (e.g. easy_control < hard_curated < segdup_extreme < known_collapsed < vntr_extreme, with non-overlapping Wilson CIs) but is underpowered for precise per-class effect-size estimates or multivariate coefficient stability beyond the reported OLS (n=96, R2 deltas) — treat those regression coefficients as directional, not final.
- To size the next corpus properly: use the Prototype-2 observed effect sizes (e.g. delta-R2=0.113-0.145 for STR coverage) as the basis for a power calculation targeting a pre-specified minimum detectable effect per stratum, and increase n roughly proportionally to the number of strata x candidate covariates being tested simultaneously; a next-generation corpus should target several hundred loci per stratum (not 96 pooled across 5 strata) to get stratum-specific coefficient stability.
- Cross-label transfer results (0.546-0.649) demonstrate that in-sample or single-label performance must never be reported without an explicit held-out or cross-label transfer figure alongside it — any new method's validation report must include both numbers with the gap explicitly stated.
- Calibration metrics (ECE, Brier) are highly sensitive to binning/mass-point structure; always report both pooled and non-trivial-restricted versions, and specify the exact non-trivial-prediction threshold definition used, since it materially changes reported ECE (0.053 vs 0.194 in Prototype 1).

---

## 7. Prioritized roadmap

### Phase 0 — Data-in-hand builds (weeks 1-6) — 6 weeks

**Builds.** (1) PosteriorPath dev build using existing Prototype-1 GRCh38->T2T-CHM13v2.0 hardness label (no new data). (2) EnsembleTriage dev build entirely on existing Prototype-2 96-locus/508,429-consensus-variant corpus, including the gating cross-reference of Prototype-1 risk scores vs Prototype-2 instability fractions. (3) ChainConf tag-schema/lineage skeleton (alignment->assembly-support->representation-reliability->clinical gate) with placeholder fields, so no future method output terminates unsurfaced. (4) Restricted-ECE and generalization-gap reporting harness applied retroactively to all existing prototype numbers.

**Dependencies.** None beyond existing artifacts (19,369-gene hardness label, 96-locus corpus).

| Milestone | Go / no-go criterion |
|---|---|
| EnsembleTriage gating rule reproduces held-out-setting metrics per stratum on existing corpus: paftools SNV AUC>=0.94/restricted-ECE<=0.02, and correctly flags MUMmer4 show-diff (AUC<0.5) for exclusion | GO if paftools strata reproduce within 0.02 AUC of measured (0.957/0.949/0.939) and negative-control stratum is auto-excluded; NO-GO (redesign gating) if negative-control stratum is not flagged or reproduction misses by >0.03 AUC |
| PosteriorPath dev-label AUC on the 19,369-gene set matches Prototype-1 baseline within noise | GO if AUC 0.965-0.985 reproduced from re-run pipeline; NO-GO if outside CI 0.967-0.982, indicating implementation drift before any new claim is made |
| Tag-lineage schema drafted and reviewed against all 34 taxonomy failure modes | GO if every one of the 7 currently-unsurfaced modes has a defined tag field; NO-GO if any remain unmapped |

### Phase 1 — Base-level and support-state truth generation (months 2-6) — 5 months

**Builds.** Simulated-read truth corpus with known origin coordinates (for PosteriorPath per-base calibration) at ~5-10M reads across easy/hard/segdup/VNTR strata; trio-based assembly truth subset (HG002/HPRC trios) for SupportGate mosaic/collapse labels; FamilyFlow partial truth from chrY ampliconic + T2T-CHM13/HG002 curated multi-copy families plus simulated multi-copy loci with ground-truth copy-of-origin.

**Dependencies.** Phase 0 harness (restricted-ECE, gap reporting) must exist to score these; requires read simulator and access to trio short-read/linked-read data (HPRC/GIAB trios).

| Milestone | Go / no-go criterion |
|---|---|
| PosteriorPath restricted-ECE (non-trivial-prediction subset) on simulated-read truth | GO if restricted ECE <=0.053 (Prototype-1 benchmark) and Brier <=0.0114 with reported generalization gap in-sample vs held-out; NO-GO if restricted ECE exceeds 2x pooled-easy floor or gap is undisclosed |
| SupportGate precision/recall of support-state segmentation against trio-inconsistency labels | GO if AUC beats raw per-base QV and raw coverage-depth baselines by >=0.05 AUC on held-out trio loci; NO-GO if it fails to beat either baseline |
| FamilyFlow per-contig assignment accuracy on named residual-hard families (chrY ampliconic, PCDH11X/Y, CNTNAP3, RGPD/NBPF/GOLGA) vs greedy-argmax baseline | GO if global min-cost-flow beats greedy baseline by >=10 percentage points assignment accuracy on >=3 of the named families with independently known copy-of-origin; NO-GO otherwise |

### Phase 2 — Cross-cohort joint calibration and clinical gate (months 6-14) — 8 months

**Builds.** ChainConf joint P_final propagation across a clinically-annotated validation cohort spanning easy_control through vntr_extreme/segdup_extreme strata; incorporation of orthogonal experimental validation (long-range PCR, optical mapping, Fiber-seq) for a confirmatory subset; full 34-failure-mode surfacing audit.

**Dependencies.** Requires Phase 1 truth sets (base-level, support-state, copy-of-origin) as component inputs; requires access to a clinically-annotated cohort (GIAB CMRG-adjacent samples plus new sequencing) and orthogonal wet-lab validation capacity.

| Milestone | Go / no-go criterion |
|---|---|
| P_final reliability diagram / restricted-ECE vs true clinical-variant-correctness, benchmarked against best single component (P_a AUC 0.975 / P_r AUC 0.957 ECE 0.008) | GO if P_final restricted-ECE is no worse than the best single component's ECE in its calibrated regime and AUC is not below 0.975 anywhere in-domain; NO-GO if P_final underperforms any single component in its own regime |
| Clinical utility: sensitivity at fixed FDR in medically relevant loci, and reportable-calls-lost per true-error-prevented | GO if the gate achieves >=90% sensitivity at <=5% FDR in CMRG-overlapping loci while losing <=10% of currently-reportable calls; NO-GO if call loss exceeds 20% for the same FDR target |

### 7.1 Where to start and what to fear

**Cheapest high-value win.** EnsembleTriage: it requires no new truth data (built entirely on the existing 96-locus/508,429-variant Prototype-2 corpus plus Prototype-1's risk scores as a pre-filter), it directly operationalizes the strongest existing result (paftools SNV AUC 0.957, ECE 0.008) while explicitly excluding the demonstrated failure case (MUMmer4 show-diff AUC 0.414), and it bounds cost using the already-measured 24x full-sweep vs 24x minimap2-only overhead figures -- a deployable, cost-bounded reliability score is a few months of engineering on data already in hand.

**Highest risk.** FamilyFlow: the truth data it needs (independently known true copy-of-origin per contig for paralogous families) barely exists -- only partial, small-n curated coverage of chrY ampliconic families and similar loci -- so validation depends on generating trio-phased or simulated ground truth from scratch, and the residual-hard population it targets is already small (pooled HiFi30x+ONT-UL30x P(resolve)<0.5 = 9 loci), meaning even a successful method has a narrow, hard-to-generalize evidentiary base and a real chance the effort produces a method with untestable claims.

**Sequencing recommendation.** Do EnsembleTriage and the Phase-0 harness first (weeks, existing data, high confidence payoff); run PosteriorPath's dev-label reproduction in parallel since it also uses existing data, but gate its calibration CLAIM on Phase-1 simulated-read truth before any deployment claim. Defer SupportGate and FamilyFlow until Phase 1 truth generation is funded, since both are blocked on truth data that does not exist today; do not let ChainConf's clinical gate proceed until at least PosteriorPath and EnsembleTriage have demonstrated per-stratum calibration, since ChainConf's success criterion (not underperforming any single component) is only checkable once those components are independently validated. Treat FamilyFlow as an optional, lower-priority track staffed only if trio/simulated copy-of-origin data becomes available cheaply, given its narrow addressable locus set and high truth-data cost.

---

## 8. Conclusions

1. **The problem is not error but silence.** Of 34 canonical failure modes, 26 carry no calibrated per-locus confidence, 10 are both high-severity and invisible to standard QC, and 7 never surface anywhere. Only 6 of 207 verified claims describe a signal calibrated to a probability.

2. **Locus difficulty is forecastable before sequencing, as a probability.** A parameter-free mechanistic model over 19,369 genes achieves AUC 0.975 against a curation-free hardness label, calibrated to Brier 0.0114. This is computable today from public annotation.

3. **GIAB CMRG is not a hardness label.** AUC 0.545 against it, and a model fitted to it transfers to measured hardness at chance. It is a curation-priority set; treating it as ground truth for difficulty is a category error.

4. **Read length is the binding constraint, and that conclusion is parameterisation-dependent.** Correcting a 5.8-fold overstatement of the ONT ultra-long tail reversed this programme's own earlier conclusion. At equal coverage, HiFi 30× → ONT-UL 30× removes ~5× more at-risk loci than doubling coverage; per-base accuracy moves nothing.

5. **Identical sequence yields materially different callsets.** 22.9% of SNV calls at easy control loci and 72.8% in VNTR loci are not reproduced across reasonable minimap2 settings. Tool choice dominates parameter choice (Jaccard 0.498 across aligners versus 0.941 within minimap2), and caller variance is a separate, comparable error term.

6. **Reliability is measurable but exchangeability is a precondition.** A held-out-setting ensemble score reaches AUC 0.957 with ECE 0.008 within minimap2, yet the same construction on MUMmer4 gives AUC 0.414 — worse than chance. Ensemble calibration must be demonstrated per stratum, never assumed.

7. **The two prototypes compose.** The a-priori score says *where* to spend effort; the ensemble score says *which calls* to distrust. Since the ensemble costs ~24×, triage by a-priori risk is what makes per-call reliability scoring affordable — which is the core of the proposed confidence chain.

---

## 9. Reproducibility

All figures, tables, code and the evidence base are saved as artifacts. Prototype code is deposited per module (feature builds, resolvability engine, calibration, corpus build, alignment sweep, analysis, figures). Data sources: UCSC GRCh38/hs1 golden-path sequence and annotation tracks, GIAB CMRG v1.00 truth sets, T2T-CHM13v2.0. The evidence base comprises 207 claims with 145 unique verified primary sources, retrieved via PubMed/PMC, bioRxiv/medRxiv and OpenAlex during this study.

**Known threats to validity, restated.** No assembly was built in either prototype: Prototype 1 predicts difficulty and validates against reference-to-reference ambiguity, and Prototype 2 measures representation instability with truth unknown. Neither measures assembly accuracy directly, and closing that gap is Phase 1 of the roadmap.

---

## References

145 unique primary sources, all retrieved and verified during this study.

**1.** A comprehensive assessment of tandem repeat genotyping methods for Nanopore long-read genomes *bioRxiv : the preprint server for biology* (2026) doi:10.64898/2026.02.28.708646 PMID:41867861  
**2.** Barbell reveals and resolves demultiplexing and trimming issues in Nanopore data *Bioinformatics (Oxford, England)* (2026) doi:10.1093/bioinformatics/btag349 PMID:42233292  
**3.** Benchmarking Hi-C scaffolders using reference genomes and de novo assemblies *Genome Biol* (2026) doi:10.1186/s13059-026-03978-3 PMID:41803952  
**4.** Benchmarking of sequencing technologies defines optimal strategies for genetic variants detection in a human genome *Genome biology* (2026) doi:10.1186/s13059-026-04048-4 PMID:41952156  
**5.** Detecting foldback artifacts in long-reads *BMC genomics* (2026) doi:10.1186/s12864-025-12492-y PMID:41495659  
**6.** Determinants of haplotype phasing accuracy in long-read human genome sequencing *bioRxiv : the preprint server for biology* (2026) doi:10.64898/2026.05.04.722832 PMID:42388792  
**7.** Efficient near-telomere-to-telomere assembly of nanopore simplex reads *Nature* (2026) doi:10.1038/s41586-026-10105-6 PMID:41639459  
**8.** Evaluating genome assemblies with HMM-Flagger *bioRxiv : the preprint server for biology* (2026) doi:10.64898/2026.02.27.708355 PMID:41847002  
**9.** Genome misassembly detection using Stash: A data structure based on stochastic tile hashing *PLoS One* (2026) doi:10.1371/journal.pone.0333729 PMID:42441722  
**10.** Long-read genome sequencing improves detection and functional interpretation of structural and repeat variants in autism. *Cell Genom* (2026) doi:10.1016/j.xgen.2026.101186 PMID:41806827  
**11.** Rare disease genomics in an era of human pangenomics and telomere-to-telomere genome references *Eur J Hum Genet* (2026) doi:10.1038/s41431-026-02125-7 PMID:42135508  
**12.** Systematic detection of Oxford Nanopore adapter and barcode contamination in GenBank *BMC genomics* (2026) doi:10.1186/s12864-026-12805-9 PMID:41942897  
**13.** Telomere-to-telomere assembly using HERRO-corrected Nanopore Simplex reads *Nature* (2026) doi:10.1038/s41586-026-10563-y PMID:42045451  
**14.** The SMN locus in the T2T era: Structure, gene conversion, and clinical implications. *Trends Genet* (2026) doi:10.1016/j.tig.2026.05.009 PMID:42276860  
**15.** A complete diploid human genome benchmark for personalized genomics *bioRxiv* (2025) doi:10.1101/2025.09.21.677443 PMID:41000953  
**16.** A detailed guide to assessing genome assembly based on long-read sequencing data using Inspector *Nat Protoc* (2025) doi:10.1038/s41596-025-01149-5 PMID:40140633  
**17.** A survey of sequence-to-graph mapping algorithms in the pangenome era. *Genome Biol* (2025) doi:10.1186/s13059-025-03606-6 PMID:40405275  
**18.** An optimized toolkit for high-molecular-weight DNA extraction and ultra-long-read nanopore sequencing using glass beads and hexamminecobalt(III) chloride *Genome research* (2025) doi:10.1101/gr.279943.124 PMID:40127929  
**19.** BCyrius: An Upgraded Version of Cyrius for Accurate CYP2D6 Genotyping From Short-Read Sequencing Data. *Pharmacol Res Perspect* (2025) doi:10.1002/prp2.70065 PMID:39901590  
**20.** Benchmark for simple and complex genome inversions. *bioRxiv* (2025) doi:10.1101/2025.11.28.691176 PMID:41377520  
**21.** Biases from Oxford Nanopore library preparation kits and their effects on microbiome and genome analysis *BMC genomics* (2025) doi:10.1186/s12864-025-11649-z PMID:40389811  
**22.** Complex genetic variation in nearly complete human genomes *Nature* (2025) doi:10.1038/s41586-025-09140-6 PMID:40702183  
**23.** Decoding bacterial methylomes in four public health-relevant microbial species: nanopore sequencing enables reproducible analysis of DNA modifications *BMC genomics* (2025) doi:10.1186/s12864-025-11592-z PMID:40269718  
**24.** Defining and cataloging variants in pangenome graphs. *bioRxiv* (2025) doi:10.1101/2025.08.04.668502 PMID:40799530  
**25.** Efficient near telomere-to-telomere assembly of Nanopore Simplex reads *bioRxiv : the preprint server for biology* (2025) doi:10.1101/2025.04.14.648685 PMID:41332538  
**26.** Evaluation of controls, quality control assays, and protocol optimisations for PacBio HiFi sequencing on diverse and challenging samples *Frontiers in genetics* (2025) doi:10.3389/fgene.2024.1505839 PMID:39845189  
**27.** Gene-Pseudogene Inversions as a Hidden Source of Missing Heritability. *medRxiv* (2025) doi:10.1101/2025.10.01.25336578 PMID:41282915  
**28.** Get ready for short tandem repeats analysis using long reads-the challenges and the state of the art *Frontiers in genetics* (2025) doi:10.3389/fgene.2025.1610026 PMID:40672393  
**29.** HiFi long-read genomes for difficult-to-detect, clinically relevant variants. *Am J Hum Genet* (2025) doi:10.1016/j.ajhg.2024.12.013 PMID:39809270  
**30.** Highly accurate assembly polishing with DeepPolisher *Genome Res* (2025) doi:10.1101/gr.280149.124 PMID:40389286  
**31.** Improving Nanopore sequencing-based core genome MLST for global infection control: a strategy for GC-rich pathogens like *Journal of clinical microbiology* (2025) doi:10.1128/jcm.01569-24 PMID:39912668  
**32.** Long-read sequencing identifies copy-specific markers of SMN gene conversion in spinal muscular atrophy. *Genome Med* (2025) doi:10.1186/s13073-025-01448-2 PMID:40119448  
**33.** Small variant benchmark from a complete assembly of X and Y chromosomes *Nat Commun* (2025) doi:10.1038/s41467-024-55710-z PMID:39779690  
**34.** Structural polymorphism and diversity of human segmental duplications *Nature genetics* (2025) doi:10.1038/s41588-024-02051-8 PMID:39779957  
**35.** T2T-CHM13 improves read mapping and detection of clinically relevant genetic variation in the Swedish population. *Genome Res* (2025) doi:10.1101/gr.279320.124 PMID:40957660  
**36.** The additional diagnostic yield of long-read sequencing in undiagnosed rare diseases. *Genome Res* (2025) doi:10.1101/gr.279970.124 PMID:39900460  
**37.** Unraveling undiagnosed rare disease cases by HiFi long-read genome sequencing. *Genome Res* (2025) doi:10.1101/gr.279414.124 PMID:40138663  
**38.** Verkko2 integrates proximity-ligation data with long-read De Bruijn graphs for efficient telomere-to-telomere genome assembly, phasing, and scaffolding *Genome research* (2025) doi:10.1101/gr.280383.124 PMID:40389285  
**39.** A national long-read sequencing study on chromosomal rearrangements uncovers hidden complexities. *Genome Res* (2024) doi:10.1101/gr.279510.124 PMID:39472022  
**40.** Benchmarking reveals superiority of deep learning variant callers on bacterial nanopore sequence data *eLife* (2024) doi:10.7554/eLife.98300 PMID:39388235  
**41.** Closing the gap: Solving complex medically relevant genes at scale. *medRxiv* (2024) doi:10.1101/2024.03.14.24304179 PMID:38562723  
**42.** Complex genetic variation in nearly complete human genomes *bioRxiv* (2024) doi:10.1101/2024.09.24.614721 PMID:39372794  
**43.** Comprehensive assessment of 11 de novo HiFi assemblers on complex eukaryotic genomes and metagenomes *Genome Res* (2024) doi:10.1101/gr.278232.123 PMID:38428994  
**44.** Evaluating data requirements for high-quality haplotype-resolved genomes for creating robust pangenome references *Genome biology* (2024) doi:10.1186/s13059-024-03452-y PMID:39696427  
**45.** Evaluation of the accuracy of bacterial genome reconstruction with Oxford Nanopore R10.4.1 long-read-only sequencing *Microbial genomics* (2024) doi:10.1099/mgen.0.001246 PMID:38713194  
**46.** Gapless assembly of complete human and plant chromosomes using only nanopore sequencing *Genome research* (2024) doi:10.1101/gr.279334.124 PMID:39505490  
**47.** Gapless assembly of complete human and plant chromosomes using only nanopore sequencing *bioRxiv : the preprint server for biology* (2024) doi:10.1101/2024.03.15.585294 PMID:38529488  
**48.** Graphasing: phasing diploid genome assembly graphs with single-cell strand sequencing *Genome Biol* (2024) doi:10.1186/s13059-024-03409-1 PMID:39390579  
**49.** Highly accurate assembly polishing with DeepPolisher *bioRxiv* (2024) doi:10.1101/2024.09.17.613505 PMID:39345401  
**50.** Local read haplotagging enables accurate long-read small variant calling *Nature communications* (2024) doi:10.1038/s41467-024-50079-5 PMID:39003259  
**51.** Long-read genome sequencing and variant reanalysis increase diagnostic yield in neurodevelopmental disorders. *Genome Res* (2024) doi:10.1101/gr.279227.124 PMID:39299904  
**52.** Misclassification of a frequent variant from PMS2CL pseudogene as a PMS2 loss of function variant in Brazilian patients. *Fam Cancer* (2024) doi:10.1007/s10689-024-00411-1 PMID:38900223  
**53.** Nanopore strand-specific mismatch enables de novo detection of bacterial DNA modifications *Genome research* (2024) doi:10.1101/gr.279012.124 PMID:39358016  
**54.** Personalized pangenome references. *Nat Methods* (2024) doi:10.1038/s41592-024-02407-2 PMID:39261641  
**55.** Phased nanopore assembly with Shasta and modular graph phasing with GFAse *Genome Res* (2024) doi:10.1101/gr.278268.123 PMID:38627094  
**56.** Scalable telomere-to-telomere assembly for diploid and polyploid genomes with double graph *Nat Methods* (2024) doi:10.1038/s41592-024-02269-8 PMID:38730258  
**57.** Sequencing accuracy and systematic errors of nanopore direct RNA sequencing *BMC genomics* (2024) doi:10.1186/s12864-024-10440-w PMID:38807060  
**58.** Small polymorphisms are a source of ancestral bias in structural variant breakpoint placement. *Genome Res* (2024) doi:10.1101/gr.278203.123 PMID:38176712  
**59.** Telomere-to-telomere assembly by preserving contained reads *Genome Res* (2024) doi:10.1101/gr.279311.124 PMID:39406502  
**60.** The impact of FASTQ and alignment read order on structural variant calling from long-read sequencing data. *PeerJ* (2024) doi:10.7717/peerj.17101 PMID:38500526  
**61.** Tradeoffs in alignment and assembly-based methods for structural variant detection with long-read sequencing data. *Nat Commun* (2024) doi:10.1038/s41467-024-46614-z PMID:38503752  
**62.** Unveiling novel genetic variants in 370 challenging medically relevant genes using the long read sequencing data of 41 samples from 19 global populations *Mol Genet Genomics* (2024) doi:10.1007/s00438-024-02158-x PMID:38972030  
**63.** A draft human pangenome reference *Nature* (2023) doi:10.1038/s41586-023-05896-x PMID:37165242  
**64.** A multilocus approach for accurate variant calling in low-copy repeats using whole-genome sequencing. *Bioinformatics* (2023) doi:10.1093/bioinformatics/btad268 PMID:37387146  
**65.** Assembling the perfect bacterial genome using Oxford Nanopore and Illumina sequencing *PLoS computational biology* (2023) doi:10.1371/journal.pcbi.1010905 PMID:36862631  
**66.** Comparing methods for constructing and representing human pangenome graphs. *Genome Biol* (2023) doi:10.1186/s13059-023-03098-2 PMID:38037131  
**67.** Comparison of R9.4.1/Kit10 and R10/Kit12 Oxford Nanopore flowcells and chemistries in bacterial genome reconstruction *Microbial genomics* (2023) doi:10.1099/mgen.0.000910 PMID:36748454  
**68.** Comprehensive de novo mutation discovery with HiFi long-read sequencing *Genome medicine* (2023) doi:10.1186/s13073-023-01183-6 PMID:37158973  
**69.** Evaluation of Liftover Tools for the Conversion of Genome Reference Consortium Human Build 37 to Build 38 Using ClinVar Variants. *Genes (Basel)* (2023) doi:10.3390/genes14101875 PMID:37895222  
**70.** FixItFelix: improving genomic analysis by fixing reference errors. *Genome Biol* (2023) doi:10.1186/s13059-023-02863-7 PMID:36810122  
**71.** GAEP: a comprehensive genome assembly evaluating pipeline *J Genet Genomics* (2023) doi:10.1016/j.jgg.2023.05.009 PMID:37245652  
**72.** GAVISUNK: genome assembly validation via inter-SUNK distances in Oxford Nanopore reads *Bioinformatics* (2023) doi:10.1093/bioinformatics/btac714 PMID:36321867  
**73.** Gaps and complex structurally variant loci in phased genome assemblies *Genome research* (2023) doi:10.1101/gr.277334.122 PMID:37164484  
**74.** Graph construction method impacts variation representation and analyses in a bovine super-pangenome. *Genome Biol* (2023) doi:10.1186/s13059-023-02969-y PMID:37217946  
**75.** High Coverage Highly Accurate Long-Read Sequencing of a Mouse Neuronal Cell Line Using the PacBio Revio Sequencer *bioRxiv : the preprint server for biology* (2023) doi:10.1101/2023.06.06.543940 PMID:37333171  
**76.** Identification of errors in draft genome assemblies at single-nucleotide resolution for quality assessment and improvement *Nat Commun* (2023) doi:10.1038/s41467-023-42336-w PMID:37848433  
**77.** Improved sequence mapping using a complete reference genome and lift-over. *Nat Methods* (2023) doi:10.1038/s41592-023-02069-6 PMID:38036856  
**78.** Pangenome graph construction from genome alignments with Minigraph-Cactus. *Nat Biotechnol* (2023) doi:10.1038/s41587-023-01793-w PMID:37165083  
**79.** Recombination between heterologous human acrocentric chromosomes *Nature* (2023) doi:10.1038/s41586-023-05976-y PMID:37165241  
**80.** Telomere-to-telomere assembly of diploid chromosomes with Verkko *Nature biotechnology* (2023) doi:10.1038/s41587-023-01662-6 PMID:36797493  
**81.** The complete sequence of a human Y chromosome *Nature* (2023) doi:10.1038/s41586-023-06457-y PMID:37612512  
**82.** Variant calling and benchmarking in an era of complete human genome sequences *Nat Rev Genet* (2023) doi:10.1038/s41576-023-00590-0 PMID:37059810  
**83.** Whole-genome long-read sequencing downsampling and its effect on variant-calling precision and recall *Genome research* (2023) doi:10.1101/gr.278070.123 PMID:38190646  
**84.** YaHS: yet another Hi-C scaffolding tool *Bioinformatics* (2023) doi:10.1093/bioinformatics/btac808 PMID:36525368  
**85.** compleasm: a faster and more accurate reimplementation of BUSCO *Bioinformatics* (2023) doi:10.1093/bioinformatics/btad595 PMID:37758247  
**86.** A complete reference genome improves analysis of human genetic variation *Science (New York, N.Y.)* (2022) doi:10.1126/science.abl3533 PMID:35357935  
**87.** AnchorWave: Sensitive alignment of genomes with high sequence diversity, extensive structural polymorphism, and whole-genome duplication. *Proc Natl Acad Sci U S A* (2022) doi:10.1073/pnas.2113075119 PMID:34934012  
**88.** Benchmarking challenging small variants with linked and long reads *Cell Genom* (2022) doi:10.1016/j.xgen.2022.100128 PMID:36452119  
**89.** Chasing perfection: validation and polishing strategies for telomere-to-telomere genome assemblies *Nat Methods* (2022) doi:10.1038/s41592-022-01440-3 PMID:35361931  
**90.** Complete genomic and epigenetic maps of human centromeres *Science (New York, N.Y.)* (2022) doi:10.1126/science.abl4178 PMID:35357911  
**91.** Comprehensive short and long read sequencing analysis for the Gaucher and Parkinson's disease-associated GBA gene. *Commun Biol* (2022) doi:10.1038/s42003-022-03610-7 PMID:35794204  
**92.** Curated variation benchmarks for challenging medically relevant autosomal genes *Nature biotechnology* (2022) doi:10.1038/s41587-021-01158-1 PMID:35132260  
**93.** Curated variation benchmarks for challenging medically relevant autosomal genes *Nat Biotechnol* (2022) doi:10.1038/s41587-021-01158-1  
**94.** Fast and accurate mapping of long reads to complete genome assemblies with VerityMap *Genome Res* (2022) doi:10.1101/gr.276871.122 PMID:36379716  
**95.** Haplotype-resolved assembly of diploid genomes without parental data *Nat Biotechnol* (2022) doi:10.1038/s41587-022-01261-x PMID:35332338  
**96.** HiFiAdapterFilt, a memory efficient read processing pipeline, prevents occurrence of adapter sequence in PacBio HiFi reads and their negative impacts on genome assembly *BMC genomics* (2022) doi:10.1186/s12864-022-08375-1 PMID:35193521  
**97.** Inverted genomic regions between reference genome builds in humans impact imputation accuracy and decrease the power of association testing. *HGG Adv* (2022) doi:10.1016/j.xhgg.2022.100159 PMID:36465187  
**98.** Long-read mapping to repetitive reference sequences using Winnowmap2. *Nat Methods* (2022) doi:10.1038/s41592-022-01457-8 PMID:35365778  
**99.** Merfin: improved variant filtering, assembly evaluation and polishing via k-mer validation *Nat Methods* (2022) doi:10.1038/s41592-022-01445-y PMID:35361932  
**100.** Oxford Nanopore R10.4 long-read sequencing enables the generation of near-finished bacterial genomes from pure cultures and metagenomes without short-read or reference polishing *Nature methods* (2022) doi:10.1038/s41592-022-01539-7 PMID:35789207  
**101.** Segmental duplications and their variation in a complete human genome *Science* (2022) doi:10.1126/science.abj6965 PMID:35357917  
**102.** Semi-automated assembly of high-quality diploid human reference genomes *Nature* (2022) doi:10.1038/s41586-022-05325-5 PMID:36261518  
**103.** TT-Mars: structural variants assessment based on haplotype-resolved assemblies. *Genome Biol* (2022) doi:10.1186/s13059-022-02666-2 PMID:35524317  
**104.** The complete sequence of a human genome *Science (New York, N.Y.)* (2022) doi:10.1126/science.abj6987 PMID:35357919  
**105.** Truvari: refined structural variant comparison preserves allelic diversity. *Genome Biol* (2022) doi:10.1186/s13059-022-02840-6 PMID:36575487  
**106.** Accurate long-read de novo assembly evaluation with Inspector *Genome Biol* (2021) doi:10.1186/s13059-021-02527-4 PMID:34775997  
**107.** Cyrius: accurate CYP2D6 genotyping using whole-genome sequencing data. *Pharmacogenomics J* (2021) doi:10.1038/s41397-020-00205-5 PMID:33462347  
**108.** Haplotype-aware variant calling with PEPPER-Margin-DeepVariant enables high accuracy in nanopore long-reads *Nature methods* (2021) doi:10.1038/s41592-021-01299-w PMID:34725481  
**109.** Haplotype-resolved de novo assembly using phased assembly graphs with hifiasm *Nature methods* (2021) doi:10.1038/s41592-020-01056-5 PMID:33526886  
**110.** Haplotype-resolved diverse human genomes and integrated analysis of structural variation *Science* (2021) doi:10.1126/science.abf7117 PMID:33632895  
**111.** Hidden biases in germline structural variant detection *Genome biology* (2021) doi:10.1186/s13059-021-02558-x PMID:34930391  
**112.** Pangenomics enables genotyping of known structural variants in 5202 diverse genomes. *Science* (2021) doi:10.1126/science.abg8871 PMID:34914532  
**113.** SVIM-asm: structural variant detection from haploid and diploid genome assemblies *Bioinformatics* (2021) doi:10.1093/bioinformatics/btaa1034 PMID:33346817  
**114.** Towards complete and error-free genome assemblies of all vertebrate species *Nature* (2021) doi:10.1038/s41586-021-03451-0 PMID:33911273  
**115.** lra: A long read aligner for sequences and contigs. *PLoS Comput Biol* (2021) doi:10.1371/journal.pcbi.1009078 PMID:34153026  
**116.** A diploid assembly-based benchmark for variants in the major histocompatibility complex. *Nat Commun* (2020) doi:10.1038/s41467-020-18564-9 PMID:32963235  
**117.** Benchmark study comparing liftover tools for genome conversion of epigenome sequencing data. *NAR Genom Bioinform* (2020) doi:10.1093/nargab/lqaa054 PMID:33575605  
**118.** GraphAligner: rapid and versatile sequence-to-graph alignment. *Genome Biol* (2020) doi:10.1186/s13059-020-02157-2 PMID:32972461  
**119.** HiCanu: accurate assembly of segmental duplications, satellites, and allelic variants from high-fidelity long reads *Genome research* (2020) doi:10.1101/gr.263566.120 PMID:32801147  
**120.** Identifying and removing haplotypic duplication in primary genome assemblies *Bioinformatics* (2020) doi:10.1093/bioinformatics/btaa025 PMID:31971576  
**121.** Merqury: reference-free quality, completeness, and phasing assessment for genome assemblies *Genome biology* (2020) doi:10.1186/s13059-020-02134-9 PMID:32928274  
**122.** Progressive Cactus is a multiple-genome aligner for the thousand-genome era *Nature* (2020) doi:10.1038/s41586-020-2871-y  
**123.** Reclassification of a frequent African-origin variant from PMS2 to the pseudogene PMS2CL. *Hum Mutat* (2020) doi:10.1002/humu.23978 PMID:31916644  
**124.** Sensitive alignment using paralogous sequence variants improves long-read mapping and variant calling in segmental duplications *Nucleic acids research* (2020) doi:10.1093/nar/gkaa829 PMID:33035301  
**125.** TandemTools: mapping long reads and assessing/improving assembly quality in extra-long tandem repeats *Bioinformatics* (2020) doi:10.1093/bioinformatics/btaa440 PMID:32657355  
**126.** Telomere-to-telomere assembly of a complete human X chromosome *Nature* (2020) doi:10.1038/s41586-020-2547-7 PMID:32663838  
**127.** The design and construction of reference pangenome graphs with minigraph. *Genome Biol* (2020) doi:10.1186/s13059-020-02168-z PMID:33066802  
**128.** Accurate circular consensus long-read sequencing improves variant detection and assembly of a human genome *Nature biotechnology* (2019) doi:10.1038/s41587-019-0217-9 PMID:31406327  
**129.** Assembly of long, error-prone reads using repeat graphs *Nat Biotechnol* (2019) doi:10.1038/s41587-019-0072-8 PMID:30936562  
**130.** Improved assembly and variant detection of a haploid human genome using single-molecule, high-fidelity long reads *Ann Hum Genet* (2019) doi:10.1111/ahg.12364 PMID:31711268  
**131.** Integrating Hi-C links with assembly graphs for chromosome-scale assembly *PLoS Comput Biol* (2019) doi:10.1371/journal.pcbi.1007273 PMID:31433799  
**132.** SyRI: finding genomic rearrangements and local sequence differences from whole-genome assemblies. *Genome Biol* (2019) doi:10.1186/s13059-019-1911-0 PMID:31842948  
**133.** Systematic analysis of dark and camouflaged genes reveals disease-relevant genes hiding in plain sight. *Genome Biol* (2019) doi:10.1186/s13059-019-1707-2 PMID:31104630  
**134.** A synthetic-diploid benchmark for accurate variant-calling evaluation. *Nat Methods* (2018) doi:10.1038/s41592-018-0054-7 PMID:30013044  
**135.** Long-read sequence and assembly of segmental duplications *Nat Methods* (2018) doi:10.1038/s41592-018-0236-3 PMID:30559433  
**136.** Minimap2: pairwise alignment for nucleotide sequences *Bioinformatics* (2018) doi:10.1093/bioinformatics/bty191  
**137.** Nanopore sequencing and assembly of a human genome with ultra-long reads *Nature biotechnology* (2018) doi:10.1038/nbt.4060 PMID:29431738  
**138.** Stargazer: a software tool for calling star alleles from next-generation sequencing data using CYP2D6 as a model. *Genet Med* (2018) doi:10.1038/s41436-018-0054-0 PMID:29875422  
**139.** Versatile genome assembly evaluation with QUAST-LG *Bioinformatics* (2018) doi:10.1093/bioinformatics/bty266 PMID:29949969  
**140.** De novo assembly of thegenome using Hi-C yields chromosome-length scaffolds *Science* (2017) doi:10.1126/science.aal3327 PMID:28336562  
**141.** Evaluation of GRCh38 and de novo haploid genome assemblies demonstrates the enduring quality of the reference assembly. *Genome Res* (2017) doi:10.1101/gr.213611.116 PMID:28396521  
**142.** Standards and Guidelines for Validating Next-Generation Sequencing Bioinformatics Pipelines: A Joint Recommendation of the Association for Molecular Pathology and the College of American Pathologists *J Mol Diagn* (2017) doi:10.1016/j.jmoldx.2017.11.003 PMID:29154853  
**143.** HAL: a hierarchical format for storing and analyzing multiple genome alignments *Bioinformatics* (2013) doi:10.1093/bioinformatics/btt128  
**144.** Optimal assembly for high throughput shotgun sequencing *BMC bioinformatics* (2013) doi:10.1186/1471-2105-14-S5-S18 PMID:23902516  
**145.** Evolution's cauldron: Duplication, deletion, and rearrangement in the mouse and human genomes *PNAS* (2003) doi:10.1073/pnas.1932072100  