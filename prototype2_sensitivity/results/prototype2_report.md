# Prototype 2 — Alignment-representation sensitivity

**Thesis tested.** With the sequence pair held identical, does the variant callset derived
from an assembly-to-reference alignment change materially with the choice of aligner and its
parameters, and is that instability concentrated in clinically important paralog- and
repeat-rich loci?

**Answer: yes, and the tool-choice term is larger than the parameter term.** Every number
below is measured on the corpus described in §1; nothing is simulated.

## 1. Corpus (Step A)

The "assembly" is T2T-CHM13v2.0 (hs1) regional sequence; the "reference" is GRCh38 (hg38).
Both are finished genomes staged locally, so for each locus the sequence pair is FIXED and
any callset difference between settings is purely a representation/algorithm artifact. This
measures **representation instability, not assembly error** — the isolation is the point.

* **96 loci**, all resolving a CHM13 counterpart (36.5 Mb reference,
  44.4 Mb query).
* Classes: easy_control 20, hard_curated 29, segdup_extreme 15, vntr_extreme 15,
  plus **known-answer positive controls** — known_falsedup 8 (the GRCh38 chr21p false
  duplication covering CBS/U2AF1/CRYAA, plus KCNE1/SIK1/ICOSLG/TRPM3 and the artifactual
  chr21p interval itself) and known_collapsed 9 (MAP2K3, KCNJ12/18, FANCD2, GPRIN2,
  DUSP22, MUC3A, KATNAL2, TAS2R46).
* GRCh38 gene span ±150 kb, with the flank pulled back out of assembly-gap N-runs
  (gene span never trimmed; residual N fraction recorded per locus).
* **The hg38→hs1 counterpart-discovery step used ONE fixed setting** (`minimap2 -cx asm20
  --secondary=no`, alignment blocks clustered on the target with a 300 kb gap tolerance and
  the best-scoring cluster kept) and ran *before* the sweep, so corpus definition cannot
  confound the quantity being measured.

## 2. Sweep (Step B)

**32 aligner settings × 96 loci, 3 callers, 0 failures of 10,752 alignment/calling runs.**

| Axis | Settings |
|---|---|
| minimap2 2.31 presets | asm5, asm10, asm20 |
| z-drop | `-z 50,25 / 400,200 / 1000,500` (also on asm5, asm20) |
| chaining bandwidth | `-r 1k / 10k / 10k,500k` |
| max gap | `-g 1k / 100k` |
| gap open/extend | `-O 8,24 / 32,82`, `-E 3,1 / 4,2` |
| seeding | `-k 15 -w 10`, `-k 25 -w 25` |
| secondary reporting | `--secondary=no`, `-N 5`, `-p 0.1 / 0.9`, `-p 0 -N 100` |
| MUMmer4 nucmer (different algorithm: MEMs + clustering) | `-c 20/65/200`, `--maxmatch`; delta-filter `-1 / -m / -q / -r / none` |

Callers: `paftools.js call` on the PAF (small variants + SVs), **svim-asm on the BAM from the
SAME minimap2 alignments** (isolates caller variance from aligner variance), and
`show-snps`/`show-diff` on the nucmer delta. Caller thresholds were held fixed
(`paftools -l 1000 -L 5000 -q 0`); the defaults (`-l 10000 -L 50000 -q 5`) would discard
exactly the short, MAPQ-0 blocks that segmental duplications produce.

Calls were matched into consensus variants by single-linkage clustering within
(locus, variant class) with a type-aware tolerance (SNV exact, indel ±25 bp, SV ±100 bp).
A consensus variant is **unstable** if <100% of eligible settings report it, and
**fragile** if <75% do.

## 3. Results (Step C)

### 3.1 Instability by class — 2.75M raw calls → 508,429 consensus variants

minimap2/paftools, 24 settings, unstable % (Wilson 95% CI):

| Class | SNV | small indel | SV |
|---|---|---|---|
| easy_control | 22.9% (n=7,779) | 20.9% (n=2,351) | 63.6% (n=55) |
| hard_curated | 32.7% (n=10,158) | 24.8% (n=2,701) | 63.6% (n=110) |
| known_falsedup | 27.5% (n=3,660) | 23.8% (n=838) | 64.0% (n=50) |
| known_collapsed | 50.6% (n=5,622) | 33.4% (n=1,014) | 63.6% (n=44) |
| segdup_extreme | 42.3% (n=2,721) | 36.1% (n=657) | 80.0% (n=30) |
| vntr_extreme | **72.8%** (n=14,636) | **65.6%** (n=3,166) | **80.5%** (n=575) |

Even easy_control is **not** zero: 22.9% of SNVs at zero-segdup loci such as CFTR/BRCA2/SCN1A
are not reproduced by all 24 settings. This is the floor of the effect, not the noise level.

Agreement is graded rather than binary. Fraction **fragile** (<75% of settings): SNVs
7.1% easy_control vs 31.6% vntr_extreme and 33.4% segdup_extreme; SVs 27.3% vs 76.7%
(segdup_extreme). Fraction called by exactly ONE of 24 settings: SNVs 2.1% easy_control vs
22.5% segdup_extreme.

### 3.2 Breakpoint-position spread

SNVs matched at exact position by construction, so spread is 0 by definition — reported for
indels and SVs only, over consensus variants seen by >1 setting.

* small indels: median 0 bp in every class; **95th percentile** 5 bp (easy_control, n=2,295)
  → 18 bp (vntr_extreme, n=2,866); max 188 bp.
* SVs: **95th percentile 62.7 bp** (easy_control, n=47) → **122 bp** (vntr_extreme, n=490)
  and **143 bp** (segdup_extreme, n=25); max 587 bp.

So a breakpoint reported to the base in a VNTR locus can move ~100 bp under a different
reasonable parameter choice.

### 3.3 Tool choice dominates parameter choice

Pairwise Jaccard between per-setting call sets:

* within minimap2 (276 pairs): mean **0.941** (0.703–1.000)
* within MUMmer4 (28 pairs): mean **0.646** (0.299–0.949)
* **across the two aligners (192 pairs): mean 0.498** (0.172–0.630)

The concordance matrix separates into two blocks by algorithm. Within minimap2 the single
most deviant setting is `-g 100k` (max gap), not the preset. Under nucmer's 8 settings,
88.5% of SNV consensus variants (n=412,032) are unstable — delta-filter stringency
(`-1` vs `-m` vs `-q`/`-r` vs none) is the dominant lever.

### 3.4 Caller variance is separable from aligner variance

On the **same** minimap2 alignments: small indels 37.4% unstable under paftools (n=10,727)
vs **84.8%** under svim-asm (n=184); SVs 75.5% (n=864) vs 70.8% (n=976). Caller choice is
therefore an error term of comparable magnitude to aligner choice — the two must be
reported separately.

### 3.5 What predicts instability

Spearman ρ with per-locus unstable fraction, features measured over the **actual aligned
window** (not the gene span — gene-span features cover only a few percent of a ~300 kb
window and mis-measure the exposure):

* SNV (n=96 loci): tandem-repeat coverage ρ=**+0.301** (95% CI +0.102 to +0.486, p=0.0029);
  segdup coverage ρ=−0.025 (CI −0.237 to +0.194, p=0.81) — **null marginally**.
* small indel: STR coverage ρ=**+0.312** (CI +0.090 to +0.505, p=0.0020).
* SV (n=33): no feature significant marginally.

**Controlling for window length and consensus-variant count** (OLS, n=96), the annotation
features still add signal: SNV R²=0.404 vs 0.291 for controls alone, ΔR²=0.113,
F-test p=0.0013; window STR coverage b=+1.046 (p=2.8e-4) and **window segdup coverage
b=+0.166 (p=0.027)** — segdup coverage IS associated once call density is controlled for,
though it is not a marginal predictor. Small indels: R²=0.380 vs 0.235, ΔR²=0.145, p=2.7e-4.
Negative satellite-coverage coefficients (b≈−1.3) reflect loci where high satellite content
suppresses alignment (and hence calls) altogether rather than destabilising them.

**Honest negative:** repeat content, not paralog identity, is the stronger measured
correlate of representation instability in this corpus. The a-priori resolvability model's
finding that paralog *assignment* binds for read-based sequencing is a claim about a
different mechanism, and this experiment neither confirms nor contradicts it.

### 3.6 Ensemble agreement as a reliability signal — the key test

Evaluated by **held-out setting**: for each held-out setting h, score = agreement among the
other 23 settings (h contributes nothing to it), label = whether h itself reports the call.
Score and label come from disjoint sets of settings, so the score is not a function of its
own label.

| Caller / stratum | ROC-AUC (95% CI) | AP | ECE | Brier | n (variant × held-out pairs) |
|---|---|---|---|---|---|
| paftools SNV | **0.956** (0.956–0.957) | 0.982 | 0.008 | 0.036 | 1,069,824 |
| paftools indel | 0.949 (0.948–0.951) | 0.986 | 0.006 | 0.027 | 257,448 |
| paftools SV | 0.939 (0.935–0.943) | 0.954 | 0.018 | 0.066 | 20,736 |
| svim-asm SV | 0.950 (0.946–0.953) | 0.961 | 0.019 | 0.061 | 23,424 |
| show-snps SNV | 0.685 (0.684–0.686) | 0.690 | 0.273 | 0.171 | 3,296,256 |
| show-diff SV | **0.414** (0.406–0.421) | 0.644 | 0.417 | 0.254 | 30,096 |

Within minimap2 the agreement score is both **discriminative and well calibrated**
(ECE ≤ 0.018): it can be read directly as a probability that another reasonable setting
would report the call. Across MUMmer4's 8 settings it is poorly calibrated (ECE 0.21–0.27),
and for `show-diff` breakpoints it is **worse than chance** (AUC 0.41) — an ensemble score
is only meaningful over a set of settings that are actually exchangeable.

### 3.7 Clinical cross-reference

Of unstable minimap2/paftools calls, **24.2% of SNVs and 24.7% of small indels** fall in the
curated-hard or CMRG gene set. Within GIAB CMRG loci present in the corpus (11 genes),
26.0% of SNV consensus variants are unstable (n=4,702 calls in CMRG loci). Instability is
*lower* inside CMRG than outside it here (49.0%), because the corpus deliberately
over-samples extreme VNTR loci that CMRG does not cover — a corpus-composition effect, not
evidence that CMRG loci are safe.

### 3.8 Cost of an ensemble

Measured wall time, 96 loci, single-threaded per job:

* one default run (`minimap2 -x asm10` + paftools) = **46.5 s** (0.48 s/locus)
* 24-setting minimap2+paftools ensemble = 1,528 s = **32.8×**
* full 32-setting × 3-caller sweep = **244.8×** a single default run (3.16 CPU-hours total;
  svim-asm alone accounts for 6,723 s, 59% of the budget)

A ~30× budget buys a calibrated per-call reliability score. That is affordable for a gene
panel and expensive genome-wide, which argues for targeting the ensemble at loci an
a-priori resolvability model already flags.

## 4. Limitations

1. **Measures representation instability, not assembly error.** Both sequences are finished
   references; a real draft assembly adds its own error term on top of what is measured here.
2. Two aligners only (minimap2, MUMmer4). Others (LASTZ, AnchorWave, wfmash, GraphAligner,
   unimap) were not run, so the across-tool Jaccard of 0.498 is an estimate from a
   single tool pair.
3. **n is small in the SV stratum** (30–575 consensus variants per class; segdup_extreme
   SV n=30 across 7 loci), so SV CIs are wide and the class ordering within SVs is not
   resolved.
4. svim-asm produced far fewer small-indel consensus variants (n=184) than paftools
   (n=10,727) because it is an SV caller; the indel comparison in §3.4 is therefore between
   unequal call densities.
5. The unstable/fragile definitions treat all 24 minimap2 settings as equally reasonable.
   Some (e.g. `-g 100k`, `-p 0 -N 100`) are deliberately extreme; a weighted definition
   would lower the absolute percentages while preserving the class ordering.
6. Per-locus regression has n=96 (n=33 for SVs), so feature coefficients are imprecise;
   the CIs are reported rather than point estimates alone.
7. Consensus clustering with a fixed tolerance can merge two genuinely distinct nearby
   variants in tandem repeats, which would inflate apparent agreement there.
8. GRCh38 assembly gaps remain inside some windows (up to 33% N in a few segdup_extreme
   loci); N fraction is recorded per locus in the manifest but not regressed out.

## 5. Implications for the novel-methods phase

1. A callset carries an **unreported tool-dependent error term**. Publishing an assembly
   callset without naming aligner, version, parameters and caller under-specifies it, and
   the term is largest exactly where clinical interpretation is hardest.
2. **Ensemble agreement over minimap2 parameter space is a usable, calibrated per-call
   reliability signal** (AUC 0.94–0.96, ECE ≤ 0.018) — a direct answer to the central
   finding that 26 of 34 failure modes lack per-locus calibrated confidence.
3. But calibration is **not automatic**: the same construction over MUMmer4 settings, and
   over show-diff breakpoints, is poorly calibrated or worse than chance. Ensemble members
   must be exchangeable, and calibration must be demonstrated per (tool, caller, stratum),
   not assumed.
4. **Report aligner and caller variance separately.** They are comparable in magnitude and
   a single "pipeline uncertainty" number conflates them.
5. **Breakpoint reporting needs an interval, not a coordinate.** A 95th-percentile spread of
   ~100–140 bp in VNTR and segdup loci means base-precise SV breakpoints are
   over-precise there.
6. Cost (~30× for a calibrated score) argues for a **two-stage design**: an a-priori
   resolvability model triages loci, the ensemble runs only where triage flags risk.
7. Repeat content, not paralog identity, is the stronger predictor of *representation*
   instability — the reliability model should include both, and should not assume the
   paralog-driven mechanism transfers from read-based resolvability.
