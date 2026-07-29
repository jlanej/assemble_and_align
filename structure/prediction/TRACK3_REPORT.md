# Track 3 — Clinical loci under a real assembly: does the a-priori risk score survive contact with reality?

**Sample.** NA19240 (Yoruban, 1000G YRI trio child), HPRC release2 v1.0.1, both
haplotype assemblies. **Reference.** T2T-CHM13v2.0. **Predictor under test.**
Prototype 1's parameter-free per-locus resolvability risk, computed from GRCh38
annotation alone with no knowledge of this assembly.

Every number below is measured. Nothing is simulated. Outcome definitions were
written to `PREREGISTRATION.md` before any outcome was computed; the four
deviations from that document are logged in its §5.

---

## 0. Headline

The a-priori score **does** transfer to a real de novo assembly, but its
apparent strength depends almost entirely on which alignment method defines the
outcome. Against a minimap2-derived outcome it scores AUC 0.955; against an
outcome derived from an independently produced minigraph-cactus alignment of the
same assembly it scores 0.882, and its *calibration* collapses (ECE 0.026 →
0.343). Prototype 1's headline AUC of 0.975 was measured with minimap2 against a
minimap2 label; the honest external number, when the shared-method component is
removed, is **0.882 [0.812–0.959]**.

Separately, and contrary to the expectation that motivated this track: a real
assembly does **not** produce more unstable callsets than identical reference
sequence. At every locus class the real-assembly SNV instability is equal to or
*below* Prototype 2's identical-sequence figure.

---

## 1. STEP 1 — Lifting the panel from GRCh38 to CHM13

The Prototype 1 risk map is on GRCh38; this track's reference is CHM13. All
19,369 RefSeq-Select genes were lifted with the UCSC `hg38ToHs1` chain, using a
chain arithmetic implementation written for this track (`chainlift.py`) rather
than the `liftOver` binary, so that failure modes could be **counted and
characterised** instead of collapsing into a binary success/fail.

**Parser validation.** 7,706 chains / 823,517 blocks parsed; 0 chains whose
first and last block disagreed with the header `tStart`/`tEnd`; negative-strand
block coordinates reproduce the header-derived forward extent exactly.

| lift status | n | median a-priori risk | fraction `xr_hard` | mean segdup cov |
|---|---|---|---|---|
| `ok` (≥95% of span mapped) | 19,229 | 0.0000 | 0.035 | 0.061 |
| `partial` (50–95%) | 124 | 0.0000 | 0.355 | 0.337 |
| `partial_low` (<50%) | 9 | 0.0000 | 0.778 | 0.383 |
| `multi_chrom` | 4 | 0.0003 | 0.750 | 0.593 |
| `span_blowout` (>5× span) | 3 | 0.0000 | 0.496 | 0.496 |

**Mapping success rate 19,353 / 19,369 = 99.92%** (`ok` or `partial`). Sixteen
genes fail outright.

**The lift failures are not random.** Genes with an imperfect lift are enriched
10–22× for measured cross-reference hardness relative to cleanly-lifted genes
(3.5% `xr_hard` for `ok` vs 35.5% for `partial`, 77.8% for `partial_low`, 75.0%
for `multi_chrom`). This confirms the brief's expectation that loci which fail to
map are enriched for exactly the hard cases, and it means any GRCh38→CHM13
analysis that silently drops unlifted loci discards a hardness-enriched
subpopulation. All 16 failures are retained in
`lift_hg38_to_chm13_all_genes.csv.gz`.

**Coordinate-convention verification.** `pysam` 0-based half-open fetch and
`samtools faidx` 1-based inclusive extraction return byte-identical sequence for
the same interval (checked explicitly). The inverted assembly→CHM13 chain
mapping was validated by sequence round-trip: **median per-block identity
0.99925 (min 0.99801) over 607 gapless blocks at 12 loci × 2 haplotypes** —
i.e. exactly human-vs-human divergence, confirming the coordinate arithmetic end
to end. (A naive whole-interval comparison gives ~0.35 identity because interior
indels shift the register; that is expected and is why the check is per-block.)

---

## 2. STEP 2 — Extraction and the sweep on real assembly sequence

**Extraction.** 70 panel loci × 2 haplotypes = 140 extractions, all of which
recovered sequence (0 absent). Chain-level status: 100 `ok`, 35 `partial`, 3
`partial_low`, 2 `multi_chrom`. Only 2 of 140 were split across contigs. This is
consistent with the near-T2T contiguity of this assembly (mat 65 sequences /
16 internal gaps; pat 64 / 17) and means **contig fragmentation is not a
material driver of failure in this sample** — a finding worth stating precisely
because the original experimental design anticipated otherwise.

**Sweep.** Prototype 2's protocol was re-run with the aligner settings, caller
thresholds and consensus rules byte-identical (24 minimap2 settings + 8 nucmer
settings; `paftools.js call -l 1000 -L 5000 -q 0`; `show-snps -HTlr` /
`show-diff -qH`), changing exactly one term: the query is real NA19240 assembly
sequence. 140 jobs, **0 failures**, 4,507,353 raw calls → **819,386 consensus
variants**.

### 2.1 The headline comparison

minimap2 + paftools, 24 settings, % of consensus variants not reproduced by all
settings (Wilson 95% CI). "P2" = Prototype 2's identical-sequence numbers.

| class | SNV real (n) | SNV P2 (n) | diff [95% CI] | indel real | indel P2 |
|---|---|---|---|---|---|
| easy control | **21.9%** (20,791) | 22.9% (7,779) | −0.010 [−0.021,+0.001] | 24.0% (6,119) | 20.9% |
| curated hard | **29.4%** (26,057) | 32.7% (10,158) | −0.033 [−0.044,−0.022] | 27.7% (6,981) | 24.8% |
| segdup extreme | **30.9%** (11,568) | 42.3% (2,721) | −0.114 [−0.134,−0.094] | 31.8% (2,246) | 36.1% |
| VNTR extreme | **69.8%** (20,546) | 72.8% (14,636) | −0.031 [−0.040,−0.021] | 64.1% (4,842) | 65.6% |

**A real de novo assembly does not destabilise callsets relative to identical
reference sequence.** SNV instability is *lower* on the real assembly in all four
classes (three significantly; segdup extreme by 11.4 points). The class ordering
is preserved almost exactly — easy control ~22%, VNTR extreme ~70%.

This inverts the expectation the track was designed around. Two candidate
explanations, and the honest limit on separating them:

1. **Reference asymmetry.** Prototype 2 aligned CHM13→**GRCh38**; this track
   aligns NA19240→**CHM13**. GRCh38 contains collapsed and falsely-duplicated
   regions that CHM13 resolves, so part of Prototype 2's instability was
   *reference* artifact rather than query difficulty. Aligning to a complete
   reference removes it. The segdup class — where GRCh38's defects are
   concentrated and where the drop is largest (−11.4 pts) — is consistent with
   this.
2. **Assembly quality.** This is a near-T2T HPRC release2 assembly, not a draft.
   Its own error term is evidently small enough not to overcome (1).

**These two are not separable with the data in hand**, because reference and
query changed together between the two experiments. The comparison as run
bounds the *combined* effect and shows it is non-positive; it does not isolate
either term. Doing so would require re-running Prototype 2's CHM13→GRCh38
sweep with NA19240 as query against GRCh38, which was not run here.

**Measured divergence — the term Prototype 2 did not have.** NA19240-vs-CHM13
gap-compressed divergence at the sweep loci: easy control 1.30×10⁻³, curated hard
1.63×10⁻³, segdup extreme 0.91×10⁻³, VNTR extreme 2.74×10⁻³; genome-wide median
over 3,385 loci 1.30×10⁻³. Prototype 2's query was the reference, so its
divergence was 0 by construction. Real population divergence of this magnitude
therefore adds no net instability at this assembly quality.

### 2.2 Tool choice still dominates parameter choice — replicated

| comparison | real assembly | Prototype 2 |
|---|---|---|
| within minimap2 (276 pairs) | 0.956 (0.764–1.000) | 0.941 |
| within MUMmer4 (28 pairs) | 0.763 (0.424–0.945) | 0.646 |
| **across aligners (192 pairs)** | **0.646** (0.287–0.733) | 0.498 |

nucmer/show-snps SNV instability on the real assembly is 87.4% [87.3–87.5],
n=661,708 — reproducing Prototype 2's 88.5%. The finding that the algorithm
family, not its parameters, is the dominant term survives contact with a real
assembly.

### 2.3 Haplotype concordance — a diploid-only observable

Per-locus instability correlates strongly but imperfectly between the two
haplotypes of the same individual: SNV Pearson r = 0.795 (p = 2×10⁻¹⁶, n = 70
loci), mean absolute difference 0.108; small indel r = 0.770, mean absolute
difference 0.106. Neither earlier prototype could observe this, having no second
haplotype. A ~10-point instability difference between a person's own two
haplotypes at the same locus is an error term invisible to any haploid analysis.

---

## 3. STEP 3 — The prospective validation

### 3.1 Design

3,385 loci were measured: **all 1,353 lifted non-chrY genes with non-zero
a-priori risk**, plus a **random 2,032-gene sample (11.3%) of the 17,948
zero-risk genes**, with the zero-risk stratum inverse-probability weighted
(w = 8.83) so every reported metric estimates the genome-wide quantity rather
than a panel-enriched one. Each locus is the CHM13 gene span ±10 kb, aligned to
each haplotype with `minimap2 -cx asm5 -N 50 -p 0.05` — the same flags Prototype 1
used to build its own label, so the only changed term is the target.

The pre-registered label `asm_hard` fires when either haplotype is unplaced, at
MAPQ 0, ambiguous (chain-score ratio s2/s1 ≥ 0.5), below 0.90 primary coverage,
or split across contigs.

**A second, method-independent label was added** (deviation D4, not a
substitution). The pre-registered label is minimap2-derived and Prototype 1's
training label `xr_hard` was *also* minimap2-derived, so a shared-method
component cannot be excluded from any score computed against it. HPRC ships
minigraph-cactus chains aligning this assembly to CHM13 — a different algorithm,
produced independently by the HPRC. `cactus_hard` applies the same lift-status
rule to those chains. Both labels are reported side by side throughout.

Observed rates: `asm_hard` 19.7% (667/3,385 unweighted), `cactus_hard` 5.5%
(187), haplotype-discordant 1.6% (54). Weighted base rates 3.74% and 1.21%.

**Label composition caveat.** 658 of the 667 `asm_hard` positives fire on the
`ambiguous` criterion alone; unplaced 0, MAPQ-0 11, low-coverage 35, split 8.
The composite is in practice a single-criterion label, and the near-absence of
unplaced and split loci is itself the near-T2T contiguity result restated.

### 3.2 Discrimination

| label | AUC [bootstrap 95% CI] | PR-AUC | base rate | n |
|---|---|---|---|---|
| `asm_hard` (minimap2) | **0.955 [0.925–0.981]** | 0.772 | 0.037 | 3,385 |
| `asm_hard_both` (both haplotypes) | 0.987 [0.970–0.995] | 0.781 | 0.032 | 3,385 |
| **`cactus_hard` (independent)** | **0.882 [0.812–0.959]** | 0.242 | 0.012 | 3,385 |
| `hap_discordant` | 0.733 [0.634–0.891] | 0.030 | 0.005 | 3,385 |

CIs are 2,000-sample case-resampling bootstraps; weights applied throughout.

**Top-risk-decile odds ratio: 40.8 [Woolf 29.7–56.1]** against `asm_hard` and
**14.6 [10.6–20.0]** against `cactus_hard`, versus **297** reported by
Prototype 1 against its own reference-to-reference label. The score still
concentrates risk by more than an order of magnitude, but the effect size is
7–20× smaller than the internal validation implied.

### 3.3 Calibration — where the model actually breaks

Following Prototype 1's own warning that overall ECE is misleading when a large
mass of trivially-easy loci occupies one well-fitted bin, ECE is reported both
overall and restricted to the 1,353 loci receiving a non-trivial prediction.

| label | ECE overall | **ECE restricted (n=1,353)** | Brier |
|---|---|---|---|
| `asm_hard` | 0.003 | **0.026** | 0.0127 |
| `cactus_hard` | 0.023 | **0.343** | 0.0223 |

Against the minimap2 label the isotonic calibration **transfers**, and does so
better than in Prototype 1's own internal evaluation (0.026 here vs 0.053
there) — a genuinely positive result: a calibration map fitted on GRCh38
reference-to-reference data remains valid on a different individual's real
assembly against a different reference.

Against the independent label it **fails**. The restricted reliability curve is
monotone but grossly over-confident at every level: loci predicted at 0.83
are hard 24% of the time; loci predicted at 0.92 are hard 41% of the time. The
ranking survives, the probability does not.

**Interpretation.** Discrimination is partly method-portable; calibrated
probability is not. Because the earlier phase established that only 6/207
claims in this field are calibrated at all, this matters: a consumer told
"p = 0.83 this locus is unreliable" would be wrong by a factor of ~3.5 if their
pipeline is not minimap2. This is the same structural lesson as Prototype 2's
exchangeability finding — a score calibrated within one tool family does not
carry to another — now demonstrated for an *a-priori* model rather than an
ensemble.

### 3.4 Route decomposition — and two honest negatives

AUC of individual components against each label:

| predictor | vs `asm_hard` | vs `cactus_hard` |
|---|---|---|
| full mechanistic risk | 0.955 [0.926–0.982] | 0.882 [0.811–0.958] |
| **span route** (1 − P(span)) | 0.970 [0.948–0.986] | 0.910 [0.832–0.974] |
| assignment route (1 − P(assign)) | 0.928 [0.902–0.956] | 0.850 [0.776–0.930] |
| segdup coverage alone | 0.975 [0.953–0.991] | 0.914 [0.838–0.976] |
| **51-mer multiplicity alone** | **0.980 [0.962–0.994]** | **0.921 [0.862–0.973]** |
| STR coverage alone | 0.469 [0.441–0.498] | 0.398 [0.338–0.455] |

**The span route beats the assignment route against real outcomes** (0.970 vs
0.928 on `asm_hard`; 0.910 vs 0.850 on `cactus_hard`), on both labels
independently. This *supports* Prototype 1's read-length-binds conclusion,
now against real assembly outcomes rather than a model.

**Negative 1 — the composite model is beaten by its own inputs.** A single
measured feature, 51-mer multiplicity, scores 0.980 against `asm_hard` where the
full mechanistic model scores 0.955; segdup coverage alone scores 0.975. The
CIs overlap, so this is not a decisive defeat, but there is no evidence the
mechanistic composition buys discrimination over its simplest component. Its
value is that it emits a calibrated probability and names a limiting mechanism —
not that it ranks better.

**Negative 2 — tandem-repeat coverage is at or below chance here** (0.469 and
0.398), whereas Prototype 2 found STR coverage its *strongest* marginal
correlate of representation instability (ρ = +0.301, p = 0.0029). The two are
not in contradiction: they measure different outcomes (placement ambiguity vs
callset reproducibility). A VNTR is reliably *placed* and unreliably
*represented*; a segdup is unreliably *placed*. Any composite reliability score
must keep these separate, and a single "hard locus" flag conflates them.

---

## 4. STEP 4 — The named loci

**chrY dropped.** NA19240 is female — zero chrY sequences in either haplotype's
chromosome assignment. The chrY ampliconic loci Prototype 1 named (*CDY1*,
*CDY1B*, *DAZ3*, *DAZ4*, *BPY2*) plus 12 further chrY genes in the panel are
**untestable in this sample and are not reported as results**. They are excluded
by name, not silently.

Per-locus verdicts (full table in `clinical_locus_verdicts.csv`, figure 3):

| gene | a-priori risk (cal.) | maternal | paternal | verdict |
|---|---|---|---|---|
| *SMN2* | 0.921 | ambiguous s2/s1=0.91 | ambiguous 0.91 | **fails — predicted** |
| *SMN1* | 0.921 | ambiguous 0.91 | ambiguous 0.91 | **fails — predicted** |
| *CNTNAP3* | 0.921 | ambiguous 0.76 | ambiguous 0.74 | **fails — predicted** |
| *PCDH11X* | 0.921 | resolved, MAPQ 60, s2/s1=0.001 | resolved 0.001 | **resolves — prediction wrong** |
| *NCF1* | 0.809 | ambiguous 0.95 | ambiguous 0.96 | fails — predicted |
| *OPN1MW* | 0.809 | ambiguous 0.89 | ambiguous 0.99 | fails — predicted |
| *PMS2* | 0.793 | resolved 0.44 | ambiguous 0.63 | **haplotype-discordant** |
| *OPN1LW* | 0.793 | ambiguous 0.69 | ambiguous 0.69 | fails — predicted |
| *STRC* | 0.616 | low coverage (0.80) | ambiguous 0.73 | fails — predicted |
| *RHD* / *RHCE* | 0.616 / 0.595 | ambiguous 0.59 / 0.94 | ambiguous 0.59 / 0.94 | fails — predicted |
| *IKBKG* | 0.616 | ambiguous 0.53 | ambiguous 0.53 | fails — predicted |
| *NEB*, *HBA1*, *HBA2*, *CYP2D6*, *GBA1* | 0.064–0.008 | resolved | resolved | resolves — predicted |

**Family expansions** (RGPD/NBPF/GOLGA, n=57): 84.2% flagged hard under
`asm_hard`, but only 17.5% under the independent Cactus label — the largest
label disagreement anywhere in this study, and a caution against reading the
minimap2 flag as ground truth for this family.

### 4.1 Three worked examples

**A clean success — *PCDH11X* (prediction wrong, assembly right).** Prototype 1
ranked this its highest-risk named autosomal/X locus (mechanistic risk 0.756,
calibrated 0.921) on the strength of its *PCDH11Y* paralog. NA19240 is female,
so **that paralog is not present in this genome**. The single maternal alignment
record is MAPQ 60, 859,501/864,408 matching bases, divergence 0.0013, and
s2/s1 = 1013/782305 = **0.0013** — no competing placement whatsoever. The
a-priori score was computed on a reference containing chrY and could not know the
sample's karyotype. This is a concrete, general failure mode: **a-priori risk
computed from a reference is not valid for a genome with different chromosome
content**, and sex-chromosome-dependent paralog risk must be conditioned on the
sample.

**An ambiguous case — *SMN1*/*SMN2* (prediction right, and the mechanism is
visible).** The maternal *SMN1* window yields a primary at MAPQ 60 with
s1 = 35,638 and s2 = 32,590 — a chain-score ratio of **0.914**, far above the 0.5
ambiguity threshold. The secondary alignment lies on the *same contig*
(NA19240#2#CM099615.1), in reverse orientation, with 44,286 matching bases
against the primary's 47,840 — i.e. the SMN1/SMN2 inverted duplication is
present and intact in the assembly, and the aligner can very nearly place the
window in either copy. MAPQ 60 would tell a naive consumer this placement is
certain; the chain-score ratio says a competing placement scores 91% as well.
This is exactly the "genome-wide averages cannot answer *is THIS locus
reliable*" gap the programme was built around, and it is why s2/s1 rather than
MAPQ is the right per-locus signal.

**A failure — *STRC* (prediction right, different mechanism than expected).**
The maternal window does not align as one block: it fragments into ≥4 primary
alignments on contig NA19240#2#JAHEOL020000001.1 (15,670 / 12,782 / 1,605 / 721
matching bases) with divergence rising from 0.0037 to 0.0159 across them, and
total primary coverage of only **0.80** — below the 0.90 threshold, so it fires
`low_cov` rather than `ambiguous`. Notably s2/s1 = 0.003 here: no competing
placement. The *STRC*/*STRCP1* problem in this haplotype is not that the aligner
cannot choose between two copies, but that it cannot align the region
contiguously at all. The paternal haplotype fails differently (`ambiguous`,
s2/s1 = 0.73). One gene, two haplotypes, two distinct failure mechanisms — an
observation only a diploid real assembly can produce.

---

## 5. Limitations

1. **One sample, one assembler.** All outcomes come from NA19240 assembled by
   the HPRC release2 pipeline. Nothing here separates properties of this
   assembly from properties of this assembler, and n=1 individual gives no
   population variance on any reported rate.
2. **The pre-registered label is not method-independent.** `asm_hard` is
   minimap2-derived and Prototype 1's training label was minimap2-derived. This
   is precisely why `cactus_hard` was added; the gap between 0.955 and 0.882
   is the best available estimate of the shared-method inflation, but the two
   labels also differ in strictness and definition, so that gap is not a pure
   method effect.
3. **`asm_hard` is effectively a single-criterion label** (658/667 positives are
   `ambiguous`). It measures placement ambiguity, not assembly correctness — no
   independent truth set says these loci are *wrong*, only that placement is
   contested.
4. **The Prototype 2 comparison changes reference and query together**
   (CHM13→GRCh38 vs NA19240→CHM13), so the surprising non-increase in
   instability cannot be attributed to assembly quality alone. §2.1 states the
   two candidate mechanisms and the experiment that would separate them; it was
   not run.
5. **No orthogonal truth for assembly error.** hifiasm's low-quality intervals
   exist only on the older v0.14 assembly's coordinates and were not lifted or
   re-derived, so they are not used anywhere in this report. Winnowmap read
   alignments were available but read-support-based error detection was not
   performed. No claim in this report rests on either.
6. **chrY untestable** (female sample) — 17 panel genes dropped by name.
7. **The zero-risk stratum is an 11.3% sample**, so weighted metrics carry
   sampling error beyond the bootstrap CIs, which resample loci but do not
   propagate stratum-sampling uncertainty.
8. **svim-asm was not run** (deviation D1), so the caller-variance decomposition
   of Prototype 2 §3.4 is not reproduced.
9. **Thresholds are inherited, not tuned** (s2/s1 ≥ 0.5, coverage < 0.90, from
   Prototype 1). They were not fitted on this data — but neither were they
   validated on it, so class boundaries are descriptive.
10. **Consensus clustering with fixed tolerance** can merge genuinely distinct
    nearby variants in tandem repeats, inflating apparent agreement there —
    inherited from Prototype 2's protocol and retained deliberately for
    comparability.

---

## 6. What this track adds to the programme

1. The a-priori model **survives** prospective contact with a real assembly for
   **ranking** (AUC 0.88–0.96, decile OR 15–41), and its **calibration
   transfers within the minimap2 family** (ECE 0.026) but **not across
   families** (0.343). Ranking is portable; calibrated probability is not.
2. Prototype 1's headline 0.975 was inflated by shared method between predictor
   and label. The external number is **0.882 [0.812–0.959]**.
3. **Read length binds, confirmed prospectively**: the span route out-predicts
   the assignment route against real outcomes on both labels independently.
4. **A real, near-T2T assembly adds no callset instability** over identical
   reference sequence — the instability measured in Prototype 2 was a property
   of alignment representation and of GRCh38, not of assembly drafting.
5. **Contig fragmentation is not the mechanism.** 2 of 140 extractions split
   across contigs; 0 loci unplaced. Failures that occur are sequence-content and
   aligner failures.
6. **A diploid-specific error term exists and is unpredicted**: haplotype
   discordance occurs at 1.6% of loci, the a-priori score predicts it at only
   AUC 0.733, and *PMS2* and *STRC* both fail on one haplotype by a different
   mechanism than the other.
7. **A-priori risk from a reference is invalid when the sample's chromosome
   content differs from it** — demonstrated concretely by *PCDH11X*, the
   highest-risk named locus, which resolves perfectly because its risk-driving
   paralog is on a chromosome this female sample does not have.
