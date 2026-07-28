# Assembly support signals, error detection, and standards

**Track:** `assembly_qc` — evidence file companion. 45 claims, 35 distinct primary sources, all retrieved in-session.

## The central finding

Every routinely used assembly-support signal is an uncalibrated heuristic. Across the twenty-one tools
catalogued here, exactly two calibrated probabilities appear anywhere in the stack, and both are borrowed:
DeepVariant's genotype quality, which the T2T project used at GQ >= 25-30 thresholds *because* its calibration
curve is published ([Nat Methods 2022](https://doi.org/10.1038/s41592-022-01440-3)), and GIAB's Active
Evaluation posterior, which accepts a benchmark only when manual curation shows it correct for more than 50% of
discrepancies with 95% confidence — observed lower bound 0.55 on the T2T-based HG002 X/Y benchmark
([Nat Commun 2025](https://doi.org/10.1038/s41467-024-55710-z)). Everything else — Merqury's QV, Flagger's
mixture components, NucFreq's mean-plus-three-sigma threshold, CRAQ's AQI, Inspector's binomial p-values,
GAVISUNK's validated/unvalidated BED, asmgene's duplicate counts, BUSCO percentages, the VGP's
`6.7.P5.Q40.C90` notation — is a flag, a count, or a score that was never fitted against observed error
frequency. No tool surveyed publishes a reliability diagram. This is the gap the programme's per-locus
resolvability model has to fill.

The practical consequence is visible in how consortia actually behave. HPRC release 1 ran six tools and
reconciled the outliers by hand ([Nature 2023](https://doi.org/10.1038/s41586-023-05896-x)). HGSVC3 replaced calibration with a vote —
a base counts as reliable if at least two of Flagger, Merqury, NucFreq and Inspector agree, yielding a median
99.6% of phased sequence called correct across 130 haplotypes ([Nature 2025](https://doi.org/10.1038/s41586-025-09140-6)). Q100 replaced it
with sampled human curation: a correction set was applied only if more than half of a randomly curated subset
validated ([bioRxiv 2025](https://doi.org/10.1101/2025.09.21.677443)). These are three different admissions that no per-call reliability
estimate exists.

## What the reference-free signals actually are

Only five families of per-base support signal exist before any reference alignment is attempted, and the
distinction matters because the programme wants a-priori confidence rather than post-hoc reference-derived
confidence.

**k-mer multiplicity** is the only genuinely alignment-free family. Merqury treats assembly k-mers absent from
the read set as consensus errors and converts the ratio to a Phred-scaled QV, at roughly one twenty-third the
compute of the mapping-based equivalent (14.9 versus 338.3 CPU h on NA12878) ([Genome Biol 2020](https://doi.org/10.1186/s13059-020-02134-9)).
Its blind spot is precise and consequential: an error inside a k-mer that is non-unique genome-wide still matches
a read k-mer, so it is invisible. Within GIAB high-confidence regions the unpolished HG005 assembly scores
QV 66.97 (0.811 errors/Mb) by Illumina 31-mers while alignment-based assessment of the same assembly finds
8.14 errors/Mb — a factor of ten — and in 35% of manually examined cases the QV flagged neither the pre- nor the
post-polishing sequence ([Genome Res 2025](https://doi.org/10.1101/gr.280149.124)). Shorter *k* and hybrid Illumina+HiFi databases make
this worse, not better (0.201 errors/Mb). The bias also reverses direction depending on regime: at moderate
accuracy mapping-based QV *over*-estimates accuracy because unmappable regions drop out of the denominator
(NA12878: 2.1 Mb of errors, QV 34.1, versus Q31 by k-mer), while at very high accuracy k-mer QV
*under*-estimates error. Q100 saw the saturation directly — QV rose Q63.1 to Q68.9 from v0.7 to v1.1, but
correction sets that restored heterozygous variants or edited long homopolymers and tandem repeats produced no
measurable QV gain at all ([bioRxiv 2025](https://doi.org/10.1101/2025.09.21.677443)).

Single-platform k-mer databases add their own bias. CHM13v0.9 scored Q66.09 by Illumina, Q69.68 by HiFi and
Q70.22 by a hybrid database, because each chemistry drops k-mers in its own sequence contexts
([Nat Methods 2022](https://doi.org/10.1038/s41592-022-01440-3)). That paper also quantifies the
chemistry-specific dropout that any depth-based support model has to discount: 218 residual low-coverage loci
in finished CHM13v1.1 under HiFi, 81.2% of them associated with GA-rich sequence, versus one under ONT.

**Self-alignment read depth** is the Flagger family. Flagger fits a Gaussian mixture to read-to-diploid-assembly
coverage in 5 Mb windows and labels blocks erroneous, falsely duplicated, reliable-haploid, collapsed or unknown,
flagging 0.88% (26.4 Mb) of each HPRC release 1 assembly with unreliable-block N50 of only 54.6 kb
([Nature 2023](https://doi.org/10.1038/s41586-023-05896-x)). Two limitations are stated in the source itself: the falsely-duplicated component
is a mixture of true duplications and coverage-biased blocks, and short contigs are too noisy to fit. HMM-Flagger
replaces the independent windows with an HMM plus a Gaussian autoregressive process — because reads span adjacent
windows, their coverages are not independent — reaching ~16 kb resolution and F1 78.4% on HiFi against 58.9% for
Flagger v0.4.0 and 57.5% for NucFlag v0.3.6, with recall 82.8% (HiFi), 72.3% (ONT-R10) and 69.3% (ONT-R9)
([bioRxiv 2026](https://doi.org/10.64898/2026.02.27.708355)). It is notably robust to depth (F1 78.4% -> 75.1% from 40x to 20x) and
notably weaker on ONT (F1 60.4% on R10). Applied across releases it gives the best current estimate of the
residual unsupported fraction of a production human assembly: mean unreliability fell 0.94% (release 1, 47
assemblies, hifiasm v0.14.1) to 0.38% (release 2, 231 assemblies, hifiasm v0.19.7-v0.19.9), with false
duplications improving most, 0.62% to 0.22%.

**Second-allele frequency** is the NucFreq family: a collapsed duplication makes paralogous sequence variants
look like heterozygous alleles, so the frequency of the second-most-common base in self-aligned reads flags the
collapse. The original criteria are explicitly hand-set — coverage above mean plus three standard deviations, at
least 15 kb of consecutive elevation, below 80% RepeatMasker content — and identified 283 collapsed regions
averaging 43 kb in CHM1, of which 93% were annotated segmental duplications
([Nat Methods 2018](https://doi.org/10.1038/s41592-018-0236-3)). This signal contributes the single
largest slice of residual uncertainty in the finished HG002 genome: 237 regions totalling 4.9 Mb flagged for
excess secondary alleles in both PacBio and ONT alignments ([bioRxiv 2025](https://doi.org/10.1101/2025.09.21.677443)). The least calibrated
signal in the set is doing the most work.

**Orthogonal-platform unique-k-mer spacing** is GAVISUNK, and it is the only tool surveyed that bounds its own
false-discovery behaviour against a chance expectation. Requiring ONT reads to reproduce assembly-implied
inter-SUNK distances within +/-2%, it leaves 1.0% of CHM13 unsupported (103 gaps, 31.7 Mb) against 24.9 Mb
(92 gaps) expected by chance from the empirical ONT read-length distribution
([Bioinformatics 2023](https://doi.org/10.1093/bioinformatics/btac714)). Seventy-three of those 103 gaps fall in the 1q/9q/16q heterochromatic
regions. The structural limitation is that loci too identical to carry sufficient SUNK density are unvalidatable
by construction — a category distinct from "low support" that no current model represents.

**Self-consistency variant calling** is the most sensitive per-base detector and the only one carrying imported
calibration. DeepPolisher with PHARAOH-corrected alignments cut HG002 assembly errors from 20,274 to 11,750
(42%, 8.14 to 4.72 errors/Mb), against 13,724 for DeepVariant, with a mean QV gain of 3.95 (60% error reduction)
across eight HPRC samples ([Genome Res 2025](https://doi.org/10.1101/gr.280149.124)). Unpolished assemblies carried a mean of 106
frameshifted and 46 stop-codon-disrupted genes per haplotype. Polishing is not free: NextPolish2 achieved the
highest QV gain while inducing the most new error k-mers and raising switch and Hamming error by 0.03% and 0.06%.

Everything else in routine use needs a reference or a gene set. QUAST-LG's mis-assembly calls are unusable as
ground truth for a divergent sample — 18% of its haploid and 36% of its diploid calls were real structural
variants, not errors ([Genome Biol 2021](https://doi.org/10.1186/s13059-021-02527-4)). asmgene
"does not distinguish between true duplicates and errors", in the HPRC's own words, though it did catch the
~55 Mb, ~14 Mb and ~70 Mb false duplications in HG01358, HG01123 and HG002 ([Nature 2023](https://doi.org/10.1038/s41586-023-05896-x)).
BUSCO's ceiling is set by its aligner rather than the assembly: 95.7% completeness for T2T-CHM13 against 99.5%
from that assembly's own annotated proteins ([Bioinformatics 2023](https://doi.org/10.1093/bioinformatics/btad595)).

One dependency deserves emphasis because it sits upstream of every coverage-based signal. Reads from homozygous
tracts longer than the read length cannot be assigned to the correct haplotype by an aligner, and Secphase
re-assigns them using a marker-consistency score before Flagger runs; PHARAOH extends this by using ONT
ultra-long reads to phase HiFi reads across homozygous blocks longer than 20 kb
([Nature 2023](https://doi.org/10.1038/s41586-023-05896-x); [Genome Res 2025](https://doi.org/10.1101/gr.280149.124)). Any residual mis-assignment propagates into
every downstream depth-based flag, and the consistency score itself is an uncalibrated sum of base qualities.

## What is a-priori predictable

The strongest published evidence that per-locus resolvability is modellable comes from two places. First,
failure is concentrated in segmental duplications and satellites in a way that correlates with measurable
sequence properties: in HPRC release 1 the median segmental duplication overlapping erroneous sequence was 3.0
times longer (288 kb versus 96.3 kb) and 1.8 percentage points more identical (98.9% versus 97.1%) than
correctly assembled ones, and 94.62% of falsely duplicated regions overlapped satellites or SDs. Correctly
assembled fractions by class were 95.4% alpha satellite, 91.5% HSat2/3, 97.7% SDs, 94.3% VNTRs, 94.2% STRs
([Nature 2023](https://doi.org/10.1038/s41586-023-05896-x)). Second, contiguity itself is predictable: across VGP assemblies contig NG50
decreased exponentially with repeat content ([Nature 2021](https://doi.org/10.1038/s41586-021-03451-0)). Both are reported as empirical trends,
not fitted models, and neither yields a probability.

A caveat for the resolvability model: the failure mode depends on the pipeline, not only the locus. Across 11
HiFi assemblers, hifiasm reached 36.4 Mb contig N50 against HiCanu 4.5 Mb, LJA 299 kb and Verkko 190.5 kb on
the same data, and Verkko scored worse than HiCanu on QV despite shared code
([Genome Res 2024](https://doi.org/10.1101/gr.278232.123)). For ONT, hifiasm with ultra-long reads
produced the fewest mis-assemblies above 50 bp while Verkko+HERRO gave slightly higher QV, and HAC rather than
SUP basecalls cost about three Phred points ([Nature 2026](https://doi.org/10.1038/s41586-026-10105-6)).
A locus collapsed by one assembler can be falsely duplicated by another.

## What standards bodies actually require

**VGP** is the only body with an explicit accept/reject notation: `x.y.Pz.Qv.Cn` for log10 contig NG50, log10
scaffold NG50, log10 phase-block NG50, base QV and percent assigned to chromosomes, with a minimum standard of
`6.7.P5.Q40.C90` — 1 Mb contig NG50, 10 Mb scaffold NG50, 90% chromosome-assigned and structurally validated by
at least two independent lines of evidence, Q40 base quality ([Nature 2021](https://doi.org/10.1038/s41586-021-03451-0)). Q40 is not a
convention; it is described as the inflection point at which genes go from usually containing an error to
usually not, and at these metrics fewer than 3% of genes carried frame-shift base errors. VGP curation also
established the two mechanistically distinct false-duplication classes — heterotype, where divergent haplotype
contigs both enter the primary assembly, and homotype, near contig boundaries and in under-collapsed sequence —
and quantified their scale: 98.3% of curated bases reliable with block NG50 2.3-40.2 Mb, collapsed repeat bases
0.7-31.4 Mb per Gb, false duplication below 4.9%, and a trio assembly showing 7-8-fold fewer false duplications
than the non-trio assembly of the same individual. Notably, none of the 14 proposed metrics is per-locus.

**HPRC release 1** documents a pipeline rather than a threshold: QUAST-LG for contiguity, yak (k=31) and
meryl/Merqury for QV and trio phasing, pstools for Hi-C switch error, asmgene on Ensembl v99 cDNA, and Flagger
v0.1 on Secphase-cleaned alignments, over 39.7x mean HiFi depth (read N50 19.6 kb) and ~60x ONT (N50 ~44 kb),
achieving mean QV 53.57, switch error 0.67%, Hamming 0.79% and contig NG50 40 Mb against GRCh38's 56 Mb
([Nature 2023](https://doi.org/10.1038/s41586-023-05896-x)). The only hard pass/fail rule in the paper is upstream of assembly — a cell line
failed if two or more cells carried the same chromosomal abnormality. An assembly violating no explicit numeric
rule could still ship; the three false-duplication outliers were caught by asmgene and fixed by hand.

**Q100 / GIAB** is the most complete published inventory of what is checked. T2T-HG002 v1.1 is free of
detectable errors over 99.35% of its 6.0 Gb, with 3,172 low-confidence regions spanning 38.8 Mb (0.65%) — of
which rDNA accounts for 31.1 Mb across nine gaps plus 2.4 Mb of flanking sequence, leaving 5.3 Mb (0.09%)
distributed as 293 regions (183.1 kb) with k-mers absent from HiFi Revio SPRQ and Element UltraQ reads, 794
possible haplotype switches (31.6 kb) from parental Illumina 31-mers, 237 regions (4.9 Mb) from NucFreq secondary
alleles, 1,893 regions (486.6 kb) from DeepTrio on Element reads, 410 (82.9 kb) from DeepPolisher/DeepVariant,
19 (3.8 kb) from Sniffles, 20 (4.5 kb) from GitHub submissions and 3 (44.7 kb) from T2T-Polish
([bioRxiv 2025](https://doi.org/10.1101/2025.09.21.677443)). These regions are excluded rather than corrected, which is the correct choice and
also an admission that the detectors carry no per-call reliability. The coverage argument for reference-free
benchmarking is stark: excluding rDNA, 99.9% of the diploid genome is covered by Q100 genome-benchmark regions
against 85.2% for the reference-projected GIAB v4.2.1, and of 66,544 errors found in the HPRCv1 assembly only
30,505 fell inside v4.2.1's high-confidence regions.

GIAB's CMRG benchmark encodes what is effectively a per-locus support rule, and it is worth quoting because the
programme may want to generalise it: to be included, the entire gene plus 20 kb flanks (the longest assembly read
length) and any overlapping segmental duplication had to have exactly one fully aligned contig from each
haplotype with no breaks, on both GRCh37 and GRCh38. Of 4,697 autosomal medically relevant genes, 395 were
covered 90% or less by v4.2.1; 273 passed the rule and 122 still fail it ([Nat Biotechnol 2022](https://doi.org/10.1038/s41587-021-01158-1)).
Recall of HiFi-DeepVariant for indels above 15 bp drops 17.2 points, from 99.5% on v4.2.1 to 84.9% on CMRG. The
rule is binary and requires a reference alignment, so it cannot be evaluated a priori.

**Clinically**, there is no standard at all. The AMP/CAP/AMIA consensus provides 17 recommendations for
validating clinical NGS bioinformatics pipelines, framed entirely around read alignment and variant calling
([J Mol Diagn 2017](https://doi.org/10.1016/j.jmoldx.2017.11.003)). No ClinGen, ACMG or CAP document specific to accepting a de novo assembly for
diagnostic use surfaced in this search. The accept/reject thresholds actually in use are research-consortium
conventions.

## Why this matters clinically

The loci that defeat assembly are the loci that matter. 13.8% (17,561) of pathogenic variants identified by one
high-throughput clinical laboratory were hard to detect with short reads ([Nat Biotechnol 2022](https://doi.org/10.1038/s41587-021-01158-1)). In a
370-gene CMRG survey, more than 96% of zero-coverage windows in GRCh38 sat in segmental duplications (39.24%) or
residual gaps (57.03%), and 76% of CMRGs in GRCh38 showed copy-number variation signal
([Mol Genet Genomics 2024](https://doi.org/10.1007/s00438-024-02158-x)). The failure mode is representational as
much as detectional: T2T-CHM13 work found 12 regions covering 1.2 Mb and 74 genes falsely duplicated in GRCh38
and absent from CHM13 and 268 SGDP genomes, and masking them raised Illumina-bwamem-GATK sensitivity in the
affected medically relevant genes from 8% to 100% without collateral damage
([Science 2022](https://doi.org/10.1126/science.abl3533)). The same paper shows the mirror-image signal available reference-free:
clusters of apparently heterozygous calls in the homozygous CHM13 delineated 908 problematic regions (20.8 Mb),
significantly enriched for gnomAD excess-heterozygosity variants (empirical p = 1e-4), accounting for 23.6% of
all CHM13 heterozygous calls.

One further coupling constrains the alignment-sensitivity experiment planned downstream. In HGSVC3, SVIM-asm run
with PAV's alignment parameters became statistically indistinguishable from PAV (99.70% versus 99.66% call
support), meaning alignment parameterisation rather than caller identity drives much of the callset
([Nature 2025](https://doi.org/10.1038/s41586-025-09140-6)). Assembly support and alignment configuration cannot be assessed independently.
