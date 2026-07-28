# Sequencing and basecalling: error modes and their propagation into assembly resolvability

**Track:** sequencing · **Claims:** 70 · **Verified primary sources:** 53

## Error modes

### Random versus systematic

Every quantitative result below sorts into one of two categories, and the distinction determines whether coverage
is a remedy or an irrelevance. Random error — independent per-read substitution noise — is averaged away by
consensus, so it costs coverage but not correctness. Systematic error is reproducible across reads covering the
same locus, so it survives consensus, is written into the assembly, and is then indistinguishable from biology.
The clinically damaging failures in this evidence file are almost all systematic.

The sharpest single illustration is PacBio HiFi. Read-reference discordances are 92.0% homopolymer indels versus
only 3.4% mismatches — one mismatch every 13,048 bp but one homopolymer indel every 477 bp ([Wenger 2019](https://doi.org/10.1038/s41587-019-0217-9)).
Circular consensus averages independent per-pass substitution noise to near zero, but polymerase slippage in a
homopolymer is correlated across passes of the same molecule, so it is not averaged away. HiFi's mismatch rate is
17x *lower* than Illumina NovaSeq while its indel rate is 181x *higher*: the platforms fail in orthogonal
directions, and neither alone bounds representation error.

Oxford Nanopore has the same structure with a different mechanism. ONT error is explicitly described as "mostly
systematic, making them more difficult to fix than random errors from greater coverage" ([STR review 2025](https://doi.org/10.3389/fgene.2025.1610026)). Two
concrete systematic modes are quantified. First, run-length inference: R10.4.1 achieves 85% homopolymer accuracy
against 74% for R9.4.1, but at genome-consensus level homopolymers are correctly resolved only up to about 10 bp
([Hammerhead 2024](https://doi.org/10.1101/gr.279012.124), [Sereika 2022](https://doi.org/10.1038/s41592-022-01539-7)) — a ceiling that breaks the theoretical Q50 limit in roughly 1% of
bacterial genera (18 of 1,598). Second, strand asymmetry: at error-prone C sites, forward reads map at >99.9%
accuracy while reverse reads fall below 20%, with the pattern reversing at G sites ([Hammerhead 2024](https://doi.org/10.1101/gr.279012.124)). That is
not noise; it is a deterministic function of strand and k-mer context, and it masquerades as heterozygosity unless
strand balance is explicitly tested.

Base modification is a direct cause of systematic miscall, and methylation-aware basecalling measurably fixes it:
mean cgMLST allele differences against a short-read reference fell 7.7 -> 3.9 -> 2.6 across successive Dorado models
([Kaprou 2025](https://doi.org/10.1128/jcm.01569-24)). Reliable per-motif methylation calling needs >50x and preferably 100x coverage
([Bertelsen 2025](https://doi.org/10.1186/s12864-025-11592-z)), i.e. above typical clinical WGS depth. All of this quantitative evidence is bacterial; the
equivalent human characterisation does not exist, which is a substantive gap for a clinical resolvability model.

### Accuracy distributions and their tails

HiFi at ~13.5 kb has predicted *median* Q30 (99.9%) but *mean* Q27 (99.8%), with reads retained down to Q20
([Wenger 2019](https://doi.org/10.1038/s41587-019-0217-9)). The reason is structural: consensus accuracy is a function of polymerase pass count, and
quality plateaus only at 10-14 passes ([Koren 2024](https://doi.org/10.1101/gr.279334.124)). Because passes = polymerase read length / insert
length, longer inserts necessarily get fewer passes at fixed run time — a hard length-versus-accuracy tradeoff
intrinsic to the chemistry, not a tuning choice.

ONT's distribution is set by basecaller model capacity. Median read identity is 99.26% (Q21) for simplex sup,
98.31% (Q18) for hac, 94.09% (Q12) for fast, and 99.93% (Q32) for duplex sup ([Sanderson 2024](https://doi.org/10.7554/eLife.98300)). Choosing hac
over sup costs about 3 Phred points of final assembly QV for a ~10x basecalling speedup ([hifiasm(ONT) 2025 (preprint)](https://doi.org/10.1101/2025.04.14.648685)), so a
compute budget decision propagates directly into consensus quality. Duplex is the accuracy answer but yield is the
constraint: median duplex conversion is 55% of sequenced bases, and pre-release throughput was 6 +/- 3 Gb per flow
cell at 26% +/- 18% conversion before high-yield cells stabilised at 18 +/- 5 Gb ([Koren 2024 (preprint)](https://doi.org/10.1101/2024.03.15.585294),
[Koren 2024](https://doi.org/10.1101/gr.279334.124)). Conversion efficiency is not predictable from library QC, so duplex coverage cannot be
planned per sample.

The R10 accuracy gain came at a length and throughput cost that matters for resolvability: matched runs gave median
read length 6,273 bp on R9.4 versus 2,930 bp on R10.4, and 10.5 Gb versus 5.2 Gb over 72 h, while per-read accuracy
rose from 96.8% to 98.8% ([Hall 2023](https://doi.org/10.1099/mgen.0.000910), [Hall 2024](https://doi.org/10.1099/mgen.0.001246)). Archival R9 data is therefore not simply worse
than R10 — it is longer and less accurate, which places it differently in the resolvability plane.

Revio and Vega are throughput changes, not resolvability changes. Revio is quoted at up to 480 Gb/day at 99.95%
and Vega at 99.9% with reads to 20 kb ([STR review 2025](https://doi.org/10.3389/fgene.2025.1610026) — vendor specifications, no independent per-context
breakdown was retrievable), and at matched coverage Revio and Sequel II assemblies are equivalent (contig N50 44
versus 45 Mbp, QV 57 versus 55) ([downsampling 2023](https://doi.org/10.1101/gr.278070.123)).

### Wet-lab determinants

Which loci are representable is largely decided before sequencing. Extraction method dominates species: the same
species yielded 6.9 Gb with one extraction kit and 492 Gb with another ([Sanger DToL QC 2025](https://doi.org/10.3389/fgene.2024.1505839)). HiFi yield for
non-model samples ranged 0-38 Gb per SMRT cell against a 30 Gb expectation, with a 23% coefficient of variation
for a single control, and productive-ZMW percentage is a weak predictor (a 32.77% P1 cell still produced 19.4 Gb).

Library chemistry imposes composition bias directly. The ONT rapid (transposase) kit's enzyme-DNA interaction
frequency peaks at 30-40% GC and drops in high-GC windows, correlating with realised coverage at R=0.82 versus
R=0.5 for ligation ([ONT kit bias 2025](https://doi.org/10.1186/s12864-025-11649-z)). Kit choice also sets read length: ligation N50 7,470 +/- 755 bp versus
rapid 4,857 +/- 112 bp, with read N50 correlating with contig N50 at R=0.85 (rapid) and anti-correlating with
contig count at R=-0.84. PCR-based prep is worse still — average assembly N50 collapsed to 50,936 bp against
3,902,603 bp for native barcoding, with read GC shifted from 58% toward the native 68% ([Kaprou 2025](https://doi.org/10.1128/jcm.01569-24)).

Ultra-long protocols trade throughput and input for length in a non-monotone way. UL needs roughly 40x more input
DNA (tens of micrograms) than standard ONT, maximum yield occurs only in a narrow N50 window of 90-110 kb, and at
400 b/s any molecule longer than ~240 kb risks blocking a pore ([FindingNemo 2025](https://doi.org/10.1101/gr.279943.124), [hifiasm(ONT) 2025 (preprint)](https://doi.org/10.1101/2025.04.14.648685)). Longer is
not simply better.

### Chimeras, foldbacks and adapter contamination

The artifact classes matter not because of their read-level prevalence but because of where they concentrate.
Foldback reads are at most 0.61% of all ONT gDNA reads yet ~18% of the split reads SV callers actually use, with
chimeras a further ~70%; PacBio HiFi shows virtually none ([Breakinator 2026](https://doi.org/10.1186/s12864-025-12492-y)). Adapter-based filtering cannot
catch them, since fewer than half of artifactual reads have more than 11 bp of unmapped sequence at the junction.
Even HiFi carries a ~0.5% chimera floor ([Wenger 2019](https://doi.org/10.1038/s41587-019-0217-9)), which at 30x coverage means many loci are covered by
at least one structurally misleading read.

Contamination has already propagated into public reference data. The PacBio blunt adapter appears in 53 of 55
public CCS datasets ([Sim 2022](https://doi.org/10.1186/s12864-022-08375-1)), and 5,782 GenBank accessions carry 13,734 distinct adapter/barcode
combinations, 77.6% of them complete chromosomes ([GenBank ONT screen 2026](https://doi.org/10.1186/s12864-026-12805-9)). Multiplexed ONT runs show the expected
single-barcode pattern in only 83.0% of reads (50.5% for native barcoding), with cross-sample bleeding at
0.056-1.5%; among reads >1000 bp used for assembly, 64,157 Dorado-trimmed reads carried residual contamination
versus 3 with a purpose-built trimmer ([Barbell 2026](https://doi.org/10.1093/bioinformatics/btag349)). This is a one-way path from read artifact to
representation error, and it is not retroactively cleaned.

## Propagation to resolvability

### Read properties and repeat resolution

**There is an informational floor.** The critical read length is L_crit = max{longest interleaved repeat, longest
triple repeat} + 1; below it, reconstruction is impossible at any coverage ([Bresler 2013](https://doi.org/10.1186/1471-2105-14-S5-S18)). The framework
supplies the pieces a predictive model needs — unbridged probability p(l) = exp(-N(L-l+1)/G), read-count bound
N >= G ln(1/2e)/(L - l_interleaved - 1), normalised coverage c = 1/(1 - max{l_triple+1, l_interleaved}/L) — but
its numbers are haploid and idealised (minimum read lengths 500-3000 bp; for chromosome 19 the lower-bound
asymptote L_crit is 2,248 bp while the longest repeat, which sets the greedy algorithm's requirement, is 4,092 bp),
and it has never been evaluated on human diploid loci with real coverage non-uniformity.

**The two modalities fail on orthogonal properties.** Long-accurate reads (>10 kb, >99.9%) resolve diverged
repeats via variants but cannot span exact ones; ultra-long reads (>100 kb, >90-95%) span by length but cannot
distinguish near-identical copies ([Rautiainen 2023](https://doi.org/10.1038/s41587-023-01662-6), [Verkko2 2025](https://doi.org/10.1101/gr.280383.124)). This is why neither alone reaches T2T
and why the recommended recipe is both plus long-range data.

**The identity ceiling has moved, but the genome has a lot of sequence above it.** Assemblers historically
resolved repeats down to 2% divergence; HiCanu reaches 99.99% identity — yet ~208 Mbp of the human genome sits in
repeats >20 kbp at >98% identity ([Nurk 2020](https://doi.org/10.1101/gr.263566.120)). Segmental duplications account for ~68% of misassemblies
and contig breaks, with 49% of contig ends mapping to SDs.

**Resolution failure is graded, and length and identity both drive it.** Across HPRC assemblies, 98.8% of all
repeats and 97.7% of SDs assembled correctly but only 95.4% of alpha satellites and 91.5% of HSat2/3 arrays; the
misassembled SDs were 3.0x longer (288 kb versus 96.3 kb) and 1.8% more identical (98.9 versus 97.1) than the
correctly assembled ones ([Liao 2023](https://doi.org/10.1038/s41586-023-05896-x)). That two-group contrast is the closest thing in the literature to
a per-locus resolvability model, and it is not a probability surface.

**Coverage is a remedy for some failures and not others.** Raising HiFi coverage from ~30x to 50x is predicted to
eliminate about two-thirds of gaps caused by GA/TC dinucleotide tracts (29.36-fold enriched for gaps) — but when
the same tracts sit inside segmental duplications, added coverage fails to reduce, or worsens, gap counts
([Porubsky 2023](https://doi.org/10.1101/gr.277334.122)). A sampling deficit is cured by sampling; an information deficit is not, and more reads of
the same ambiguous type can strengthen a wrong consensus. This distinction is the single most important input to
an a-priori resolvability model, and it rests on one published analysis.

**Contiguity saturates in coverage; phasing accuracy saturates much earlier.** Assembly contiguity plateaus above
~35x HiFi/Duplex and ~30x ultra-long, and 10x UL on top of 35x plateaued HiFi beats 45x HiFi alone; the
recommended minimum is >=20x HiFi/Duplex plus 15-20x UL per haplotype plus 10x long-range ([Rhie-style data-requirements 2024](https://doi.org/10.1186/s13059-024-03452-y)).
Duplex-only NG50 saturates at 50x, while UL coverage keeps paying (T2T count rises 30x -> 70x)
([Koren 2024](https://doi.org/10.1101/gr.279334.124)). Phasing accuracy, by contrast, is near-optimal at ~20x, with further depth buying phase-set
length rather than fewer switches ([phasing determinants 2026 (preprint)](https://doi.org/10.64898/2026.05.04.722832)). Variant calling saturates earlier still: HiFi SNV
precision/recall plateau at ~10x, HiFi indel F1 at ~12x (0.65) versus ONT at ~20x (0.56) ([downsampling 2023](https://doi.org/10.1101/gr.278070.123)).

**Read length converts into phase contiguity super-linearly.** Phase-set NG50 rose from ~600 kb at read N50 ~22 kb
to 29-50 Mb at read N50 ~85 kb ([phasing determinants 2026 (preprint)](https://doi.org/10.64898/2026.05.04.722832)) — a ~50-80x gain from a ~4x length gain, because blocks chain
rather than terminate once reads exceed typical inter-variant spacing.

**Heterozygosity is the limiting signal for phasing.** Human heterozygous sites occur at <0.1%, below the per-base
error rate of uncorrected long reads (5-15%), which is why noisy reads give 1.2 Mb trio-binned contigs against
17 Mb for HiFi ([Cheng 2021](https://doi.org/10.1038/s41592-020-01056-5)). Switch error therefore concentrates where informative variants are sparse:
over 75% of switch errors in 1-Mbp phased segments fall in centromeric satellite, and trio-free phasing
concordance drops from 98% (metacentric) to 94% (acrocentric) ([Porubsky 2023](https://doi.org/10.1101/gr.277334.122)). Read-level correction is what
lets ONT simplex enter this regime — and correction coverage matters independently of assembly coverage (T2T
contigs 15 -> 21 -> 28 at 45x -> 63x -> 71x correction coverage) — but even corrected reads retain 4.7x elevated
error in satellite and SD regions (11.8 versus 2.5 errors per 10 kb) ([Stanojevic 2026](https://doi.org/10.1038/s41586-026-10563-y)).

### Two counterintuitive findings

**The reference, not the platform, dominates phasing error.** Aligning to T2T rather than GRCh38 cut mean phasing
error from 1.1-1.3% to <=0.37% in non-difficult regions and reduced the count of OMIM genes with >1% error from
311-334 to 56-181 in HG002 ([phasing determinants 2026 (preprint)](https://doi.org/10.64898/2026.05.04.722832)). Because the cause is the reference, the artifact is shared across
every sample aligned to it and therefore survives cohort-level filtering: a false positive present in every sample
looks like a common variant. The same mechanism explains why T2T-CHM13 cut homozygous SV calls from 5,147 to 2,260
across 17 individuals and medically relevant gene false positives 12-fold ([Aganezov 2022](https://doi.org/10.1126/science.abl3533)).

**Assembly-based phasing is worse at long range than read-based phasing.** Assembly-based error exceeded 30% at
extended variant distances (reaching 100% beyond 50 kb at one locus) where alignment-based phasing on T2T stayed
under 1%, with assembly showing 3-6-fold higher mean gene-level error in OMIM genes ([phasing determinants 2026 (preprint)](https://doi.org/10.64898/2026.05.04.722832), preprint).
An assembly commits to one contiguous path, so a single mis-traversal flips phase for everything downstream. This
contradicts the widespread treatment of haplotype-resolved assemblies as the phasing gold standard and needs
independent replication.

## Detection and calibration

### Available signals

Read-depth-based assembly QC works, and improved measurably between HPRC releases (HiFi average unreliability
0.94% -> 0.38%, false-duplication unreliability 0.62% -> 0.22%, concentrated in SDs above ~99% identity)
([HMM-Flagger 2026 (preprint)](https://doi.org/10.64898/2026.02.27.708355)). But its sensitivity profile is inverted relative to clinical need: HMM-Flagger recall is
96.58% at 320 kb misassemblies and 72.92% at 40 kb — the size class most likely to fall inside a single gene is the
least detectable. Reference-free k-mer QC avoids inheriting the reference's own errors (mapping-based QV estimation
excluded 212.2 Mbp of one assembly for coverage reasons; Merqury found 10.8 million artificially duplicated k-mers
in a Canu assembly) ([Rhie 2020](https://doi.org/10.1186/s13059-020-02134-9)), but reports a genome average that does not localise error. Collapse
detection depends on excess heterozygosity and is structurally blind in homozygous and consanguineous samples
([Cheng 2021](https://doi.org/10.1038/s41592-020-01056-5)). And switch error is threshold-dependent and tradeable against block length — 100 kbp at 3.4%
versus 33 kbp at 0.47% for the same assembly ([Rhie 2020](https://doi.org/10.1186/s13059-020-02134-9)) — so quoted switch rates are not comparable
across studies.

Of 70 claims, 3 record a genuinely calibrated signal,
36 partial, and
27 none. The calibrated cases are instructive: the
informational feasibility bound ([Bresler 2013](https://doi.org/10.1186/1471-2105-14-S5-S18)), the heterozygosity-to-error-rate ratio ([Cheng 2021](https://doi.org/10.1038/s41592-020-01056-5)),
and multi-aligner support count, whose SV validation rate rises monotonically from 15.21% (one of four mappers) to
87.13% (all four) ([SV mapper bias 2021](https://doi.org/10.1186/s13059-021-02558-x)).

### Clinical consequence

13.8% (17,561) of pathogenic variants submitted by one clinical laboratory were hard for short reads, and masking
falsely duplicated reference sequence raised short-read sensitivity in affected genes from 8% to 100%
([Wagner 2022](https://doi.org/10.1038/s41587-021-01158-1)). Only 273 of 395 candidate medically relevant genes met the resolution standard for
benchmarking, and over 100 genes beyond that set remain unassembled even with hifiasm plus HiFi
([hifiasm(ONT) 2025 (preprint)](https://doi.org/10.1101/2025.04.14.648685)). Recall for indels >15 bp falls from 99.5% to 84.9% moving from the easy benchmark to
challenging medically relevant genes, and homopolymers >20 bp dominate both false positives and false negatives
([Wagner 2022](https://doi.org/10.1038/s41587-021-01158-1)). ONT indel F1 collapses from 0.97 to 0.54 in tandem repeat and homopolymer regions
([Shafin 2021](https://doi.org/10.1038/s41592-021-01299-w)). Long reads dominate short reads for SV (deletion F1 85.0-93.5% versus 55.9-60.9%; insertion
F1 80.8-90.2% versus 25.9-32.1%) and saturate at ~30x versus >70x ([platform benchmark 2026](https://doi.org/10.1186/s13059-026-04048-4)), and long-read phasing lets
96% of de novo mutations be assigned to a haplotype block versus 46% with short reads ([Noyes 2023](https://doi.org/10.1186/s13073-023-01183-6)) — but
DNM detection has a hard coverage floor, losing 8 of 75 validated DNMs at 20x and 37 of 75 at 10x.

### Inputs for a resolvability model

Available as usable numbers: coverage plateaus per data type (35x HiFi, 30x UL, 20x for phasing, 10x Hi-C);
read-length class definitions (>10 kb at >99.9%; >100 kb at >90-95%); identity ceilings (2% divergence historically,
99.99% for HiCanu); the length/identity contrast for misassembled versus correct SDs (288 kb / 98.9 versus
96.3 kb / 97.1); the coverage-remediable versus information-limited gap distinction; and the informational bound
L_crit.

Not available: any fitted functional form. There is no published NG50 = f(read N50, UL fraction), no
switch-error = f(heterozygosity, read length), and no calibrated resolvability surface over (repeat length, repeat
identity). Those must be fitted from raw HPRC, HERRO and Verkko2 data rather than lifted from the literature.
