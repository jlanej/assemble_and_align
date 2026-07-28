# Assembly, phasing, scaffolding and polishing: documented failure modes

The load-bearing finding of this track is that current assembly QC cannot tell you which of two
failure classes you are looking at. One class announces itself: a tangled graph, a coverage spike,
a contig break inside a segmental duplication. The other class produces a contiguous, high-QV,
internally consistent contig that is wrong — a pseudohaplotype that switched parents in the middle
of a homozygous tract, an rDNA array whose base sequence is right and whose order was imposed by
the assembler, a scaffold whose orientation was decided by a coin flip between two nearly equal
Hi-C link weights. Every metric in routine use (QV, phase-block N50, contig NG50, flagged fraction)
is silent or actively flattering on the second class. That asymmetry, not the raw error rate, is
what a per-locus confidence framework has to solve.

## Assembly stage

### Graph models and documented failure points

The four production assemblers differ in graph model, and the difference determines which errors
they make rather than whether they make errors. hifiasm builds a phased string graph from
error-corrected HiFi reads and deliberately retains heterozygous bubbles instead of popping them,
using unitig coverage (roughly 1x for heterozygous, 2x for homozygous unitigs) to decide which
nodes can carry a phase label at all ([Cheng 2021](https://doi.org/10.1038/s41592-020-01056-5); [Cheng 2022](https://doi.org/10.1038/s41587-022-01261-x)). Verkko takes the
opposite route: a multiplex de Bruijn graph over homopolymer- and microsatellite-compressed HiFi
reads, through which ONT ultra-long reads are threaded. Compression is what makes the graph
tractable — on CHM13 it reduced node count 10-fold (19,981 vs 206,180) and raised node N50 20-fold
(591,485 bp vs 28,081 bp), because most branching in the uncompressed graph reflects tandem-repeat
length noise rather than genuine sequence difference ([Rautiainen 2023](https://doi.org/10.1038/s41587-023-01662-6)). Flye builds an A-Bruijn
repeat graph and resolves unbridged repeats from small divergence between copies, with a hard floor
of 0.1% divergence and at least 10x coverage per copy; repeats longer than 10 kb that no read
bridges frequently stay unresolved ([Kolmogorov 2019](https://doi.org/10.1038/s41587-019-0072-8)). HiCanu keeps only overlaps at or above
99.97% identity, which lets it resolve repeats up to 99.99% identical and collapses everything
above that ([Nurk 2020](https://doi.org/10.1101/gr.263566.120)).

The ultra-long-read contribution is not incremental. No HiFi-only assembly recovered more than 40%
of CHM13 chromosome X in a single contig and at least seven contigs were needed for >99% coverage,
whereas a single Verkko unitig held >99.98% of the chromosome, missing only the terminal ~50 kb
([Rautiainen 2023](https://doi.org/10.1038/s41587-023-01662-6)). The corollary is that contiguity is set by read length relative to the local
scale of homozygosity and repeat structure, not by base accuracy — which is why the same
improvement shows up simultaneously in phasing. Verkko2 reassembling 17 HPRC year-1 samples with
ultra-long data reached a median of 39 telomere-to-telomere scaffolds, median hamming and switch
error below 0.6% and median QV 54.94, against 2 T2T scaffolds and 0.7%/0.6% error for the
published HPRCv1 assemblies of the same samples ([Antipov 2025](https://doi.org/10.1101/gr.280383.124)).

Two failure modes here are worth naming as mechanisms rather than as tool bugs. First,
contained-read deletion, a standard string-graph simplification, preferentially destroys graph
connectivity in *low-heterozygosity* regions, because a long read from one haplotype can contain
every read covering the homologous interval on the other, so all support for that interval is
discarded and the graph acquires a gap indistinguishable from a genuine coverage gap
([Kamath 2024](https://doi.org/10.1101/gr.279311.124)). Second, hifiasm (UL)'s aggressive graph cleaning is safe only because
ultra-long reads span the ambiguous regions; where that evidence is thin or wrong, the same
cleaning removes true alternative paths and yields a clean linear contig ([Cheng 2024](https://doi.org/10.1038/s41592-024-02269-8)).

### Low heterozygosity: the clean-but-wrong core

Every phasing method fails in the same intervals, for method-specific reasons, and none of them
leaves a mark on the assembly. Long reads cannot phase across homozygous tracts longer than the
read length, so HiFi-only assemblers emit pseudohaplotypes that switch parents; hifiasm dual
assemblies match Hi-C assemblies on switch error but have higher hamming error precisely because
low-heterozygosity regions cannot be phased with long reads alone ([Nurk 2020](https://doi.org/10.1101/gr.263566.120);
[Cheng 2022](https://doi.org/10.1038/s41587-022-01261-x)). Trio binning fails in the same places because HiFi reads in long homozygous
regions carry no parent-specific 31-mers and are left unlabelled ([Jarvis 2022](https://doi.org/10.1038/s41586-022-05325-5)). Graph-based
phasing shifts the problem into graph topology: Verkko's Rukki identifies homozygous nodes by
coverage because minor graph flaws let them carry stray parental markers and be mislabelled
([Rautiainen 2023](https://doi.org/10.1038/s41587-023-01662-6)). Strand-seq and Hi-C avoid the marker problem but produce haplotypes whose
parent of origin is unknown ([Henglin 2024](https://doi.org/10.1186/s13059-024-03409-1)).

The empirical signature of this failure is hamming error much larger than switch error — a
chromosome-scale mixing rather than local phase breaks. It shows up in production numbers: HPRC
year-1 release-1 assemblies averaged 0.67% switch and 0.79% hamming error ([Liao 2023](https://doi.org/10.1038/s41586-023-05896-x)), while
trio HiFi/CLR assemblies in the HG002 bakeoff reached 0.01-0.02% switch error against 0.20-7.3%
for non-trio approaches ([Jarvis 2022](https://doi.org/10.1038/s41586-022-05325-5)). Hi-C phasing sits in between and degrades in a
characteristic direction: Verkko Hi-C assemblies had hamming error 1.5-fold and 5-fold higher than
other Verkko assemblies of HG00733 and NA24385, whereas Graphasing and trio phasing held NA24385
below 0.09% switch and 0.07% hamming ([Henglin 2024](https://doi.org/10.1186/s13059-024-03409-1)). Strand-seq reaches trio-comparable
accuracy without parents: median switch error 0.12% across 70 haplotypes, and 0.18% switch /
0.21% hamming against trio data, implying 99.86% of 1-Mbp segments correctly phased
telomere-to-telomere ([Ebert 2021](https://doi.org/10.1126/science.abf7117)).

Two measurement caveats matter more than they are usually given credit for. Phase-block N50 is
meaningless without its switch tolerance: loosening the tolerance from 10 to 100 switches per
20 kbp raised a Canu assembly's NG50 phase block from 33 kbp to 100 kbp while raising per-block
switch error from 0.47% to 3.4% ([Rhie 2020](https://doi.org/10.1186/s13059-020-02134-9)). And Merqury's phase-block statistics
systematically over-represent correctness, because collapsed low-heterozygosity regions contribute
no discordant markers and are simply excluded from the denominator — the intervals where phasing
failed do not enter the metric ([Rhie 2020](https://doi.org/10.1186/s13059-020-02134-9)).

### Satellites, rDNA and acrocentrics

Peri/centromeric satellite is 6.2% (~189.9 Mb) of T2T-CHM13v1.1 and was almost entirely absent or
represented by simulated models in GRCh38 ([Altemose 2022](https://doi.org/10.1126/science.abl4178)). Satellite dominates what a HiFi-only
assembler misses — 80% of the sequence absent from the HiCanu CHM13 assembly, which recovered only
9 of 23 (39%) centromeres ([Nurk 2020](https://doi.org/10.1101/gr.263566.120)). Even with ultra-long reads, centromere completion is
sample- and assembler-specific: across 65 human genomes, only 28.3% of centromeres were correctly
assembled by *both* Verkko and hifiasm, with 37.7% correct in Verkko only and 34.1% in hifiasm only
([Logsdon 2024](https://doi.org/10.1101/2024.09.24.614721); [Logsdon 2025](https://doi.org/10.1038/s41586-025-09140-6)).

The rDNA arrays are the clearest documented case of a correct-sequence, wrong-arrangement
assembly. Only the five rDNA arrays (~10 Mbp) could not be resolved by the CHM13 string graph and
required a specialised morph-graph approach; the final assembly holds 219 copies totalling 9.9 Mbp,
but on chromosomes 13, 15 and 21 the ONT reads were not long enough to resolve morph order and the
primary morphs were **artificially arranged in consecutive blocks reflecting estimated copy number**
([Nurk 2022](https://doi.org/10.1126/science.abj6987)). The producers of the most curated diploid human assembly to date responded by
excluding the arrays wholesale: 86.3% of all low-confidence bases in T2T-HG002 v1.1 are rDNA
arrays flagged in their entirety, with nine gaps spanning 31.1 Mb ([Hansen 2025](https://doi.org/10.1101/2025.09.21.677443)).

Acrocentric short arms are the largest remaining pool of unresolved sequence — an estimated
25.6 Mbp of segmental duplications per haploid genome, of which 21.2 Mbp lie on the short arms of
chromosomes 13, 14, 15, 21 and 22 ([Logsdon 2024](https://doi.org/10.1101/2024.09.24.614721)). They are not merely hard, either. HPRC year-1
acrocentric contigs are genuine homology mosaics: q-arms map to a single chromosome while p-arms
map to segments of several different acrocentrics, so assembly-to-reference alignment there has no
single correct answer ([Guarracino 2023](https://doi.org/10.1038/s41586-023-05976-y)). This suggests a per-locus framework needs a
"no unique answer" state, not just a low confidence score.

## Post-contig stages

### Scaffolding: created errors

Hi-C scaffolders introduce relocations and inversions on error-free input. On an error-free
simulated T2T human assembly, QUAST-LG reported 40 relocations and 21 inversions for YaHS, 262 and
55 for SALSA2, and 171 and 115 for pin_hic ([Zhou 2023](https://doi.org/10.1093/bioinformatics/btac808)). The mechanism is specific:
orientation is chosen by maximising Hi-C interaction frequency between contig ends, so for long
contigs the true orientation is obvious from link weight while for short contigs both orientations
score similarly and the choice is noise-driven. Over 50% of simulated scaffolding errors were
inversions, and integrating the assembly graph reduced them 3-4 fold ([Ghurye 2019](https://doi.org/10.1371/journal.pcbi.1007273)).
Detection sensitivity has the same length dependence: SALSA2's correction algorithm reached 50%
sensitivity for 200 kbp contigs against >90% above 500 kbp ([Ghurye 2019](https://doi.org/10.1371/journal.pcbi.1007273)). None of these tools
reports the decision margin, so a coin-flip orientation call is indistinguishable in the output
from a confidently supported one.

Two results should change how scaffolding is treated in a risk model. First, scaffolding can be
net-harmful: across five scaffolders on split reference assemblies, scaffolders were worse than the
no-scaffolding baseline on five occasions, and when the yeast genome was split into 1 Mb contigs
needing only four joins, only one of five tools succeeded ([Sur 2026](https://doi.org/10.1186/s13059-026-03978-3)). With few, long
contigs there is little redundant evidence per join, so a single wrong join is not offset. Second,
the failure is predictable from pre-flight measurements: performance degrades below roughly
50 aligned Hi-C reads per kilobase, and multi-mapping rate directly predicts it — about 50% of
Hi-C reads multi-mapped for one species' de novo assemblies versus about 10% for another
([Sur 2026](https://doi.org/10.1186/s13059-026-03978-3)). Both quantities are computable before the scaffolder runs.

The catastrophic-failure case is library-type mismatch. With mitotic Hi-C data, 3D-DNA's
misassembly-correction mode sheared the input NA12878 assembly into small pieces, producing more
than 25,000 errors with more than half of contigs incorrectly oriented or ordered
([Ghurye 2019](https://doi.org/10.1371/journal.pcbi.1007273)); condensed chromosomes flatten the contact-decay profile that the algorithm
reads as evidence of misassembly. Finally, most misassemblies in a scaffolded real assembly
pre-date scaffolding — 2,127 of 2,627 QUAST-LG misassemblies for YaHS on the PacBio CHM13 contig
assembly ([Zhou 2023](https://doi.org/10.1093/bioinformatics/btac808)), so scaffolder comparisons that skip the contig-level baseline
misattribute the error.

### Polishing and read correction

Repeated automated polishing overcorrects. Racon on CHM13v0.9 improved QV from Q70.22 to Q70.48
after round 1 then degraded to Q70.26 and Q70.15 in rounds 2 and 3, whereas Racon plus Merfin
k-mer filtering increased monotonically to Q78.12 ([Mc Cartney 2022](https://doi.org/10.1038/s41592-022-01440-3)). The same run incorporated
7,268 alternate alleles from independently called heterozygous variants into a haploid consensus,
converting haplotype-consistent blocks into chimeras, and made 10 corrections that broke ORFs in
22 transcripts from nine genes where the curated pipeline broke none ([Mc Cartney 2022](https://doi.org/10.1038/s41592-022-01440-3)). Merfin
filtering cut premature stop codons 42.9%/42%/21.7% and frameshifts 38%/49.6%/19.5% in three VGP
assemblies ([Formenti 2022](https://doi.org/10.1038/s41592-022-01445-y)).

Polishing edits are spatially clustered rather than uniform. Hotspots in CHM13, defined as loci with more
than 60 corrections per Mb, were prevalent at the proximal and distal junctions of rDNA units,
where a unique flank abuts a repeat array and attracts mismapped reads from other copies; the
curated pipeline made only 112 edits (267 bp) in centromeric regions and 134 (4,975 bp) in
non-satellite SDs ([Mc Cartney 2022](https://doi.org/10.1038/s41592-022-01440-3)). The blocking mechanism in diploid assemblies is
*falsely homozygous read alignment*: in a stretch identical between haplotypes a HiFi read scores
equally against both, so its assignment is arbitrary and the mixed pileup prevents any correct
edit. PHARAOH exists specifically for this, using ONT reads >100 kb to phase heterozygous variants
inside identical stretches longer than 20,000 bp ([Mastoras 2025](https://doi.org/10.1101/gr.280149.124)).

Current best practice improves assemblies but leaves a substantial residual. DeepPolisher reduced
HG005 hifiasm errors 42% from 8.14 to 4.72 per megabase (against 7.99 for the T2T consortium
pipeline, 6.68 for NextPolish2 and 5.51 for DeepVariant polishing), and across 180 HPRC release-2
assemblies improved QV by 3.4 (54% error reduction). Its phasing side effect is positive
(switch -0.039, hamming -0.037 across 111 trios) whereas NextPolish2's is negative
(switch +0.03%, hamming +0.06%) ([Mastoras 2025](https://doi.org/10.1101/gr.280149.124)). The residual is context-specific and therefore
predictable: 41% of unchanged error k-mers had >70% GC content and 22.8% lay in regions with <5x
HiFi coverage ([Mastoras 2025](https://doi.org/10.1101/gr.280149.124)). Read correction upstream carries the same risk — HERRO affected
only 1.5 bases per Mb genome-wide and left 0.24 Mb of low-coverage intervals, while PECAT left
>5.3 Mb and introduced >7-fold more errors in complex regions ([Stanojević 2026](https://doi.org/10.1038/s41586-026-10563-y)).

One consequence deserves separate emphasis because it defeats averaged reporting: the two
haplotypes of one sample are not exchangeable in quality. In HG002 the maternal haplotype had
approximately 6-fold higher Merqury hamming error than the paternal in hifiasm (ONT) assemblies
(0.145% vs 0.025%) ([Stanojević 2026](https://doi.org/10.1038/s41586-026-10563-y)). The mechanism was documented earlier in VGP assemblies,
where one haplotype was reconstructed at lower quality because most reads aligned to the better
haplotype, false duplications acted as mapping attractors, and polishing pulled the weaker
haplotype toward the stronger ([Rhie 2021](https://doi.org/10.1038/s41586-021-03451-0)).

### False duplication and purging limits

False duplication from unresolved haplotypes ranges from 0.3% to 30% across VGP species and
0.3-2.3% across HG002 bakeoff assemblies ([Rhie 2021](https://doi.org/10.1038/s41586-021-03451-0); [Jarvis 2022](https://doi.org/10.1038/s41586-022-05325-5)) — two orders of
magnitude, meaning no default purging parameterisation is safe. purge_dups removed 96.4% of
duplicated haploid-unique k-mers against 95.7% for HaploMerger2 and 81.2% for purge_haplotigs, and
left 22 scaffold misassemblies against HaploMerger2's 126 ([Guan 2020](https://doi.org/10.1093/bioinformatics/btaa025)); but applied to a
HiCanu strawberry assembly it overcompressed and cost 5% BUSCO completeness ([Cheng 2021](https://doi.org/10.1038/s41592-020-01056-5)).
There is no calibrated criterion separating a retained haplotig from a genuine recent duplicate,
which is exactly the discrimination needed in paralog-rich medically relevant genes.

At production scale the events are large and were caught only by manual curation: HPRC found false
duplications of approximately 55 Mb, 14 Mb and 70 Mb in single haplotype contigs of HG01358,
HG01123 and HG002 ([Liao 2023](https://doi.org/10.1038/s41586-023-05896-x)). Automated detection is now better but size-limited and
spatially patterned — HMM-Flagger found ~500 kb false duplications in the middle of two active HOR
arrays, a ~150 kb collapse upstream of a chromosome 13 rDNA array and a 1.5 Mb false duplication at
two contig ends, with recall falling to 72.92% for 40 kb events where false duplication was the
hardest category ([Asri 2026](https://doi.org/10.64898/2026.02.27.708355)).

## What current QC measures

The field's standard accuracy metric is not a calibrated probability and is optimistic in the
direction that matters. The unpolished HG005 assembly had k-mer QV 66.97 (0.811 errors/Mb) while
GIAB variant analysis indicated 8.14 errors/Mb, roughly 10-fold more and equivalent to QV 50.9. In 35% of
manually examined cases the QV flagged neither the pre- nor the post-polishing sequence as
an error ([Mastoras 2025](https://doi.org/10.1101/gr.280149.124)). The bias direction tracks platform: against the curated T2T-HG002
benchmark, Merqury overestimated PacBio-only assemblies by +7.9 to +11.7 QV while ONT-containing
assemblies scored -0.4 and -1.4 QV ([Hansen 2025](https://doi.org/10.1101/2025.09.21.677443)). An error whose k-mers are also present in
the reads, because the reads share the systematic error, is invisible to the metric by
construction.

Detection tools disagree materially on the same benchmark: HMM-Flagger reached F1 78.4% with HiFi
against 58.9% for non-HMM Flagger and 57.5% for NucFlag, while Inspector detected >95% of simulated
structural errors at >98% precision and Merqury only ~71% at ~91.6% precision
([Asri 2026](https://doi.org/10.64898/2026.02.27.708355); [Chen 2021](https://doi.org/10.1186/s13059-021-02527-4)). No detector exceeds roughly 80% F1, so about a fifth of
misassemblies pass all current QC, and the tools' scores are not on a common probability scale.
Coverage-based QC additionally has a satellite-driven false-positive mode: about 2.76 Mb beside
chromosome 1 HSat2 was mis-flagged as collapsed in T2T-CHM13 because a systematic coverage rise
shifted the fitted mixture model ([Liao 2023](https://doi.org/10.1038/s41586-023-05896-x)). And reference-based counting is unusable
without variant-awareness — QUAST reported 23,541 misassemblies for T2T-CHM13 against GRCh38, and
18% of haploid and 36% of diploid QUAST-LG calls in simulation were real structural variants
([Cheng 2021](https://doi.org/10.1038/s41592-020-01056-5); [Chen 2021](https://doi.org/10.1186/s13059-021-02527-4)).

The one strongly positive result for a spatial risk model: assembly error is concentrated where
sequence composition predicts. 82.09% of structural errors and 73.61% of small-scale errors in
HG002 assemblies fell in repetitive regions (about 55% of the genome), with 45.9% of structural
errors in simple repeats — a ten-fold enrichment over baseline ([Chen 2021](https://doi.org/10.1186/s13059-021-02527-4)). Segmental
duplications were estimated to account for 68% of misassemblies and contig breaks in long-read
assemblies irrespective of platform or algorithm ([Nurk 2020](https://doi.org/10.1101/gr.263566.120)).

## Clinical consequences

The clinical consequence is measured, not hypothetical. T2T-CHM13 expanded 203 loci totalling
8.04 Mbp collapsed in GRCh38 (308 gene features, 14 fully contained protein-coding genes) and
removed 12 loci totalling 1.2 Mbp that were falsely duplicated (74 genes, 22 protein-coding),
reducing false positives for HiFi calls in 269 challenging medically relevant genes 12-fold while
true positives fell only ~14% ([Aganezov 2022](https://doi.org/10.1126/science.abl3533)). In those false-duplication regions Illumina
recall was 1.1-1.8% on GRCh38 versus 57.4-68.3% on T2T-CHM13 — those loci were invisible, not
merely noisy, in every GRCh38-based pipeline ([Aganezov 2022](https://doi.org/10.1126/science.abl3533)).

Even with a correct reference, hard genes remain hard: HiFi-DeepVariant INDEL precision fell from
99.9% (GIAB v4.2.1) to 94.2% (CMRG) and recall from 99.5% to 84.9% for INDELs >15 bp, with 277 of
386 false positives in one callset caused by mismapping in a duplicated gene, and 122 autosomal
genes still excluded from CMRG entirely ([Wagner 2022](https://doi.org/10.1038/s41587-021-01158-1)). Where assembly-based and mapping-based
calls disagree, 70% of discordant SNVs fall in segmental duplications ([Jarvis 2022](https://doi.org/10.1038/s41586-022-05325-5)) — a region
class where neither method can be independently validated. The specific clinical manifestation of
the low-heterozygosity failure is that assemblies systematically miss one allele of heterozygous
indels in otherwise homozygous regions ([Wagner 2022](https://doi.org/10.1038/s41587-021-01158-1)), which yields a false homozygous genotype
with no quality flag.

For the false-de-novo problem specifically: switching from GRCh38 to T2T-CHM13 reduced median
Mendelian-discordant variants across 602 1KGP trios from 8,879 to 7,484 and cut per-read mismatch
rate 5-40% ([Aganezov 2022](https://doi.org/10.1126/science.abl3533)). A median of 7,484 remains, so reference improvement alone does not
solve it. Somatic variation sets a floor underneath: 85 high-confidence mosaic SNVs at 5-30% VAF
are known in the HG002 reference material itself, and mosaicism prevalence was higher on
chromosomes 13-22 in HG002 ([Hansen 2025](https://doi.org/10.1101/2025.09.21.677443); [Jarvis 2022](https://doi.org/10.1038/s41586-022-05325-5)).

## The gap handed downstream

Rates are well documented; spatial distribution is documented as region-class enrichment (repeat
class, SD, satellite, acrocentric, contig end, telomere, GC content, local coverage) rather than as
per-locus tracks. No paper retrieved here publishes a per-locus error-probability track. That is
the gap: the covariates a per-locus resolvability model needs (local heterozygosity relative to
read length, repeat class, paralog divergence relative to the assembler's identity threshold, GC
content, unique Hi-C link density, multi-mapping rate, contig length, per-haplotype coverage
asymmetry) are individually documented as predictive and individually measurable before assembly
runs. None of them is currently combined into a calibrated confidence, and the failure class that
most needs one, the clean-looking wrong contig, is by construction the one that current
coverage-, graph- and k-mer-based signals cannot see.
