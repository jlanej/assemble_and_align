# Known baseline: human satellite architecture and self-similarity in DNA

Every source cited here was retrieved in this session through NCBI E-utilities
(esearch/efetch). DOIs come from the NCBI ID converter and were confirmed by an
exact CrossRef record whose title matches the PubMed title; **21 of 37 sources
carry a confirmed DOI, and the remaining 16 are cited by PMID only**. Ten of
those 16 are genuinely pre-DOI-era (1987–1997), but six are not: PMIDs 11588252
(2001), 17500745 (2007), 23945983 (2013), 28840242 (2017), 36854315 (2023) and
37926668 (2024) have no DOI recorded by the NCBI ID converter, or none that
passed the CrossRef title-match check. For those six the missing DOI reflects a
failed verification, not the age of the paper, and calling them "pre-DOI-era"
(as an earlier version of this file did) was wrong. `references.csv` records the
verification status of each one and is authoritative for these counts. No citation
in this document was written from recall.

## Alpha-satellite architecture is a hierarchy, and the hierarchy is old news

The organising facts about human centromeric satellite are settled and have been
for decades, which sets a high bar for any claim of novelty in this phase. Human
centromeres are built from alpha satellite, a tandemly repeated family whose
fundamental unit is a monomer of approximately 171 bp; monomers are diverged from
each other by roughly 16% relative to a consensus, and they are grouped into
larger *higher-order repeat* (HOR) units that are themselves tandemly reiterated
and are near-identical to one another (Willard 1987, PMID 2822935). The HOR is
the level at which chromosome identity lives: each chromosome carries its own
characteristic HOR, defined by how many monomers it contains. Published unit
sizes include a 16-monomer 2.7 kb HOR on chromosome 17 together with a less
abundant 15-monomer variant differing by exactly one monomer
([Waye 1986](https://doi.org/10.1128/mcb.6.9.3156)), a 17-monomer 2.9 kb HOR on
chromosome 3 (Waye 1989, PMID 2568244), and an 11-monomer 1.9 kb HOR on
chromosome 1 (Waye 1987, PMID 2889661). Chromosome 7 carries two distinct alphoid
domains (Waye 1987, PMID 3561394), and long units continue to be found — a
33-monomer HOR on chromosome 21 is the largest reported among human somatic
chromosomes ([Glunčić 2019](https://doi.org/10.1038/s41598-019-49022-2)).

Crucially for this phase, the mechanism generating this hierarchy was proposed at
the same time as the structure. The coexistence of 16-monomer and 15-monomer
repeats on chromosome 17 that are ~98% identical and differ by the precise
excision of one monomer is direct evidence for homologous unequal crossing-over
([Waye 1986](https://doi.org/10.1128/mcb.6.9.3156)), and recombination events
within alpha-satellite repeat variants are non-randomly localised
([Warburton 1993](https://doi.org/10.1128/mcb.13.10.6520)). Above the level of
individual chromosomes, chromosome-specific families group into a small number of
*suprachromosomal* families, each covering a characteristic set of chromosomes and
each presumed to descend from a distinct ancestral sequence via cycles of
interchromosomal transfer (Alexandrov 1988, PMID 3219915; annotated monomer-level
datasets in [Uralsky 2019](https://doi.org/10.1016/j.dib.2019.103708)). HOR
organisation is itself an evolutionary character: it is an attribute of hominoids
rather than of all primates (Terada 2013, PMID 23945983) though HOR structure does
occur in New World monkeys ([Koga 2014](https://doi.org/10.1093/dnares/dsu005)).

Array size varies enormously between individuals and chromosomes. Droplet digital
PCR across 76 individuals found each chromosome-specific array varying up to
10-fold across individuals and up to 50-fold across chromosomes, implying a unique
complement of arrays in every person
([de Lima 2021](https://doi.org/10.1016/j.xgen.2021.100064)); the genomic extent of
CENP-A chromatin scales with total array size
([Sullivan 2011](https://doi.org/10.1007/s10577-011-9208-5)); and sequence variation
within alpha satellite influences where the centromere forms
([Aldrup-MacDonald 2016](https://doi.org/10.1101/gr.206706.116)). This is the
established copy-number-variation picture that any claim about structural
conservation must be positioned against.

## The T2T era supplied the substrate and already reported the alignment problem

Complete assembly of the previously unresolvable regions
([Nurk 2022](https://doi.org/10.1126/science.abj6987)) came with dedicated
centromere and satellite maps ([Altemose 2022](https://doi.org/10.1126/science.abl4178)),
a segmental-duplication census ([Vollger 2022](https://doi.org/10.1126/science.abj6965)),
a complete chromosome 8 ([Logsdon 2021](https://doi.org/10.1038/s41586-021-03420-7)),
a complete Y ([Rhie 2023](https://doi.org/10.1038/s41586-023-06457-y)), and the
pangenome reference ([Liao 2023](https://doi.org/10.1038/s41586-023-05896-x)).

Two findings from this literature bear directly on the present phase and must be
credited rather than rediscovered. First, comparing all centromeres of a second
complete human genome against the reference,
[Logsdon 2024](https://doi.org/10.1038/s41586-024-07278-3) reported at least a
4.1-fold increase in single-nucleotide variation relative to unique flanks,
up to 3-fold variation in centromere size, and — the point most relevant here —
that **45.8% of centromeric sequence cannot be reliably aligned by standard
methods owing to the emergence of new alpha-satellite HORs**. The programme's
earlier phases measured alignment degeneracy on these regions; that this
degeneracy exists and is HOR-driven is therefore an established result, not a
new one. Population-scale work has since assembled 2,110 complete centromeres
across 28 population groups and catalogued 226 novel centromere haplotypes and
1,870 new HOR variants ([Gao 2025](https://doi.org/10.64898/2025.12.09.693231),
a preprint), alongside broader surveys of variation in nearly complete genomes
([Logsdon 2025](https://doi.org/10.1038/s41586-025-09140-6)).

Second, the acrocentric short arms are known to share sequence between
*different* chromosomes. The five acrocentric p-arms carry ribosomal DNA arrays
and extended segmental duplications, and bordering rDNA arrays and distal and
proximal junctions are shared among them (McStay 2023, PMID 36854315). Using an
all-to-all pangenome comparison,
[Guarracino 2023](https://doi.org/10.1038/s41586-023-05976-y) showed that contigs
from all five acrocentrics form a single community and identified
*pseudo-homologous regions* indicative of ongoing recombination between
non-homologous sequences — establishing that the sharing is actively maintained
rather than merely ancestral. Older cytogenetics had already fixed which
chromosomes pair with which: alpha-satellite subfamilies are shared by
chromosomes 13, 14 and 21 with 13 and 21 showing greater mutual homology, and
none of those subfamilies appear on 15 and 22
([Vissel 1991](https://doi.org/10.1093/nar/19.2.271)). The standard cytogenetic
reagents encode the same pairing as two composite probes, D13Z1/D21Z1 and
D14Z1/D22Z1, used routinely to characterise Robertsonian translocation
breakpoints (Han 1994, PMID 7977359; Takahashi 1997, PMID 9560951). **Any
recovery of a 13–21 and 14–22 pairing in this phase is therefore a positive
control on the method, not a discovery.**

## Self-similarity in DNA: an older literature that must not be ignored

There is a substantial biophysics literature on scale-free statistics in DNA,
predating the genomics era, and it is directly relevant to any fractal claim.
Long-range correlations in nucleotide sequences were reported in the early 1990s
(Peng 1992, PMID 1301010) and were immediately contested — the same year saw an
argument that apparent long-range correlations arise from compositional
heterogeneity, i.e. patchiness, rather than from genuine scale-invariance
(Chatzidimitriou-Dreismann 1993, PMID 8423849). That dispute produced the methods
now standard in the field: detrended fluctuation analysis and related estimators
were developed specifically to separate true long-range correlation from
non-stationary composition, and a GenBank-wide analysis concluded that noncoding
sequence shows long-range correlation while coding sequence does not
(Buldyrev 1995, PMID 9963221).

The retrieved literature also contains a large body of multifractal analyses of
genomic sequence, including a multifractal analysis of the human genome
([Moreno 2011](https://doi.org/10.1186/1471-2164-12-506)) and identification of
characteristic scales in the human genome (Carpena 2007, PMID 17500745) — the
latter title alone signalling that discrete
characteristic scales, rather than unbroken scale-invariance, is a live and
credible alternative model. Two lessons follow for this phase. First, "DNA shows
long-range correlations" is decades old and cannot be presented as new. Second,
and more important, the *specific historical failure mode* in this literature is
mistaking compositional heterogeneity for scale-invariance — which is precisely
the confound the parent's fixed-cardinality control exposed in the raw
tile-Jaccard statistic. The correct posture is the one the 1993 critique
demanded: control for composition before claiming scaling.

Two things this literature does *not* appear to contain, based on the searches
run here, are worth recording as gaps rather than as established absences. I
found no retrieved source reporting the spatial profile of intra-array homogeneity
from array centre to array edge (searches: "alpha satellite array interior
homogeneity gradient edges divergence"; "centromere core homogeneous alpha
satellite younger layers older flanks"; "alpha satellite layered organization
symmetric older monomers flanking active core" — all returned zero PubMed hits),
and I found no source addressing whether satellite *architecture* carries a
population or ancestry signal. Absence of retrieval is weaker evidence than
absence in the field; both are treated as candidate-new with that caveat stated.

## What this baseline forbids

Positioned against the above, this phase may not claim as new: the 171-bp monomer;
the monomer→HOR→array hierarchy; chromosome-specific HOR identity; the existence
of suprachromosomal families; unequal crossing-over as the homogenising mechanism;
centromeric array copy-number variation between individuals; sequence sharing
between acrocentric short arms or the specific 13–21 and 14–22 pairing; that
centromeric sequence defeats standard aligners; or that DNA exhibits long-range
correlations. Each of these is a positive control available to validate the
method, and three of them are used that way in `novelty_assessment.csv`.
