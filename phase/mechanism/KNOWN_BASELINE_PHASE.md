# Known baseline: phase, register and monomer boundaries in satellite arrays

Every citation below was retrieved through a literature connector in this session
(PubMed/PMC via `mcp-pubmed`, OpenAlex via `mcp-literature`) and its DOI independently
re-resolved against CrossRef with a title-overlap check. 18 of 22 sources carry a
CrossRef-verified DOI; 4 pre-1995 records carry no DOI in the PubMed record and are cited by
PMID only, marked as such in `references.csv`. **No citation in this document was written from
memory.** Two records showed a CrossRef title that is the truncated main title with the
subtitle omitted (PMID 2258932, and an unrelated record PMID 34960653 that is not cited here);
in both the journal, year and author list matched, so the DOI is confirmed correct and the
discrepancy is recorded rather than hidden.

---

## 1. What the community already fixes about the "start" of a repeat unit

This is the single most important question for the novelty of our measurement, because if the
field already anchors a canonical unit start, then a phase offset between distant copies is a
bookkeeping fact rather than a discovery.

**The higher-order repeat is defined as a CYCLIC object, i.e. only up to rotation.** HORmon
(Kunyavskaya et al. 2022, *Genome Research*, doi:10.1101/gr.276362.121, PMID 35545449) states that a
"canonical (cyclic) order of monomers" is what is referred to as a higher-order repeat, specific
to each centromere and defined evolutionarily as the ancestral chromosome-specific order of
frequent non-hybrid monomers. The same paper describes traversals of that cycle *starting from
different monomers* as alternative descriptions of the same HOR. The definition therefore carries
no absolute origin: the HOR is a cycle, and any labelled start is a choice of representative.

**Where a start IS designated, the anchor is explicitly operational, not biological.** For the
D17Z1 array, Aldrup-MacDonald et al. 2016 (*Genome Research*, doi:10.1101/gr.206706.116,
PMID 27510565) state that the enzyme EcoRI "operationally defines" the D17Z1 HOR, designating
monomer 1 and demarcating the boundary between individual HORs. That is a restriction-site
convention inherited from the pre-sequencing literature, and the paper notes that a common SNP
introduces an EcoRI site in monomer 13 — so even the anchor is polymorphic.

**Automated decomposition breaks ties arbitrarily.** HORmon's description of StringDecomposer notes
that when a block is assigned to the most similar monomer, ties are broken arbitrarily.

**Consequence for our claim.** The *existence* of an arbitrary phase is therefore already implicit
in how the field defines and annotates these units. Any claim of novelty must be about the
*quantitative structure* of the offset — its lattice, its statistics, its accumulation behaviour —
and not about the bare observation that two copies can be out of register. We position our results
against this baseline explicitly in `novelty_assessment_phase.csv`.

## 2. Mechanisms of satellite array evolution and what each predicts for relative phase

**Unequal crossing over between misaligned monomers.** Aldrup-MacDonald et al. 2016
(PMID 27510565) report that in D17Z1 single and multiple monomer deletions caused by repeated
rounds of unequal crossing over and/or gene conversion produce HOR variants that differ in length
by *an integral number of monomers*, with population variants ranging from 15-mers to 12-mers and
rare 11-mers. This is the key quantitative prediction available in the literature: register steps
should be whole monomers. Alkan et al. 2002 (*Genome Informatics*, PMID 14571378; no DOI in the
PubMed record) present an algorithmic analysis of the role of unequal crossover in alpha-satellite
evolution.

**Concerted evolution / homogenisation.** Durfy & Willard 1990 (*J Mol Biol*,
doi:10.1016/0022-2836(90)90383-W, PMID 2258932) established concerted evolution of primate alpha
satellite. Ugarković & Plohl 2002 (*EMBO J*, doi:10.1093/emboj/cdf612, PMID 12426367) review
causes and effects of satellite profile variation, and Ugarković 2009
(doi:10.1007/978-3-642-00182-6_3, PMID 19521812) reviews centromere-competent DNA structure and
evolution. Homogenisation explains why distant copies are near-identical *in sequence* but makes
no prediction that fixes their relative reading frame.

**HOR architecture and array organisation.** Waye & Willard 1985 (*NAR*, doi:10.1093/nar/13.8.2731,
PMID 2987865) and 1987 (*Mol Cell Biol*, doi:10.1128/mcb.7.1.349-356.1987, PMID 3561394)
characterised chromosome-specific alpha-satellite HOR organisation. Warburton et al. 1992 (*NAR*,
doi:10.1093/nar/20.22.6033, PMID 1461735) analysed intra- and interchromosomal variation in
tandemly repeated DNA. Warburton et al. 2008 (*BMC Genomics*, doi:10.1186/1471-2164-9-533,
PMID 18992157) surveyed the largest tandemly repeated families in the human genome. Paar et al.
2010 (doi:10.1007/s00239-010-9401-8, PMID 21103868) describe large tandem higher-order repeats and
regularly dispersed repeat units.

**Cascading / multi-scale HOR structure.** Glunčić et al. 2024 (*Int J Mol Sci*,
doi:10.3390/ijms25084395, PMID 38673983; and *Croat Med J*, doi:10.3325/cmj.2024.65.209,
PMID 38868967) describe "cascading" higher-order repeats in T2T-CHM13, i.e. HOR structure at more
than one scale within an array. This is directly relevant to our finding that the realised local
period switches between HOR variants of different monomer count.

**Array size, function and polymorphism.** Sullivan et al. 2011
(doi:10.1007/s10577-011-9208-5, PMID 21484447) relate CENP-A domain size to array size; Schueler
et al. 2001 (*Science*, doi:10.1126/science.1065042, PMID 11588252) gave a genomic and genetic
definition of a functional centromere; Kalitsis & Choo 2012 (doi:10.1007/s00412-012-0369-6,
PMID 22527114) review the centromere life cycle. Mastrorosa et al. 2024 (bioRxiv,
doi:10.1101/2024.02.25.581464, PMID 38464314) sequence complete chromosome 21 centromeres in Down
syndrome families and report centromere size variation.

## 3. Has "phase"/"register"/"frame" offset between satellite copies been described before?

**Search terms run this session** (PubMed `search_articles`, two waves; OpenAlex
`openalex_search_works` for tool/method papers): *alpha satellite higher-order repeat phase
register*; *alpha satellite register*; *alpha satellite phase*; *satellite DNA periodicity phase*;
*tandem repeat unit phase offset sequence alignment*; *alpha satellite monomer boundary annotation
centromere*; *repeat unit boundary ambiguity tandem repeat representation*; *tandem repeat
consensus phase circular alignment*; *HOR start position*; *StringDecomposer alpha satellite
monomer decomposition*; *HORmon higher order repeat centromere annotation*; *centromere annotation
HumAS-HMMER alpha satellite*; plus mechanism terms (*unequal crossing over*, *gene conversion*,
*concerted evolution*, *rolling circle*, *replication slippage*, *molecular drive*).

**Outcome.** The long, specific phrasings for phase/register returned **zero** PubMed hits; the
productive queries were the short field-vocabulary ones. We found **no paper that measures the
relative phase of distant copies within a satellite array as a quantity**, and none that reports
its lattice or its accumulation behaviour. What we did find is the cyclic-definition and
operational-anchor material in §1, which is the correct baseline: the field treats unit start as a
convention and does not appear to have quantified the offset. We record this as an absence of
retrieved evidence, not as proof of absence — a negative literature result from these terms.

## 4. Position of our findings against this baseline

1. That two copies can sit in different register is **implicit in the cyclic definition** of a HOR
   (HORmon, PMID 35545449) and in the operational EcoRI anchor (PMID 27510565). Our measurement of
   this is *confirms-known*, and the coordinate-comparison caution that follows from it is a
   restatement of a known bookkeeping fact, not a discovery.
2. That register steps are **whole monomers** is predicted by the unequal-crossing-over literature
   (PMID 27510565 reports HOR length variants differing by an integral number of monomers). Our
   lattice measurement is *extends-known*: it turns a documented qualitative mechanism into a
   quantified concentration statistic with a matched null.
3. That the register offset does **not accumulate directionally** — while also not being an
   unbiased random walk, since the MSD exponent excludes both references (HOR 1.2124
   [1.1127, 1.2801]; no family CI contains 1.0) — and that the apparent accumulation in some
   families is an artefact of a non-integer period, is the part we could not find in the retrieved
   literature and is labelled *candidate-new*, with the falsification tests recorded alongside it.
4. That the **phase-rescue effect is graded across families** and tracks the presence of a long,
   well-defined higher-order unit is also *candidate-new* in its quantitative form.
