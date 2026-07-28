# Pre-registered definitions — Track 3 (clinical loci under a real assembly)

Written and committed BEFORE any outcome was computed. Any deviation is logged in
§5 with a reason.

## 1. Coordinate provenance chain

Prototype 1's risk score is on GRCh38. The reference for this track is
T2T-CHM13v2.0. The assembly is NA19240 HPRC release2 v1.0.1 (two haplotype
FASTAs). So every locus travels:

    GRCh38 gene span  --[UCSC hg38ToHs1 over.chain]-->  CHM13 window
    CHM13 window sequence  --[minimap2 / nucmer]-->  NA19240 haplotype contig

The hg38->CHM13 step is a LIFT (chain arithmetic, no sequence alignment). The
CHM13->assembly step is a genuine ALIGNMENT of extracted sequence. Both are
0-based half-open internally; SAM/VCF 1-based conversions are done only at I/O
boundaries and are asserted at runtime.

## 2. Lift outcome classes (STEP 1) — locus-level, mutually exclusive

Computed from chain blocks overlapping the GRCh38 gene span (no flank), by
`chainlift.summarise_lift`:

| class | rule |
|---|---|
| `unmapped` | no chain block overlaps the span |
| `partial_low` | < 50% of span bases mapped by the dominant chain |
| `span_blowout` | dominant-chain target span > 5x the query span |
| `multi_chrom` | > 1 CHM13 chromosome receives bases and the primary holds < 90% |
| `partial` | 50-95% of span mapped by the dominant chain |
| `ok` | >= 95% of span mapped by the dominant chain |

`ok` and `partial` are carried forward as LIFTED; the other four are LIFT
FAILURES, counted and characterised, never silently dropped.

## 3. The real-assembly outcome label (STEP 3) — PRE-REGISTERED

For each lifted locus, the CHM13 window (gene span +/- 10 kb, matching
Prototype 1's cross-reference protocol exactly) is aligned to EACH NA19240
haplotype with a single fixed setting `minimap2 -cx asm5 -N 50 -p 0.05`
(identical flags to Prototype 1's label-generating step, so the only changed
term is the target: real assembly instead of CHM13). Per haplotype:

    unplaced        : no primary alignment
    mapq0           : primary MAPQ == 0
    ambiguous       : chain-score ratio s2/s1 >= 0.5   (minimap2 tag s2/s1)
    low_cov         : primary-alignment query coverage < 0.90
    split           : query's aligned blocks span > 1 contig with >=10% of
                      aligned bases on a non-primary contig

`hap_hard` for a haplotype = ANY of the five conditions.

**Primary label `asm_hard` = hap_hard on EITHER haplotype (n=2 haplotypes).**
Chosen because a clinical consumer reads a diploid genome: if either haplotype
is unreliable at a locus, that locus is unreliable for that person.

Two pre-specified secondary labels, reported alongside, not substituted:
 - `asm_hard_both` = hap_hard on BOTH haplotypes (stricter).
 - `hap_discordant` = the two haplotypes disagree in placement outcome
   (exactly one is hap_hard), a diploid-specific failure the earlier
   prototypes could not observe.

The predictor is Prototype 1's `risk_mech` (parameter-free mechanistic risk)
for discrimination, and `risk_cal_xref_hard` (its isotonic-calibrated form) for
calibration. NEITHER was fitted on anything from this assembly. No threshold is
tuned on this data; where a cut is shown it is labelled descriptive.

## 4. Instability outcome (STEP 2) — matched to Prototype 2

Protocol copied from Prototype 2 §2 without modification: gene span +/- 150 kb
window, 24 minimap2 settings + 8 nucmer settings, `paftools.js call
-l 1000 -L 5000 -q 0`, `show-snps -HTlr` / `show-diff -qH`. Consensus variants
by single-linkage clustering within (locus, haplotype, variant class), SNV
exact, indel +/- 25 bp, SV +/- 100 bp. A consensus variant is **unstable** if
< 100% of eligible settings report it, **fragile** if < 75% do. Wilson 95%
intervals on all proportions.

The ONE deliberate difference from Prototype 2: the query is real NA19240
assembly sequence, not CHM13 reference sequence. Therefore any increase in
instability confounds (a) assembly error with (b) genuine NA19240-vs-CHM13
population divergence. This confound is structural and is bounded, not
resolved, in §6 of the report.

## 5. Deviations log

**D1 — svim-asm dropped from the STEP 2 sweep (compute).** Prototype 2 ran three
callers; this track runs two (paftools on minimap2 PAF, show-snps/show-diff on
nucmer delta). svim-asm consumed 6,723 s = 59% of Prototype 2's total sweep
budget and, being an SV caller, produced n=184 small-indel consensus variants
against paftools' n=10,727, so it does not enter the SNV/small-indel
instability comparison this track is matched on. Aligner settings (24 minimap2
+ 8 nucmer) and caller thresholds (`-l 1000 -L 5000 -q 0`) are byte-identical
to Prototype 2's `sweep.py`. CONSEQUENCE: the caller-variance decomposition of
Prototype 2 §3.4 is NOT reproduced here, and no svim-asm number is reported.

**D2 — each locus is run twice (once per haplotype).** Prototype 2 had one
query per locus; a diploid assembly has two. Haplotype is carried as a column
and consensus clustering is done within (locus, haplotype, variant class), so
the two haplotypes are never pooled into one callset.

**D3 — the panel is 70 loci, not Prototype 2's 96.** Nine panel genes are chrY
(§6) and untestable in a female sample; Prototype 2's 17 known_falsedup /
known_collapsed positive-control loci are GRCh38 artifacts, and this track's
reference is CHM13 where those artifacts do not exist. Class-matched
comparisons are therefore made only on the four shared classes
(easy_control / hard_curated / segdup_extreme / vntr_extreme).

**D4 — a second, method-independent outcome label was ADDED (not substituted).**
The pre-registered `asm_hard` label (§3) is derived with minimap2, the same tool
family that produced Prototype 1's `xr_hard` training label, so a shared-method
component cannot be excluded. The HPRC minigraph-cactus chains
(`*_vs_CHM13.chain.gz`) give an independently produced assembly-to-CHM13
alignment; `cactus_hard` applies the §2 lift-status rule to those chains
(hard = status not in {ok, partial} on either haplotype). Both labels are
reported side by side throughout; neither replaces the other.

## 6. Loci that will NOT be tested

NA19240 is female (parent-verified: zero chrY sequences in either haplotype's
chromosome assignment). The chrY ampliconic loci named by Prototype 1
(CDY1, CDY1B, DAZ3, DAZ4, BPY2) are therefore untestable in this sample and are
dropped with an explicit note. They are NOT reported as zero or as passing.
