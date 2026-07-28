# Track 3 — Support signals and orthogonal evidence

**Can we tell a bad alignment from the assembly side, without a reference?**
NA19240 (Yoruban, 1000G YRI trio child), HPRC release2 v1.0.1, both haplotypes,
aligned to T2T-CHM13v2.0. 606,289 non-overlapping 10 kb bins on the assembly's own
coordinates (302,434 maternal + 303,855 paternal = 6.063 Gb, the full assembly).

## Answer

**Yes, and one signal does nearly all of the work.** Exact 21-mer multiplicity computed
on the assembly itself reaches AUC 0.991 (95% CI 0.990–0.992) on held-out chromosomes for
predicting where the reference alignment will be unreliable, which is statistically
indistinguishable from a 21-feature model using every reference-free signal we could
construct (AUC 0.991, 0.990–0.991). On the harder precision-recall metric the single
signal is *better* than the full model (PR-AUC 0.820 vs 0.711 at a 3.80% base rate).

The corollary is the practically useful one: **the annotation HPRC already ships with the
assembly reaches AUC 0.971 at 0.004× the cost of a single alignment run.** A consumer who
wants a per-locus reliability flag does not need to build anything.

## Design

### Verification performed before any modelling
Every convention was checked rather than assumed, and two checks changed the design:

1. **`chromAlias.txt`, not `t2t_chromosomes.tsv`.** Contig→chromosome assignment covers
   100.00% of bp in both haplotypes (3,024,651,147 mat / 3,038,833,213 pat), verified
   before any genome-wide fraction was reported. Note that contig names contain `#`
   (PanSN form), so a naive `comment='#'` parse silently truncates them — this was caught
   and fixed.
2. **`hap1` = paternal, `hap2` = maternal**, read off the winnowmap `@PG` command lines in
   the BAM headers rather than taken from convention.
3. **The `s2/s1` ratio behaves differently between alignment modes on whole-contig queries,
   and this is a genuine threshold-transfer problem we did not resolve.**
   With `-c`, `s1`/`s2` are on the base-level DP score scale and `s2` exceeds `s1` for
   50.4% of primary records against 0.0% in default mode (n=14,604 and 18,499 primaries).
   We define the outcome on the **default-mode** alignment because there the ratio is a
   bounded [0, 1] quantity.

   **Prototype 1 did *not* use default mode.** Its `run_minimap2()` invokes
   `minimap2 -x asm5 -N 50 -p 0.05 --secondary=yes -c`, so it obtained `s2/s1` *and* the
   `AS`-derived `score_margin` from a single `-c` alignment. An earlier draft of this
   report claimed the two terms were mutually exclusive and that we used "the same mode as
   Prototype 1"; both statements were wrong and are withdrawn.

   **A query-length explanation was proposed and then falsified by direct experiment.** An
   earlier draft argued the divergence was driven by query length, citing a stratification
   of the whole-haplotype `-c` run by primary-alignment *span*. That argument was wrong in
   two ways, and both are worth recording. First, span is not query length — a 253 Mb contig
   produces mostly short alignment records, and 90.8% of the 14,614 P1-flag primaries have
   spans ≤ 400 kb, so the aggregate "50.4% of records have s2 > s1" is dominated by short
   *fragments of long queries*, not by short queries. Second, the stratification ran the
   *opposite* way to the claim: the ≤ 400 kb span stratum had frac(s2>s1) = 0.537 and median
   1.119, whereas 5–50 Mb spans gave 0.000 and 0.050. A query-length story therefore
   predicts a large ratio for Prototype 1's ≤ 400 kb probes, contradicting its realised mean
   of 0.0455.

   So we ran the controlled experiment instead: **389 randomly placed 400 kb windows** from
   this assembly — Prototype 1's exact probe scale — aligned to CHM13 twice, varying only
   the flag set, one representative record per query:

   | 400 kb windows (n = 389) | frac(s2 > s1) | median s2/s1 | mean s2/s1 | frac ≥ 0.5 | MAPQ 0 |
   |---|---|---|---|---|---|
   | default mode | 0.000 | 0.0022 | 0.096 | 0.085 | 0.018 |
   | Prototype 1's exact flags (`-c -N 50 -p 0.05 --secondary=yes`) | 0.039 | 0.0023 | 0.118 | 0.098 | 0.003 |
   | *Prototype 1's published realised values (gene probes)* | — | — | **0.046** | **0.037**† | — |

   † Prototype 1's `xr_hard` rate, which is a disjunction over five terms and therefore an
   upper bound on its `s2/s1 ≥ 0.5` rate alone — so the true comparison is even less
   favourable than the table's 0.037 suggests.

   **The single conclusion this experiment supports is that the mode barely matters at
   Prototype 1's query scale** (median 0.0022 vs 0.0023, frac ≥ 0.5 of 0.085 vs 0.098).
   Query length is therefore *not* the explanation for the whole-contig divergence, and the
   earlier claim that our per-record figures "reflect chromosome-scale queries" is withdrawn.

   **It does not support agreement with Prototype 1's realised values, and an earlier draft
   wrongly claimed it did.** Our 400 kb windows give mean `s2/s1` of 0.096 (default) and
   0.118 (P1 flags) against Prototype 1's realised 0.046 — **2.1–2.6× larger** — and our
   frac ≥ 0.5 of 0.085/0.098 against its 0.037 hard rate, 2.3–2.6× larger. Matching the probe
   *length* is evidently not sufficient to reproduce Prototype 1's ratio distribution.

   Query *placement* is a plausible remaining difference but we did not test it: Prototype 1's
   probes were gene bodies, ours were uniformly placed. Our windows are, if anything, slightly
   repeat-enriched relative to the genome (mean cenSat coverage 0.121 vs 0.079 genome-wide;
   segdup 0.073 vs 0.061; k-mer multi-fraction 0.320 vs 0.294), and RefSeq-Select gene bodies
   are known from our own results to be depleted of hard territory (only 25 of 105,203 genic
   test bins are positive) — so the direction is consistent with a placement effect. **This is
   a hypothesis we did not test**, since replicating Prototype 1's gene-probe selection was
   outside this track's scope. **No claim is made that the ≥ 0.5 cut behaves equivalently in
   Prototype 1's regime**, and the base-rate agreement noted elsewhere (our 3.695% versus its
   3.74%) should be read as a coincidence of aggregate rates, not as evidence that the two
   labels identify the same loci.

   What we can state, measured: on **whole-contig** queries the per-bin ratio differs sharply
   between modes (median 0.0043 default vs 0.1271 under `-c`; frac ≥ 0.5 of 0.033 vs 0.176
   over ~297–302k bins), and of the 44,331 bins that flip from reliable to unreliable under
   P1's flags, **99.6% have MAPQ 60** with median `-c` ratio 0.917 against median default
   ratio 0.014. That is, on long queries the `-c` ratio marks confidently-placed bins as
   ambiguous. `-N 50 -p 0.05 --secondary=yes` also nearly halves MAPQ-0 calls (0.018 → 0.003
   at 400 kb) by reporting near-ties instead of zeroing MAPQ, which shifts which record
   represents each bin.

   **The mechanism behind the whole-contig divergence is therefore identified but not fully
   explained, and we do not claim otherwise.** What is established is that the ≥ 0.5 cut does
   not mean the same thing on chromosome-scale `-c` alignments as on 400 kb probes in either
   mode, so the threshold cannot be assumed to transfer to our query unit. The robustness of
   every conclusion to this choice is measured below and in `results_mode_robustness.json`;
   `-c` is used elsewhere only for exact positional projection, where scale is irrelevant.
4. **Exact CIGAR projection, not interpolation.** An initial implementation interpolated
   the reference position linearly across each PAF record and produced a median 37 kb
   positional error, which manifested as a spurious minimap2/winnowmap agreement of 0.781.
   Walking the CIGAR gives a median error of 0 bp and agreement of 0.975. The apparent
   tool disagreement was entirely an artifact of our own arithmetic.
5. **`-x asm5 -k 19 -w 19` is byte-identical to `-x asm5`** (k=19, w=19 are the minimap2
   2.31 defaults). This "ensemble member" was excluded as a duplicate; keeping it would
   have inflated agreement with zero added information.
6. The canonical-k-mer/hash-sampling machinery was validated against brute force
   (0/180 mismatches, correct N-masking, sample fraction 0.0834 vs target 0.0833).

### Outcomes (two, not one)
- **Outcome A** — a **documented three-term subset** of Prototype 1's hardness rule, with
  thresholds taken unchanged from it and *not* tuned here: MAPQ = 0 **or** s2/s1 ≥ 0.5
  **or** unplaced. Base rate 3.695% (22,402 / 606,289).

  Prototype 1's `xr_hard` label is a **five**-term disjunction: those three plus
  `score_margin < 0.02` and `cov_primary < 0.90`. Both omitted terms are properties of a
  *gene probe*, not of a genomic interval, and neither transfers to a 10 kb bin:
  - `cov_primary` is the fraction of the extracted probe covered by its primary alignment.
    A bin has no probe — it is *defined* by the alignment covering it — so the analogous
    "placement incomplete" condition is `unplaced`, which we **do** include.
  - `score_margin` is built from `AS` scores across competing records for one probe.
    Default-mode PAF carries no `AS` tag (tag inventory over 20,347 records: `cm`, `dv`,
    `rl`, `s1`, `s2`, `tp` only), so it is not computable in the mode we chose for the
    ratio. It **is** computable under Prototype 1's `-c` flag set, which we ran — so this
    is a consequence of our mode choice, not an intrinsic obstacle.

  Describing this subset as Prototype 1's rule "verbatim" would be wrong. It is that rule
  restricted to three terms, evaluated in a different alignment mode, on queries three
  orders of magnitude longer. **We measured what that costs** rather than asserting it was
  immaterial: re-deriving the label under Prototype 1's exact flags on the maternal
  haplotype (`results_mode_robustness.json`) gives 84.15% label agreement but a base rate
  of 18.97% against 3.36%, and the k-mer-only predictor falls from AUC 0.979 [0.978, 0.980]
  to 0.678 [0.673, 0.683] (n_test=140,710). **This is the single largest sensitivity in the
  track and it is not a small effect**: the label built on whole-contig `-c` alignments marks
  nearly a fifth of the genome unreliable, and 99.6% of the 44,331 bins it newly flags carry
  MAPQ 60 — a confidently-placed bin called ambiguous — with median `-c` ratio 0.917 against
  0.014 in default mode. We regard the 18.97% rate as implausible on that evidence, but the
  controlled 400 kb experiment above shows the difference is **not** explained by query
  length, and we have not isolated a sufficient cause. Outcome B, which is independent of
  `s2/s1` entirely, is the more trustworthy of the two outcomes for exactly this reason, and
  every headline conclusion is reported against both.
- **Outcome B** — the three independent aligners (minimap2, HPRC winnowmap 2.03, HPRC
  minigraph-cactus chains) do not all place the bin at the same CHM13 locus (±100 kb).
  Base rate 4.739% (28,730 / 600,924). This is an *observed* alignment failure and is
  derived from tools the features never see.

Outcome A is partly circular (it is the aligner's own self-report of ambiguity, and
repeat content is upstream of both it and our features); Outcome B is not. Results agree
across both, which is why both are reported.

### Held-out split
Chromosome-level and pre-registered by parity: **train = odd autosomes**, **test = even
autosomes + chrX**. Both haplotypes of a chromosome go to the same side — the two
haplotypes of chr7 are homologous sequence and must not straddle the split. Random
interval splits would leak through spatial correlation between adjacent bins.
Test set: 282,555 bins / 7,650 positive (Outcome A); 280,513 / 10,663 (Outcome B).

## Step 1 — Signal inventory (what exists, reference-free)

| Signal | Available | Single-signal AUC (Outcome B, held out) |
|---|---|---|
| (e) assembly 21-mer multiplicity | yes, computed here | **0.991** (0.990–0.992) |
| (b) cenSat annotation on assembly coords | yes, HPRC-shipped | 0.947 (0.944–0.949) |
| (a) haplotype concordance | yes, computed here | 0.897 (0.893–0.901) |
| (c) contig structure | yes, HPRC-shipped | 0.722 (0.718–0.726) |
| (b) segdup annotation on assembly coords | yes, HPRC-shipped | 0.570 (0.567–0.574) |
| (d) hifiasm v0.14 lowQ, lifted | **yes** — 99.6% of query bp lift at MAPQ ≥ 30 | 0.550 (0.547–0.552) |

**Signal (d) is usable, contrary to expectation.** The v0.14 lowQ intervals are on the
older assembly's coordinates, but the v0.14 GFA is retrievable and the lift is clean: we
streamed the 3.1 GB GFA over HTTPS keeping only the 427/522 contigs carrying a lowQ
interval, aligned them to release2, and projected the intervals through the exact CIGAR.
99.15% of release2 bins are in territory the old assembly can address. Bins carrying
lifted lowQ have P(unreliable) = 0.0867 (Wilson 95% CI 0.0752–0.0999, n=2,006) versus
0.0325 (0.0321–0.0330, n=599,168) elsewhere in liftable territory — a risk ratio of
**2.67 (95% CI 2.31–3.08)**. The signal is real but weak, and it adds nothing on top of
the others (AUC 0.991 → 0.991 when dropped).

**Haplotype concordance works as designed but is not the strongest signal.** 7.47% of
bins place non-reciprocally between the two independently assembled haplotypes.
P(unreliable | non-reciprocal) = 0.334 (0.330–0.339, n=45,295) versus 0.0129
(0.0126–0.0132, n=560,994) — a ~26-fold enrichment. The brief anticipated this would be
the strongest reference-free signal; measured, it is third, behind assembly k-mer
multiplicity and cenSat annotation.

## Step 2 — Predictor, honestly evaluated

| Predictor | Outcome A AUC | Outcome B AUC | Outcome B PR-AUC |
|---|---|---|---|
| All 21 reference-free features | 0.985 (0.985–0.985) | 0.991 (0.990–0.991) | 0.711 |
| **Assembly k-mer multiplicity alone (2 features)** | 0.982 (0.981–0.983) | **0.991 (0.990–0.992)** | **0.820** |
| HPRC annotation only (10 features, no compute) | 0.972 (0.971–0.973) | 0.971 (0.970–0.973) | 0.559 |
| Haplotype concordance alone | 0.949 (0.947–0.951) | 0.897 (0.893–0.901) | 0.545 |
| *Baseline (i)*: segdup annotation alone | 0.597 (0.592–0.602) | 0.570 (0.567–0.574) | 0.063 |
| *Baseline (ii)*: Prototype 1 reference-side risk | 0.470 (0.469–0.471) | — | 0.027 |

Both baselines are cleared by a wide margin. Every single-signal AUC is on held-out
chromosomes with a bootstrap CI over 200 resamples.

**Every signal is redundant with the others.** Leave-one-group-out costs at most 0.011
AUC (Outcome A) and 0.008 AUC (Outcome B) for *any* group. This is the honest
interpretation of the ablation: the signals are not complementary, they are five noisy
measurements of the same underlying quantity — local sequence repetitiveness. A reader
should take the two-feature k-mer model, not the 21-feature one.

### The predictor is miscalibrated in BOTH directions (negative result)
Isotonic calibration fitted on training chromosomes only does **not** transfer, and the
error is **bidirectional — predominantly under-confident, not over-confident**. Of the 9
non-degenerate reliability bins for Outcome A (excluding the near-zero bin holding 270,509
of 282,555 test bins), **6 lie above the diagonal and 3 below**; for Outcome B it is 6 above
and 4 below. The largest single error is an *under*-estimate, not an over-estimate:

| Outcome | worst under-confidence | worst over-confidence |
|---|---|---|
| A | predicted 0.012 → observed 0.621 (n=1,459), a 52× underestimate | predicted 0.953 → observed 0.461 (n=3,361) |
| B | predicted 0.314 → observed 0.615 (n=3,099) | predicted 0.865 → observed 0.614 (n=2,358) |

The pattern is a compressed, non-monotone mapping rather than a uniform confidence bias:
low predicted risk badly understates true risk while the very top of the range overstates
it. An earlier draft of this report and of Figure 1 described the predictor as
"systematically overconfident", which captured only the top bins and contradicted the
majority of the panel's own points; that characterisation is withdrawn.

ECE = 0.021 (Outcome A) and 0.013 (Outcome B) on fixed bins spaced to resolve the
rare-event regime. ECE is binning-dependent and is also **direction-blind** — it cannot
distinguish these two failure modes, which is why the signed reliability diagram is the
reported result and the ECE is secondary. Equal-count deciles on this skewed score collapse
to 2–3 distinct edges and would have reported ECE 0.007/0.001, which would have been
misleading. The binning is stated so the number can be reproduced. The practical
consequence is unchanged and, if anything, stronger: the score **ranks** well and must not
be consumed as a probability in either direction.

### Prototype 1's baseline fails for a specific, informative reason
Projected genome-wide, P1 risk gives AUC 0.470 — below chance. But this is not a defect
in P1: only **25 of 105,203** genic test bins are positive under Outcome A. RefSeq-Select
gene bodies almost never fall in alignment-hostile territory, so a gene-level score has
almost no positives to rank, and 62.8% of the genome is outside its coverage entirely.
Restricted to genic bins P1 achieves AUC 0.972 (95% CI 0.911–0.997, n=25 positives — the
CI is wide and the comparison is weak). **The finding is about scope, not quality**: a
gene-body-indexed risk table cannot answer "is THIS locus reliable?" for the ~63% of an
assembly that is not a RefSeq-Select gene body, which is exactly where the failures are.

## Step 3 — EnsembleTriage exchangeability: Prototype 2's prediction is not reproduced

Prototype 2 predicted that cross-tool ensemble agreement would **not** be calibrated
because the members are not exchangeable. Tested directly, with ensemble size, held-out
construction, outcome definition and bin set all matched:

| Ensemble | Members | AUC (mean, range) | max ECE | n test |
|---|---|---|---|---|
| Within minimap2, 3 members | asm5/asm10/asm20 | 0.639 (0.551–0.702) | 0.010 | 138,195 |
| **Cross-tool, 3 members** | minimap2 + winnowmap + cactus | **0.906 (0.821–0.960)** | 0.011 | 137,969 |
| Within minimap2, 4 members | + `-r 500` | 0.896 (0.749–0.993) | 0.005 | 138,065 |
| Cross-tool, 4 members | + asm20 | 0.941 (0.854–0.983) | 0.008 | 137,646 |

**The cross-tool ensemble is better, not worse, and both are well calibrated.** At matched
3-member size the non-exchangeable ensemble beats the exchangeable one by 0.27 AUC. ECE
never exceeds 0.011 in either family.

The mechanism is visible in the risk ratios rather than the AUC. Cross-tool disagreement
flags 2.11% of bins at PPV 0.674 and catches **81.9%** of bins where the held-out member
is wrong (mean risk ratio 324, range of per-holdout CIs 100–639). Within-minimap2
disagreement flags 0.74% of bins at PPV 0.135 and catches only **28.5%** (mean risk ratio
54). Parameter variants of one aligner agree with each other *even when all of them are
wrong*, so their agreement cannot see the failure. Members that are too similar produce a
score that is calibrated and useless.

**This does not refute Prototype 2's principle** — exchangeability is still a precondition
for treating ensemble agreement as a probability, and Prototype 2 measured a real
worse-than-chance collapse on MUMmer4/show-diff. What it shows is that
non-exchangeability is not *sufficient* to break an ensemble: minimap2, winnowmap and
minigraph-cactus are algorithmically different but all solve the same well-posed problem
and fail on the same loci, so their disagreement is informative. The failure mode
Prototype 2 found is specific to a member whose *output semantics* differ
(show-diff reports difference intervals, not placements), not to algorithmic diversity as
such. Diversity among comparable-output tools helps; incomparable output hurts.

## Step 4 — Cost

Measured single-writer with nothing else running, anchored to one default minimap2 asm5
run of one whole haplotype against CHM13 = **542.3 s** (index built inline, 10 threads).

| Component | Wall time | × anchor | Outcome B AUC |
|---|---|---|---|
| HPRC-shipped annotation only | 2.0 s | **0.004×** | 0.971 |
| Haplotype concordance (1 extra alignment) | 516.4 s | 0.95× | 0.897 |
| Assembly 21-mer multiplicity | 1160.2 s | 2.14× | 0.991 |
| k-mer + annotation | 1162.2 s | 2.14× | 0.992 |
| Full 21-feature predictor | 1679.9 s | 3.10× | 0.991 |
| Within-minimap2 4-member ensemble | — | 4× | 0.896 |
| Cross-tool 3-member ensemble (if run yourself) | — | 3× | 0.906 |

The reference-free predictor at 2.14× beats both ensembles at 3–4× on the same held-out
data, and the free annotation tier gets within 0.02 AUC of it for 0.2% of the cost. Note
that in practice the cross-tool ensemble is nearly free for an HPRC consumer, because
HPRC ships the winnowmap BAMs and the cactus chains — the 3× figure is what it costs to
*produce* them, not to *use* them.

## Limitations

- **One sample, one reference.** All numbers are NA19240 → CHM13v2.0. Nothing here
  establishes transfer to another individual, another population, or another reference.
- **Outcome A is partly circular.** It is the aligner's own ambiguity self-report, and
  repeat content is causally upstream of both it and the k-mer feature. Outcome B was
  added for this reason and agrees, but Outcome B is also not ground truth — it is
  three-way tool disagreement, and all three tools could be wrong together.
- **No truth set.** We never observe whether the alignment is *correct*, only whether it
  is ambiguous or contested. A locus all three tools place identically and wrongly is
  scored reliable by construction.
- **10 kb bins.** Chosen a priori for tractability; not optimised, and the right
  resolution for a variant-level decision is smaller.
- **NA19240 is female**: zero chrY sequence in either haplotype, so the chrY ampliconic
  loci (CDY1, DAZ3/DAZ4, BPY2) were **not tested**, rather than tested and found clean.
  chrX is present (30,892 bins) and is in the held-out set.
- **Contig breaks are rare in this near-T2T assembly** (median distance to a break or
  contig end 19.6 Mb; only 0.56% of bins within 100 kb of one). Contig structure is
  therefore a weak signal *here*; on a fragmented draft assembly it would likely matter
  much more, and our AUC 0.722 for that signal group should not be generalised.
- **The k-mer feature uses a 1/12 hash sample of k-mer space** (matching Prototype 1), not
  the complete k-mer set. Multiplicity estimates are consequently noisy in short bins.
- **Cost timings for the parameter sweep were contended** — two job queues overlapped for
  part of the run, so per-setting sweep times in `logs/timings.txt` are not clean. The
  Step-4 table above was re-measured single-writer and is the number to quote; ensemble
  costs are stated as run-count multiples of the clean anchor rather than as measured
  wall times.
- **Calibration does not transfer across chromosomes**, so the exported `risk_reffree_cal`
  column should be read as a rank, not a probability.
- **Outcome A is a three-term subset of Prototype 1's five-term `xr_hard` rule, evaluated
  in a different alignment mode on far longer queries — and this is the track's largest
  single sensitivity.** Prototype 1 ran `-c -N 50 -p 0.05 --secondary=yes` and obtained
  both `s2/s1` and the `AS`-derived `score_margin` from that one alignment; we used default
  mode, where the ratio is bounded but `AS` is absent. Re-deriving the label under
  Prototype 1's exact flags gives 84.15% agreement but a base rate of 18.97% versus 3.36%,
  and k-mer-only AUC falls 0.979 → 0.678 (n_test=140,710). A controlled experiment — 389
  randomly placed 400 kb windows, Prototype 1's own probe scale, aligned under both flag sets
  — shows the divergence is **not** a query-length effect: median s2/s1 is 0.0022 (default)
  versus 0.0023 (P1 flags). (Those windows do **not** reproduce Prototype 1's realised ratio
  distribution — our means of 0.096/0.118 are 2.1–2.6× its 0.046 — so matching probe length is
  not sufficient; see Design point 3.) On
  whole-contig queries, 99.6% of the 44,331 newly flagged bins carry MAPQ 60 with median `-c`
  ratio 0.917 versus 0.014 default, so the `-c` ratio marks confidently-placed bins ambiguous
  there. **We identified this behaviour but did not isolate a sufficient cause**, and cannot
  prove the 0.5 cut identifies the same phenomenon across query units. Outcome A should be
  read as one defensible operationalisation among several, not as the canonical label, and
  Outcome B (independent of `s2/s1` entirely) is the more trustworthy of the two.
- **The reported ECE is direction-blind.** It cannot distinguish under- from
  over-confidence, and the miscalibration here is predominantly *under*-confidence at low
  predicted risk. Any downstream use of the calibration numbers should read the signed
  reliability diagram, not the scalar.

## Negative results

1. Isotonic calibration fitted on training chromosomes does not transfer to held-out
   chromosomes, and the failure is BIDIRECTIONAL and predominantly UNDER-confident: of 9
   non-degenerate reliability bins for Outcome A, 6 lie above the diagonal and 3 below, with
   the worst error a 52x UNDER-estimate (predicted 0.012, observed 0.621, n=1,459) rather
   than the top-bin over-estimate (predicted 0.953, observed 0.461, n=3,361). The predictor
   ranks but is not a probability in either direction.
2. Prototype 2's exchangeability prediction is not reproduced: the non-exchangeable
   cross-tool ensemble outperforms the exchangeable within-minimap2 family by 0.27 AUC at
   matched size, and both stay well calibrated (ECE ≤ 0.011).
3. Segdup annotation computed on the assembly is nearly uninformative at 10 kb resolution
   (AUC 0.570–0.597) despite being conceptually the right predictor. Self-similarity
   annotation is too coarse; k-mer multiplicity measures the same property far better.
4. Feature combination buys essentially nothing: no signal group is worth more than 0.011
   AUC on top of the others, and the two-feature k-mer model beats the 21-feature model
   on PR-AUC.
5. Haplotype concordance, predicted by the brief to be the strongest reference-free
   signal, is third (AUC 0.897 vs 0.991 for k-mer multiplicity) and costs 0.95× an
   alignment run to obtain, versus 0.004× for annotation that scores 0.971.
6. Prototype 1's gene-indexed risk cannot be evaluated genome-wide (AUC 0.470) because
   RefSeq-Select gene bodies contain only 25 positives in 105,203 genic test bins.
7. Our own Outcome A does not survive a change of alignment mode: re-deriving it under
   Prototype 1's exact `-c` flag set drops k-mer-only AUC from 0.979 to 0.678 and inflates
   the base rate from 3.36% to 18.97% (84.15% label agreement, n_test=140,710). Outcome B is
   unaffected and carries the same conclusions, which is why both were reported; had only
   Outcome A been used, the headline AUC would have been mode-dependent and the track's
   central claim unsafe.
8. Our own first explanation for that mode sensitivity was wrong, and the experiment that
   refuted it is reported rather than dropped. We initially attributed the divergence to
   query length, citing a span-stratified table; but span is not query length (90.8% of
   whole-contig primaries have spans <= 400 kb), and the table pointed the opposite way to the
   claim. A controlled test at Prototype 1's own probe scale - 389 randomly placed 400 kb
   windows, both flag sets - shows mode is nearly irrelevant there (median s2/s1 0.0022 vs
   0.0023, frac >= 0.5 of 0.085 vs 0.098). Those windows do NOT reproduce Prototype 1's realised
   ratio distribution either — our means of 0.096/0.118 are 2.1-2.6x its 0.046 — so matching probe
   length is not sufficient to recover its regime, and no agreement with it is claimed.
   The whole-contig behaviour is characterised (99.6% of 44,331 newly flagged bins have
   MAPQ 60 with median -c ratio 0.917 vs 0.014 default) but its sufficient cause is NOT
   established, and no explanatory claim is made.

## Artifacts

- `reffree_risk_bins.parquet` — 604,196 bins × 34 columns: all reference-free features,
  the reference-derived outcomes, and two-fold cross-fitted out-of-fold risk scores.
- `reffree_risk_na19240.bed` — genome-wide risk track on NA19240's own coordinates
  (BED, 0-based half-open; score = 1000 × calibrated risk).
- `reffree_highrisk_bins.csv` — 10,091 bins with risk > 0.5.
- `results_mode_robustness.json` — alignment-mode sensitivity of every headline number.
- `all_metrics.csv` — 87 rows: every metric reported here with n, CI and base rate.
- `per_chromosome_summary.csv` — 46 haplotype × chromosome rows with Wilson intervals.
