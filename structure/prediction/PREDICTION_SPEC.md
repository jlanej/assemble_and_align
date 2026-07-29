# PREDICTION_SPEC.md — pre-registration for the structural-predictor comparison

**Track:** Does intrinsic structural geometry predict alignment failure better than anything else?
**Status:** written and frozen BEFORE any model was fitted. Feature *definitions* were prototyped
on exactly two exemplar windows (chr13:5,800,000-5,810,000 satellite; chr5:114,930,000-114,940,000
unique) to verify that the code runs and that a size-independent statistic behaves as expected on a
known-diagonal control. No label was consulted, no model was fitted, and no threshold was chosen
before this document was written.

---

## 1. The question, and why it needs asking

Every prior phase of this programme described the degenerate regions of T2T-CHM13v2.0
**extrinsically** — by how alignment tools fail on them. The current phase describes them
**intrinsically**, as sequence geometry. A structural description is scientifically load-bearing
only if it explains something the existing descriptions do not. This track is the test of that.

The comparison is deliberately unfair to the new features, because the incumbent is already
excellent: the prior phase reached **held-out AUC 0.9881** for the tied set using canonical 31-mer
multiplicity from a FracMinHash sketch, and **AUC 0.971** for annotation-only features at 0.0036x
the cost of one alignment run.

## 2. Pre-registered expectation (the honest prior)

**I expect structural features to add nothing, or nearly nothing, to k-mer multiplicity on the
binary degeneracy label.** The ceiling is 0.9881; the residual headroom is 0.0119 of AUC. I
further expect this for a specific mechanistic reason: both k-mer multiplicity and my structural
features are computed from the same underlying object — the window's k-mer content — so they are
not independent measurements. A null result on the primary task is the *modal* expected outcome
and will be reported as the headline finding if observed.

The pre-registered place where structure *might* win is the **secondary tasks** (§6), which ask
questions a scalar multiplicity count is not equipped to answer: *how many* near-optimal
placements exist, and whether the competitor is *on another chromosome*.

## 3. Feature sets

All feature sets are computed on the same 10-kb windows as `degeneracy_windows.parquet`
(n = 305,492; CHM13v2.0; BED 0-based half-open — verified against `samtools faidx` 1-based
inclusive conversion before extraction).

**(A) ANNOTATION-ONLY** — `segdup_cov`, `sat_cov`, `censat_cov`, and one-hot `context`
(unique / satellite / centromeric / segdup / mixed_repeat). Source: existing columns. This is the
cheap incumbent baseline.

**(B) K-MER MULTIPLICITY** — `kmer_mult_median_sketch`, `kmer_frac_ge2_sketch`,
`self_kmer_frac_exact`, `longest_nonuniq_run_exact`, `kmer_p95_exceed`. Source: existing columns,
i.e. the *same* features the prior phase used to reach 0.9881. Reproducing that number is a
positive control on my pipeline; a large discrepancy means my harness is wrong, not that the prior
result was.

**(C) STRUCTURAL (new, this track)** — features from the self-comparison geometry of each
window, at k = 31 (specific) and k = 16 (permissive). *Correction, added post hoc: this section
originally stated "60 features". The realised set is **80 features** (the count grew when the
shift-identity statistics of Amendment 2 and the Amendment 1 separation features were folded into
the same extraction pass). The number 60 was an estimate written before the extractor was final and
was never a pre-registered constraint on set size; it is corrected here rather than silently.*
Grouped:
  - *Box-counting dimension of the self-match point set*: `Dbox_full`, `Dbox_off`, `Dbox_rc` with
    their fit r^2. Computed **exactly** on the full match point set without enumerating pairs, via
    a sparse incidence product; validated to be bit-identical to the user's
    `dot_plot.compute_dotplot` match set (forward 3220/3220, reverse 166/166 pairs on a 3-kb
    probe) and box counts identical to counting the enumerated point set (eps = 10/50/200).
  - *Off-diagonal occupancy*: `offdiag_dens`, `rc_dens`, `lacunarity`. Exactly 0 for unique
    sequence by construction, which is the intended behaviour.
  - *Offset (autocorrelation) spectrum* of exact k-mer self-matches at lags 1..2000:
    `offrate_mean`, `period1`, `amp1`, `peak_prom`, `n_harmonics`, `offset_entropy`, `offdecay`.
  - *Hierarchy bands*, fixed a priori from known satellite biology, NOT tuned: monomer band
    100-400 bp (alpha-satellite monomer ~171 bp), higher-order-repeat band 400-2000 bp.
    `mono_period/amp/prom`, `hor_period/amp/prom`, `hier_ratio`.
  - *Long-range base-level scaling*: DFA-1 exponent `dfa_alpha` on the purine/pyrimidine walk over
    scales 8-1000 bp, and spectral exponent `spec_beta` over periods 10-2000 bp, each with r^2.
  - *Composition and cardinality controls*: `gc`, `n_frac`, `distinct_frac`, `kmer_entropy`.

**(D) COMBINED** — A ∪ B ∪ C.

## 4. Size-independence and the cardinality confound — a binding constraint

The parent's tile-size control established that raw mean tile Jaccard rises 11.5x from 1 kb to
20 kb but *falls by about half* under fixed k-mer cardinality (m = 200), i.e. the apparent
power-law growth is substantially a set-size artefact. That result binds this track in two ways,
both pre-registered here:

1. **All structural features are computed on fixed 10-kb windows**, so tile length is constant by
   construction and cannot drive any contrast between windows.
2. **Set cardinality can still vary between windows of equal length** and is the residual version
   of the same confound. I therefore pre-declare `distinct_frac` (distinct canonical k-mers per
   valid position) as an explicit **cardinality proxy** and pre-register two audits:
   - report the rank correlation of every structural feature with `distinct_frac`, and
   - refit set (C) with all cardinality-proxy features **removed** (`distinct_frac`,
     `kmer_entropy`, `max_mult`, `mult_median`, `selfrep_frac`) and report that AUC too.
   If (C)'s performance survives only with the cardinality proxies in it, the honest conclusion is
   that (C) is k-mer multiplicity in disguise, and it will be reported as such.

I also pre-register that a structural feature whose top-importance ranking is carried by
`distinct_frac`, `max_mult` or `mult_median` is **not** a novel structural result, because those are
cardinality/multiplicity statistics rather than geometry.

## 5. Primary task, split, and success criterion

**Outcome (primary):** `degeneracy_class == "IRREDUCIBLE"` (11,418 / 305,492 positive).
**Secondary binary outcomes:** `score_degenerate`; `trichotomy != "CONFIDENT"`.

**Split:** by chromosome, fit on **odd** autosomes (chr1..chr21 odd; n = 148,229), test on **even**
autosomes (chr2..chr22 even; n = 141,837), matching the prior phase exactly so the numbers are
comparable. chrX (n = 15,426) is held out entirely as a third, never-fitted set. No window
contributes to both fit and test.

**Model:** L2-regularised logistic regression on standardised features (median-imputed, with a
missingness indicator for features that are structurally undefined, e.g. `Dbox_off` is undefined
when there are no off-diagonal matches — that undefinedness is itself informative and must be
encoded rather than silently imputed). Regularisation strength selected by cross-validation
**within the odd-chromosome fit set only**, grouped by chromosome. Nothing is tuned on the test set.
A gradient-boosted tree is reported as a secondary model to check that the comparison is not an
artefact of linearity.

**Primary success criterion, stated in advance:** structural features earn their place if
ΔAUC = AUC(D) − AUC(B) on the even-chromosome test set is **≥ +0.005 with a 95% CI excluding 0**
under a paired bootstrap (2,000 resamples, resampled over test windows, identical windows for both
models). ΔAUC < +0.005, or a CI containing 0, is a **null result** and will be reported as the
first sentence of the summary.

**Paired inference:** because both models are evaluated on identical windows, all AUC differences
are tested with a paired bootstrap over the same resampled window indices, and DeLong's test is
reported alongside. Bare pairs of AUCs without an interval on their difference will not be quoted.

## 6. Secondary tasks — where structure may genuinely win

These are the pre-registered places where geometry can beat a scalar count.

1. **Number of near-optimal placements** — `nloc99`, `nloc95` (counts, not binary). Metric:
   Spearman rho and a Poisson-deviance-based pseudo-R^2, plus a calibration plot of predicted vs
   observed mean count by decile. **Domain restriction, stated up front:** these columns are
   populated only for the 31,797 *enumerated* windows, which are strongly enriched for degeneracy
   (27.1% IRREDUCIBLE vs 3.74% genome-wide). Any metric on this subset is a
   **conditional-on-enumeration** estimate and will be labelled as such in text, column name and
   caption. It is NOT a genome-wide count model and will not be quoted as one.
2. **Interchromosomality** — `interchromosomal` (1,537 positive of 31,797 enumerated). The
   pre-registered mechanistic prediction: structure *shared between chromosomes* should predict
   this, and within-window k-mer multiplicity alone should not, because multiplicity is a scalar
   that does not record *where* the copies are. This is the cleanest test in the track.
3. **IRREDUCIBLE vs SCORE_TIED_UNCORROBORATED** — restricted to the 14,863 score-tied windows;
   asks whether structure distinguishes "provably degenerate" from "tied but externally
   untestable".

## 7. Sampling design

Structural features cost ~108 ms/window single-core, i.e. ~9.2 core-hours for all 305,492 windows,
~1 h wall on 10 cores. That is affordable, so **features are computed genome-wide on all windows,
with no sampling and therefore no inverse-probability weighting.** If any window fails extraction
it will be reported as a count, not silently dropped. Should the full run prove infeasible, the
fallback is a chromosome-complete subset (never a degeneracy-enriched subset), and the AUC would be
labelled as pertaining to those chromosomes only.

## 8. Cost accounting

Reported relative to one default `minimap2` assembly-to-reference run = 542.3 s (from
`cost_summary.json`), the programme's standing unit. Annotation-only = 0.0036x, k-mer = 2.14x.
The structural-feature cost will be measured, not estimated, and reported in the same units.

## 9. What would falsify the structural claim

- If (C) alone reaches AUC < 0.90 on held-out chromosomes, structural geometry is a weak predictor
  of degeneracy in absolute terms.
- If (C)'s AUC collapses when cardinality proxies are removed (§4), (C) is multiplicity in
  disguise.
- If ΔAUC(D−B) has a CI containing 0 on all three binary outcomes AND structure fails to beat B on
  interchromosomality, the structural description has **no** predictive value over existing
  alignment-free features, and its value is confined to understanding.

## 9a. AMENDMENT 1 — separation-profile and location-aware features

*Added after the parent reported the fixed-cardinality similarity-vs-separation result, and
**before any model in this track was fitted**. No label was consulted in choosing these features;
they are motivated by a measurement made on a single region (chr13 satellite) plus its control, not
by any association with the outcome.*

The parent established, with a size-independent statistic (fixed cardinality m = 200), that
within the chr13 IRREDUCIBLE satellite run the mean tile Jaccard **does not decay with genomic
separation** from 50 kb out to 4 Mb (0.00645 / 0.00642 / 0.00643; millions of pairs per bin),
after a modest drop over the first ~50 kb. An array with no internal correlation length is one in
which any copy is as good a match as any other — which is a mechanistic reason to expect it to
predict *interchromosomal* competition specifically. Two feature families are therefore added.

**(C1) Within-window separation profile** — from the exact k-mer offset spectrum already computed
at lags 1..2000 bp, adding banded decay slopes and a correlation length:
`offslope_near` (lags 1-200), `offslope_far` (lags 200-2000), `offslope_ratio`,
`corr_len_e` (lag at which the offset rate first falls below 1/e of its near-field maximum —
*amended definition, see Amendment 3 below*),
`far_flatness` = |offslope_far| (a value near 0 is the within-window analogue of the parent's
flat profile). These are ratios and slopes of a rate, so they are size-independent by construction.
Note the honest scope limit: a 10-kb window can only probe separations up to 2 kb, so these test
the *near-field* analogue of a result the parent measured at 50 kb-4 Mb. They are **not** a
within-window confirmation of the Mb-scale flatness and will not be described as one.

**(C2) Location-aware structural sharing** — the within-window features of set (C), like the scalar
k-mer multiplicity of set (B), record *how much* repetition a window contains but not *where* its
copies are. Set (C2) supplies location: each window is reduced to a FracMinHash sketch (k = 16,
scale 1/200) of its canonical k-mers, an inverted index maps each sketch k-mer to the windows and
chromosomes containing it, and each window is scored by how its structure is distributed across the
genome: `n_partner_chrom` (distinct other chromosomes sharing sketch k-mers),
`frac_offchrom` (share-weighted fraction of partners on another chromosome),
`chrom_entropy` (normalised entropy of the partner-chromosome distribution),
`max_offchrom_share`, `n_partner_win`, `partner_sep_median`, `frac_partner_far` (fraction of
same-chromosome partners > 1 Mb away — the genome-scale analogue of the parent's flatness), and
`partner_sep_iqr`.

**Leakage audit, stated in advance.** The (C2) index is built from the CHM13 reference sequence
alone — no aligner, no label, and no test-set outcome. It is however *transductive*: the index sees
sequence from all chromosomes including the test chromosomes. This is legitimate for the intended
use case (a degeneracy track precomputed once per reference, where the whole reference is available
before any alignment is run) but it is **not** the same guarantee as the strictly inductive
chromosome split used for sets A/B/C. I pre-register that (C2) results will be labelled
*transductive* wherever they are quoted, and that the primary A/B/C/D comparison will be reported
both with and without (C2) so the inductive comparison stays clean. Model fitting still uses only
odd-chromosome labels, and evaluation still uses only even-chromosome windows.

**Pre-registered prediction for (C2).** On the interchromosomality task (§6.2), (C2) beats (B) with
ΔAUC ≥ +0.05. On the primary IRREDUCIBLE task, I expect (C2) to add little, for the same reason as
(C): the label is dominated by repeat content, which (B) already measures.

## 9b. AMENDMENT 2 — shift-identity features and the modelled-array flag

*Added after the parent reported that chr13:5,780,001-9,340,000 — the pilot region seeded to all
tracks — is dominated by a MODELLED rDNA array (consecutive 46,970-bp units bit-for-bit identical),
and before the models were fitted.*

Two additions, both of which I independently verified before adopting:
- **`shid_*` features** — the shift-identity profile (fraction of bases with s[i] == s[i+p], swept
  over p, computed exactly by FFT), summarised in a HOR band (100-1000 bp) and a kb band
  (1-5 kb), plus the identity at multiples of the 171-bp alpha-satellite monomer. These join set (C).
- **A per-window `modelled_array` flag**, used ONLY as an audit variable and deliberately kept OUT
  of every predictor set, because it is an artefact indicator rather than a structural feature.

**Pre-registered audit:** a structural feature that fires on bit-identical tandems would look
predictive of IRREDUCIBLE for reasons that are not biology. I therefore pre-register that (i) the
primary comparison will be repeated with all modelled-array windows excluded from **both** fit and
test, and (ii) every structural feature's single-feature AUC for *detecting modelled status* will be
reported alongside its AUC for irreducibility *among artefact-free windows only*. If a feature's
predictive power vanishes once modelled windows are removed, it is an artefact detector and will be
reported as one.

## 9c. AMENDMENT 3 — corrections and definition changes made during execution

Recorded here rather than left as silent discrepancies between spec, code and results.

1. **`corr_len_e` definition changed.** As originally specified (first lag where the offset rate
   falls below 1/e of the *mean* rate over lags 1-20) the statistic was degenerate: on both exemplar
   windows the lag-1 rate itself sat below that mean, so the threshold triggered at lag 1 and the
   feature returned the constant 1.0. The realised definition smooths the profile (11-lag boxcar) and
   measures the first lag below 1/e of the **near-field maximum** over lags 1-50, which gives
   non-degenerate values (satellite 14-16 bp, unique 10 bp). A companion `corr_len_censored` flag
   marks windows where the threshold is never crossed. The change was made to fix a degeneracy, not
   to improve any association with the outcome — no label was consulted — but it is a deviation from
   the frozen text and is logged as one.
2. **Set (C) size** is 80 features, not the 60 estimated in §3 (corrected in place above).
3. **Gradient boosting was run for every feature set and task**, not the reduced subset an
   intended edit was meant to impose (the edit silently failed to apply; the results table
   accordingly carries `*_gb` rows for all 9 sets across all 6 binary tasks). This is *more*
   computation than planned, not less, and does not affect any reported comparison — the secondary
   model was only ever a linearity check — but the discrepancy between the code comment and the
   behaviour is recorded here.
4. **Cross-chromosome sketches were recomputed at k = 31.** The k = 16 sketches specified in
   Amendment 1 proved unusable: 4^16 is the same order as the genome, so chance recurrence linked
   the median window to 22 of 22 chromosomes (only 149 of 4.0M sketch k-mers exceeded the ubiquity
   cap) and every sharing feature saturated. Set (C2) as reported is built from k = 31, scale 1/50.

## 10. Deliverables

`PREDICTION_SPEC.md` (this file), `structural_features.parquet` (per-window features),
`prediction_results.csv` (every model x task x metric with CIs), and three figures.
