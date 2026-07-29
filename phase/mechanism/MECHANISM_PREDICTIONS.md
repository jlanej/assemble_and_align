# Mechanism predictions, registered before measurement

These were written into `mech.py` before the corresponding statistics were computed, so that the
discriminating quantity for each mechanism was fixed in advance rather than chosen after seeing the
data. Verdicts and the tests that produced them are in `mechanism_tests.csv`.

A note on the accumulation verdict before the table: the MSD exponent excludes the directed-drift
value of 2.0 in HOR (1.2124 [1.1127, 1.2801], n=11 intervals) **and** excludes the unbiased-walk
value of 1.0. No family's CI contains 1.0 — HSat3 is 1.7519 [1.6269, 1.8730] (n=9), and the
single-interval values are HSat1A 1.7192, monomeric alpha-satellite 0.9953, HSat2 0.3610. We
therefore report the offset as super-diffusive but sub-ballistic and do **not** name it a random
walk; the earlier phrasing overstated what the exponents support.

| # | Mechanism | Quantitative prediction | Discriminating statistic | Verdict |
|---|-----------|------------------------|--------------------------|---------|
| M1 | Unequal crossing over between misaligned monomers | Register increments are whole-monomer steps; wrapped inter-copy shift also lands on the monomer lattice | fraction of non-zero increments within ±9% of a monomer multiple, vs matched null 0.186 | **SUPPORTED** — 1.0000 [1.0000, 1.0000], n=8 HOR intervals / 388 increments |
| M2 | Gene conversion patches | Local high identity with sharp boundaries and **no** systematic phase relationship | alias test: is the wrapped shift predicted by independently integrated local drift? | **EXCLUDED for long-unit families** — a phase relationship exists and is predictable (HOR 0.4582 [0.4418, 0.4747] vs null 0.04) |
| M3 | Higher-order-unit insertion/deletion | Increments concentrated at multiples of the **HOR period**, not the monomer | same lattice test at HOR-period spacing | **EXCLUDED as the dominant step** — 0.5742 [0.3469, 0.9429] vs monomer 1.0000 |
| M4 | Independent expansions from different founder phases | A **small number** of discrete phase classes; wrapped phase multimodal with k>1 well-separated modes beating uniform and unimodal by BIC | von Mises mixture BIC with the ceiling raised from k=4 to 6 and 8 | **NOT SUPPORTED** — best_k rose with the ceiling in 4/5 intervals: a continuum, not k classes |

## Additional prediction added during the work, and why

The parent's decisive test reported that the required shift is scattered in sign and magnitude and
concluded that the offset does not accumulate. Before extending that conclusion we registered a
competing prediction, because the shift search is bounded to ±one period and therefore returns the
cumulative offset **wrapped**:

> If the wrapped shift is an aliased cumulative quantity, then the offset obtained by independently
> integrating local one-unit increments, folded modulo the period, must **predict** the directly
> measured wrapped shift. If phase is genuinely arbitrary per copy, the residual between the two
> will be uniform on (−P/2, +P/2].

This is the alias test. It is a genuine prediction rather than a fit: the integration uses only
adjacent-unit comparisons, while the wrapped shift is measured between copies up to hundreds of
units apart, so there is no shared quantity to make them agree by construction.

## What cannot be distinguished

- **Gene conversion in the short-period families (HSat1A, HSat3).** The alias test fails there
  (ratio 1.31× and 0.94×), so we cannot recover a register at all, and we therefore cannot say
  whether increments in those families are monomer-like, conversion-like, or undefined. These are
  reported as a separate, unattributed bin and are **not** redistributed into the supported
  mechanisms.
- **The relative contribution of gene conversion vs unequal crossing over in long-unit families.**
  Both produce monomer-integral changes (PMID 27510565 attributes HOR length variants to
  "unequal crossing over and/or gene conversion"), so the whole-monomer lattice supports the class
  but does not separate the two members of it.
- **Direction of causation between register and homogenisation.** We measure geometry, not history.
