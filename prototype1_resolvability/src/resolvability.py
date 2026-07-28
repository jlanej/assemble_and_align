#!/usr/bin/env python
"""
A-priori per-locus assembly resolvability model.

Central idea
-----------
Whether a locus can be assembled correctly is, to first order, decided BEFORE any
assembly exists: it is set by the interaction between (a) the repeat/duplication
structure of the locus and (b) the read-length distribution and coverage of the
sequencing run. This module makes that interaction explicit and computes, per locus,
the probability that the locus is *resolvable* — i.e. that enough reads span the
ambiguous element with enough anchoring unique sequence for the assembler to
traverse it without collapsing or mis-joining.

Model components
----------------
1. Read-length survival. Given an empirical or parametric read-length distribution,
   S(L) = P(read length >= L) is the fraction of reads long enough to span L bases.
   For long-read platforms a log-normal is a reasonable description of ONT libraries
   and a truncated normal/gamma for PacBio HiFi.

2. Spanning coverage. A repeat of length R needs a read of length >= R + 2*A where A
   is the unique anchor required on each side. The expected number of spanning reads
   is derived from the Lander-Waterman-style relation, where only reads longer than
   the required span contribute, and each contributes (L - R - 2A + 1) valid start
   positions:
       E[spanning] = (N/G) * E[(L - R - 2A + 1)+]
   with N reads over genome length G. We compute this as coverage C = N*E[L]/G times
   the normalized excess-length integral, so the caller supplies coverage directly.

3. Resolution probability. Spanning reads arrive approximately Poisson, so
       P(resolve | R, A) = P(Poisson(E[spanning]) >= k_min)
   with k_min the minimum spanning reads an assembler needs (>=1 for a bare
   traversal; higher for confident haplotype-aware resolution).

4. Paralog / copy-number ambiguity. Spanning alone is not sufficient when several
   near-identical copies exist: reads must also be *assignable* to the correct copy.
   Two paralogous copies at identity p diverge at rate (1-p) per base, so a read of
   length L carries an expected L*(1-p) distinguishing differences. The probability
   that a read carries at least d_min informative differences is
       P(assign | L, p) = P(Binomial(L, 1-p) >= d_min),
   marginalized over the read-length distribution. When the paralog is a perfect
   copy (p -> 1) this goes to zero regardless of read length: that is the
   irreducible-ambiguity regime that no amount of sequencing fixes.

5. Combined per-locus resolvability
       P(resolve) = P(span) * P(assign) ,
   and a risk score = 1 - P(resolve), which is the a-priori quantity we want.

The model is deliberately interpretable rather than fitted: every term is a physical
quantity a lab can change (read length, coverage) or a fixed property of the locus
(repeat length, paralog identity, copy number).
"""
import numpy as np
import pandas as pd
from scipy import stats

# ----------------------------------------------------------------------------
# read-length distributions
# ----------------------------------------------------------------------------

PLATFORMS = {
    # name: (kind, params, nominal per-base accuracy)
    "hifi_revio":      ("lognorm_kb", dict(median_kb=18.0, sigma=0.28), 0.9990),
    "ont_r1041_std":   ("lognorm_kb", dict(median_kb=22.0, sigma=0.95), 0.9950),
    "ont_ul":          ("lognorm_kb", dict(median_kb=55.0, sigma=1.15), 0.9930),
    "ont_duplex":      ("lognorm_kb", dict(median_kb=16.0, sigma=0.75), 0.9995),
    "illumina_2x150":  ("fixed",      dict(length=150.0),               0.9990),
}


class ReadLengthModel:
    """Read-length distribution with survival function and excess-length integral."""

    def __init__(self, kind, params):
        self.kind = kind
        self.params = params
        if kind == "lognorm_kb":
            # median in kb -> scale in bases; sigma is the shape of the lognormal
            self.sigma = params["sigma"]
            self.scale = params["median_kb"] * 1000.0
            self._rv = stats.lognorm(s=self.sigma, scale=self.scale)
        elif kind == "fixed":
            self._rv = None
            self.length = params["length"]
        else:
            raise ValueError(kind)

    @property
    def mean_length(self):
        if self.kind == "fixed":
            return self.length
        return float(self._rv.mean())

    def survival(self, L):
        """P(read length >= L)."""
        L = np.asarray(L, dtype=float)
        if self.kind == "fixed":
            return (L <= self.length).astype(float)
        return self._rv.sf(L)

    def expected_excess(self, span_required, n_grid=4000):
        """E[(L - span_required + 1)+] — expected number of valid start offsets
        per read for spanning `span_required` bases."""
        span_required = np.atleast_1d(np.asarray(span_required, dtype=float))
        if self.kind == "fixed":
            return np.maximum(0.0, self.length - span_required + 1.0)
        out = np.zeros_like(span_required)
        # integrate the survival function: E[(L-s)+] = \int_s^inf S(x) dx
        hi = self._rv.ppf(1 - 1e-9)
        for i, s in enumerate(span_required):
            if not np.isfinite(s) or s >= hi:
                out[i] = 0.0
                continue
            xs = np.linspace(s, hi, n_grid)
            out[i] = np.trapezoid(self._rv.sf(xs), xs) + self._rv.sf(s)
        return out


# ----------------------------------------------------------------------------
# resolvability terms
# ----------------------------------------------------------------------------

def p_span(repeat_len, rl_model, coverage, anchor=5000, k_min=1):
    """Probability that at least k_min reads span a repeat of length `repeat_len`
    with `anchor` bases of unique sequence on each side."""
    span_required = np.asarray(repeat_len, dtype=float) + 2.0 * anchor
    # expected spanning reads: coverage/mean_length gives read start density per base
    density = coverage / rl_model.mean_length
    lam = density * rl_model.expected_excess(span_required)
    return stats.poisson.sf(k_min - 1, np.maximum(lam, 1e-12)), lam


def p_assign(paralog_identity, rl_model, d_min=2, n_quad=48):
    """Probability that a read is assignable to the correct paralogous copy, i.e.
    carries >= d_min positions that distinguish it from the competing copy.
    Marginalized over the read-length distribution."""
    pid = np.asarray(paralog_identity, dtype=float)
    div = np.clip(1.0 - pid, 0.0, 1.0)
    if rl_model.kind == "fixed":
        Ls = np.array([rl_model.length])
        w = np.array([1.0])
    else:
        # Gauss-Legendre style quadrature on the quantile scale
        qs = (np.arange(n_quad) + 0.5) / n_quad
        Ls = rl_model._rv.ppf(qs)
        w = np.full(n_quad, 1.0 / n_quad)
    out = np.zeros_like(div)
    for i, d in enumerate(div):
        if d <= 0:
            out[i] = 0.0          # perfect identity: irreducibly ambiguous
            continue
        # P(Binom(L, d) >= d_min) averaged over L
        pk = stats.binom.sf(d_min - 1, np.maximum(Ls.astype(int), 1), d)
        out[i] = float(np.sum(w * pk))
    return out


def resolvability(repeat_len, paralog_identity, rl_model, coverage,
                  anchor=5000, k_min=1, d_min=2, copy_number=2):
    """Combined per-locus resolvability. `paralog_identity` may be NaN for loci with
    no detected duplication, in which case the assignment term is 1."""
    ps, lam = p_span(repeat_len, rl_model, coverage, anchor=anchor, k_min=k_min)
    pid = np.asarray(paralog_identity, dtype=float)
    pa = np.ones_like(pid)
    has_par = np.isfinite(pid)
    if has_par.any():
        pa[has_par] = p_assign(pid[has_par], rl_model, d_min=d_min)
    # more competing copies make correct assignment harder: a read must be
    # distinguished from every other copy
    cn = np.maximum(np.asarray(copy_number, dtype=float), 1.0)
    pa = pa ** (cn - 1.0)
    p = ps * pa
    return pd.DataFrame({
        "p_span": ps,
        "expected_spanning_reads": lam,
        "p_assign": pa,
        "p_resolve": p,
        "risk": 1.0 - p,
    })


def platform_model(name):
    kind, params, acc = PLATFORMS[name]
    m = ReadLengthModel(kind, params)
    m.name = name
    m.accuracy = acc
    return m


if __name__ == "__main__":
    # sanity demonstration: how repeat length and paralog identity interact
    m = platform_model("ont_ul")
    for R in [1_000, 10_000, 50_000, 200_000, 1_000_000]:
        ps, lam = p_span(np.array([R]), m, coverage=40)
        print(f"repeat {R:>9,}bp  E[spanning]={lam[0]:8.2f}  P(span)={ps[0]:.4f}")
    for pid in [0.90, 0.99, 0.999, 0.9999, 1.0]:
        pa = p_assign(np.array([pid]), m)
        print(f"paralog identity {pid:<7}  P(assign)={pa[0]:.4f}")
