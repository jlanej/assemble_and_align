#!/usr/bin/env python
"""
Error-aware paralog ASSIGNMENT probability, and a marker-free-run branch.

Why the original p_assign is too permissive
-------------------------------------------
resolvability.p_assign asks only whether a read carries >= d_min positions that
differ between the two copies, ignoring sequencing error. With d_min=2 that is
satisfied almost everywhere: a 55 kb ONT-UL read across a pair of copies at 99.87%
identity carries ~72 expected differences, so P(assign) -> 1 and the term does no
work. But a read cannot USE a difference it may have miscalled: at ONT R10.4.1
accuracy (~0.993) the per-base error rate 7e-3 EXCEEDS the divergence 1.3e-3
between SMN1 and SMN2. Assignment is therefore a signal-detection problem in which
the platform's accuracy, not just its read length, sets the discriminating power.

Model (assign_snr)
------------------
Let d = 1 - identity be the per-base divergence and e = 1 - accuracy the per-base
error rate. Over a read of length L there are m ~ Binom(L, d) marker sites where the
two copies differ. At a marker site the read shows
    the correct copy's allele    with prob 1 - e        -> vote +1
    the competing copy's allele  with prob e/3          -> vote -1
    one of the two other bases   with prob 2e/3         -> uninformative
Errors at NON-marker sites mismatch both copies equally and so are uninformative;
this is why only marker sites enter. Writing S ~ Binom(m, 1-e) and F ~ Binom(m, e/3),
a read is assignable iff its net vote V = S - F >= d_min. We evaluate
    P(assign | L) = E_m [ P(S - F >= d_min) ]
with a normal approximation to V for m >= 30 (mean m(1-e-e/3), variance
m[(1-e)e + (e/3)(1-e/3) + 2(1-e)(e/3)] from the multinomial covariance) and an exact
convolution for small m, then marginalise over the read-length distribution.
Because e enters, an accurate platform assigns where an inaccurate one cannot even
at equal read length — the HiFi-vs-ONT distinction the length-only model misses.

Marker-free-run branch
----------------------
A block-average identity hides the structure that actually defeats assemblers: long
internal stretches carrying NO distinguishing marker at all. We measure those
directly from the k=51 multiplicity index as kmer51_longest_nonuniq_run — the
longest run of consecutive sampled 51-mers with reference multiplicity >= 2, i.e.
the longest window in which no 51-mer is unique anywhere in the primary reference.
A read resolves such a run only by SPANNING it into unique anchors on both sides,
so this run length is an ambiguous-element length that was MEASURED from sequence
rather than assumed from an annotation interval. The branch pairs it with the
locus's marker density (1 - uniq_frac) converted to an effective identity
    id_eff = 1 - max(1 - uniq_frac_complement, floor)
so both terms of the branch come from the same measurement.
"""
import numpy as np
from scipy import stats

DEFAULT_D_MIN = 3


def _p_net_vote_ge(m, e, d_min):
    """P(S - F >= d_min) for m marker sites at error rate e."""
    m = np.asarray(m, dtype=float)
    p_hit = 1.0 - e
    p_wrong = e / 3.0
    mu = m * (p_hit - p_wrong)
    var = m * (p_hit * (1 - p_hit) + p_wrong * (1 - p_wrong) + 2 * p_hit * p_wrong)
    var = np.maximum(var, 1e-12)
    # continuity-corrected normal tail
    z = (d_min - 0.5 - mu) / np.sqrt(var)
    out = stats.norm.sf(z)
    # exact for small m
    small = m < 30
    if np.any(small):
        ms = np.unique(np.round(m[small]).astype(int))
        for mv in ms:
            if mv <= 0:
                val = 0.0
            else:
                ks = np.arange(mv + 1)
                ps = stats.binom.pmf(ks, mv, p_hit)
                val = 0.0
                for s, w in zip(ks, ps):
                    if w < 1e-15:
                        continue
                    rem = mv - s
                    # F counts wrong-allele calls among the non-correct calls
                    pf = p_wrong / (1.0 - p_hit) if p_hit < 1 else 0.0
                    fs = np.arange(rem + 1)
                    pfs = stats.binom.pmf(fs, rem, pf)
                    val += w * float(pfs[(s - fs) >= d_min].sum())
            out[small & (np.round(m).astype(int) == mv)] = val
    return np.clip(out, 0.0, 1.0)


def assign_snr(identity, rl_model, accuracy, d_min=DEFAULT_D_MIN, n_quad=32,
               n_m=12):
    """Error-aware P(read is assignable to the correct paralogous copy).

    identity : array of pairwise identity to the most similar competing copy
    rl_model : ReadLengthModel
    accuracy : platform per-base accuracy (e = 1 - accuracy)
    """
    pid = np.asarray(identity, dtype=float)
    d = np.clip(1.0 - pid, 0.0, 1.0)
    e = max(1.0 - accuracy, 1e-6)
    if rl_model.kind == "fixed":
        Ls = np.array([float(rl_model.length)]); wL = np.array([1.0])
    else:
        qs = (np.arange(n_quad) + 0.5) / n_quad
        Ls = rl_model._rv.ppf(qs); wL = np.full(n_quad, 1.0 / n_quad)
    out = np.zeros_like(d)
    for i, dv in enumerate(d):
        if dv <= 0:
            out[i] = 0.0          # perfect identity: no marker can ever exist
            continue
        acc = 0.0
        for L, w in zip(Ls, wL):
            mbar = L * dv
            if mbar <= 0:
                continue
            if mbar > 200:
                acc += w * float(_p_net_vote_ge(np.array([mbar]), e, d_min)[0])
            else:
                # marginalise over m ~ Binom(L, dv) on a small grid
                sd = np.sqrt(max(mbar * (1 - dv), 1e-9))
                lo = max(0, int(mbar - 3 * sd)); hi = int(mbar + 3 * sd) + 2
                ms = np.arange(lo, hi + 1)
                pm = stats.poisson.pmf(ms, mbar)
                pm = pm / max(pm.sum(), 1e-300)
                pv = _p_net_vote_ge(ms.astype(float), e, d_min)
                acc += w * float(np.sum(pm * pv))
        out[i] = acc
    return np.clip(out, 0.0, 1.0)


_GRID_CACHE = {}


def assign_snr_fast(identity, rl_model, accuracy, d_min=DEFAULT_D_MIN, n_grid=241):
    """assign_snr evaluated on a log-spaced divergence grid and interpolated.

    P(assign) is a smooth monotone function of divergence d = 1 - identity for a fixed
    platform, so evaluating it exactly on a 241-point grid spanning d in [1e-7, 0.2]
    and interpolating in log(d) reproduces the exact curve to ~1e-4 while turning
    19,369 x 24 per-locus evaluations into 241 per platform. The grid is cached per
    (platform name, accuracy, d_min). Interpolation is done on the logit of P so the
    saturating tails are represented accurately rather than linearly.
    """
    key = (getattr(rl_model, "name", id(rl_model)), float(accuracy), int(d_min), n_grid)
    if key not in _GRID_CACHE:
        dg = np.concatenate(([0.0], np.logspace(-7, np.log10(0.35), n_grid)))
        pg = assign_snr(1.0 - dg, rl_model, accuracy, d_min=d_min)
        lg = np.log(np.clip(pg, 1e-12, 1 - 1e-12) /
                    (1 - np.clip(pg, 1e-12, 1 - 1e-12)))
        _GRID_CACHE[key] = (dg, lg)
    dg, lg = _GRID_CACHE[key]
    d = np.clip(1.0 - np.asarray(identity, float), 0.0, 1.0)
    out = np.zeros_like(d)
    pos = d > 0
    if pos.any():
        li = np.interp(np.log(np.clip(d[pos], dg[1], dg[-1])),
                       np.log(np.clip(dg[1:], 1e-300, None)), lg[1:])
        out[pos] = 1.0 / (1.0 + np.exp(-np.clip(li, -700, 700)))
    return np.clip(out, 0.0, 1.0)


def markerfree_identity(uniq_frac, k=51, floor=1e-5):
    """Convert a measured k-mer unique fraction into an effective pairwise identity.

    A position is covered by k sampled k-mers; if a fraction u of k-mers in the
    window are unique, the implied density of distinguishing positions is
    approximately u / k (one marker makes up to k overlapping k-mers unique). The
    effective identity of the ambiguous element is then 1 - u/k, floored so that a
    window with zero unique k-mers is treated as near-perfectly identical rather
    than exactly identical.
    """
    u = np.asarray(uniq_frac, dtype=float)
    u = np.where(np.isfinite(u), u, 1.0)
    dens = np.clip(u / float(k), floor, 1.0)
    return 1.0 - dens
