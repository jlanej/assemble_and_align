#!/usr/bin/env python
"""
Vectorised / cached expected-spanning-reads computation.

resolvability.p_span calls ReadLengthModel.expected_excess, which integrates the
read-length survival function on a 4000-point grid separately for EVERY locus. Over
19,369 loci x 3 branches x 8 designs that is ~4.6e5 quadratures. The integral
    E[(L - s)+] = int_s^inf S(x) dx
depends only on the required span s, so we evaluate it once on a log-spaced grid of s
per platform and interpolate. The grid is built by CUMULATIVE integration of S from
the top down, which is both faster and more accurate than independent quadratures,
and the result is exact to the grid resolution (checked against the direct integral
in the __main__ block).
"""
import numpy as np
from scipy import stats


_CACHE = {}


def _excess_grid(rl, n=4000):
    key = (getattr(rl, "name", id(rl)), rl.kind, n)
    if key in _CACHE:
        return _CACHE[key]
    if rl.kind == "fixed":
        _CACHE[key] = None
        return None
    hi = float(rl._rv.ppf(1 - 1e-12))
    xs = np.concatenate(([0.0], np.logspace(0, np.log10(hi), n)))
    S = rl._rv.sf(xs)
    # cumulative integral from the top: I(s) = int_s^hi S dx
    seg = 0.5 * (S[1:] + S[:-1]) * np.diff(xs)
    I = np.concatenate((np.cumsum(seg[::-1])[::-1], [0.0]))
    _CACHE[key] = (xs, I, S)
    return _CACHE[key]


def expected_excess_fast(rl, span_required):
    s = np.asarray(span_required, dtype=float)
    if rl.kind == "fixed":
        return np.maximum(0.0, rl.length - s + 1.0)
    xs, I, S = _excess_grid(rl)
    out = np.interp(s, xs, I) + np.interp(s, xs, S)
    return np.where(s >= xs[-1], 0.0, np.maximum(out, 0.0))


def lam_span(rl, coverage, repeat_len, anchor):
    """Expected number of reads spanning `repeat_len` with `anchor` bp unique flank
    on each side, at the given coverage."""
    span_required = np.asarray(repeat_len, float) + 2.0 * np.asarray(anchor, float)
    density = coverage / rl.mean_length
    return density * expected_excess_fast(rl, span_required)


if __name__ == "__main__":
    from resolvability import platform_model, p_span
    for pl in ["hifi_revio", "ont_ul", "ont_r1041_std", "illumina_2x150"]:
        m = platform_model(pl)
        R = np.array([0., 1e3, 1e4, 5e4, 2e5, 1e6])
        a = np.full(R.shape, 5000.)
        fast = lam_span(m, 40, R, a)
        _, slow = p_span(R, m, 40, anchor=5000, k_min=3)
        rel = np.abs(fast - slow) / np.maximum(slow, 1e-12)
        print(f"{pl:16s} max rel err {rel.max():.2e}  lam={np.round(fast,3)}")
