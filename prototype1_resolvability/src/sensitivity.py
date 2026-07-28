#!/usr/bin/env python
"""
Sensitivity of the headline conclusions to the model's input assumptions, and the
formal test of the span-vs-assign asymmetry.

Three questions:

1. SPAN-VS-ASSIGN ASYMMETRY. The inherited claim is that at 40x ONT-UL, spanning
   saturates and paralog ASSIGNMENT becomes the binding constraint. We test this by
   counterfactual ablation on the real loci: for each design compute P(resolve) with
   (a) both terms, (b) the assignment term forced to 1 (perfect assignment, length
   only), (c) the spanning term forced to 1 (infinite read length, accuracy only).
   The gap (b)-(a) is the probability mass lost to assignment; (c)-(a) is the mass
   lost to spanning. Reported over all 19,369 genes and per panel class.

2. READ-LENGTH SENSITIVITY. Every conclusion depends on the assumed (mean, N50). We
   sweep read-N50 from 20 kb to 300 kb at fixed 40x and report how many loci cross
   P(resolve) < 0.5, and separately sweep per-base ACCURACY from 0.99 to 0.9999 at
   fixed length, to show which lever moves the count.

3. PARAMETER SENSITIVITY of the discrimination result: does the AUC against the
   cross-reference label survive changes to k_min, d_min, and the anchor model?
"""
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import resolvability_engine as E
from resolvability import ReadLengthModel
from platforms_calibrated import platform_model_calibrated, lognormal_from_mean_n50
from assign_model import assign_snr_fast
from span_fast import lam_span


def route_decomposition(terms, anchor, platform, coverage):
    """Which ROUTE carries each locus, and what each route achieves alone.

    Under the corrected model a locus is resolved if reads span the element OR reads
    can be tiled across it by marker-based assignment, so making EITHER term perfect
    drives P(resolve) to 1 and a perfect-term ablation is degenerate (it reports the
    same number for both terms). The informative decomposition is instead:
        p_span_route  = P(resolve | only spanning reads count)
        p_tile_route  = P(resolve | only assignment-tiled reads count)
        p_both        = the model's P(resolve) = 1 - (1-span)(1-tile)
    Each locus then falls in one of four regimes, which is the quantity the
    "what is the binding constraint" question is actually asking:
        spanned          span route >= 0.9                (read length suffices)
        assign_rescued   span < 0.9 but tile >= 0.9       (markers do the work)
        both_marginal    both in (0.1, 0.9)               (neither alone suffices)
        unresolvable     both < 0.1                       (no route works)
    """
    rl = platform_model_calibrated(platform)
    out = {}
    for name, (Lc, Ic, Cc) in {"segdup": ("sd_len", "sd_id", "sd_cn"),
                               "tandem": ("st_len", "st_id", "st_cn"),
                               "markerfree": ("mf_len", "mf_id", "mf_cn")}.items():
        L = terms[Lc].values.astype(float); I = terms[Ic].values; CN = terms[Cc].values
        n = len(L); lam_sp = np.full(n, np.inf); pa = np.ones(n)
        nz = L > 0
        if nz.any():
            lam_sp[nz] = lam_span(rl, coverage, L[nz], np.asarray(anchor)[nz])
        hi = nz & np.isfinite(I)
        if hi.any():
            pa[hi] = assign_snr_fast(I[hi], rl, rl.accuracy, d_min=E.D_MIN)
            pa[hi] = pa[hi] ** np.clip(CN[hi] - 1.0, 0.0, None)
        sf = lambda r: stats.poisson.sf(E.K_MIN - 1, np.maximum(r, 1e-12))
        ps = np.where(np.isfinite(lam_sp), sf(np.where(np.isfinite(lam_sp), lam_sp, 0.)), 1.)
        nst = np.where(nz, np.maximum(1.0, L / rl.mean_length), 1.0)
        pt = np.where(nz, np.clip(pa, 0., 1.) ** nst, 0.)
        out[name] = dict(span=ps, tile=pt,
                         both=np.where(np.isfinite(lam_sp), 1 - (1 - ps) * (1 - pt), 1.))
    # limiting branch = lowest combined P(resolve)
    pr = np.vstack([out[b]["both"] for b in E.BRANCHES])
    w = np.argmin(pr, axis=0); rows_i = np.arange(pr.shape[1])
    pick = lambda k: np.vstack([out[b][k] for b in E.BRANCHES])[w, rows_i]
    span, tile, both = pick("span"), pick("tile"), pr.min(axis=0)
    regime = np.full(len(span), "both_marginal", dtype=object)
    regime[span >= 0.9] = "spanned"
    regime[(span < 0.9) & (tile >= 0.9)] = "assign_rescued"
    regime[(span < 0.1) & (tile < 0.1)] = "unresolvable"
    return dict(span=span, tile=tile, both=both, regime=regime,
                branch=np.array(E.BRANCHES)[w])


def ablate(terms, anchor, platform, coverage):
    """P(resolve) with both terms, assignment-perfect, and spanning-perfect."""
    rl = platform_model_calibrated(platform)
    res = {}
    for name, (Lc, Ic, Cc) in {"segdup": ("sd_len", "sd_id", "sd_cn"),
                               "tandem": ("st_len", "st_id", "st_cn"),
                               "markerfree": ("mf_len", "mf_id", "mf_cn")}.items():
        L = terms[Lc].values.astype(float); I = terms[Ic].values; CN = terms[Cc].values
        n = len(L)
        lam_sp = np.full(n, np.inf); pa = np.ones(n)
        nz = L > 0
        if nz.any():
            lam_sp[nz] = lam_span(rl, coverage, L[nz], np.asarray(anchor)[nz])
        hi = nz & np.isfinite(I)
        if hi.any():
            pa[hi] = assign_snr_fast(I[hi], rl, rl.accuracy, d_min=E.D_MIN)
            pa[hi] = pa[hi] ** np.clip(CN[hi] - 1.0, 0.0, None)
        def sf(rate):
            return stats.poisson.sf(E.K_MIN - 1, np.maximum(rate, 1e-12))
        # matches resolvability_engine._branch: span route OR tiled assign route
        psp = np.where(np.isfinite(lam_sp), sf(np.where(np.isfinite(lam_sp), lam_sp, 0.)), 1.)
        nst = np.where(nz, np.maximum(1.0, L / rl.mean_length), 1.0)
        tile = lambda p_a: np.where(nz, np.clip(p_a, 0., 1.) ** nst, 0.)
        both = np.where(np.isfinite(lam_sp), 1 - (1 - psp) * (1 - tile(pa)), 1.)
        # assignment perfect: every read is assignable (pa = 1)
        assign_perfect = np.where(np.isfinite(lam_sp),
                                  1 - (1 - psp) * (1 - tile(np.ones_like(pa))), 1.)
        # spanning perfect: unlimited read length, so every read spans
        span_perfect = np.where(nz, 1.0, 1.0)
        res[name] = dict(both=both, assign_perfect=assign_perfect,
                         span_perfect=span_perfect)
    out = {}
    for key in ["both", "assign_perfect", "span_perfect"]:
        out[key] = np.vstack([res[b][key] for b in E.BRANCHES]).min(axis=0)
    return out


def sweep_n50(terms, anchor, n50s, coverage=40, mean_frac=0.30, accuracy=0.9930):
    """P(resolve) vs read-N50 holding mean = mean_frac * N50 (a UL library scales both)."""
    rows = []
    for n50 in n50s:
        mean = mean_frac * n50
        med, sig = lognormal_from_mean_n50(mean, n50)
        rl = ReadLengthModel("lognorm_kb", dict(median_kb=med / 1000, sigma=sig))
        rl.name = f"sweep_n50_{int(n50)}"; rl.accuracy = accuracy
        p = _eval_with(rl, terms, anchor, coverage)
        rows.append(dict(n50_kb=n50 / 1000, mean_kb=mean / 1000, accuracy=accuracy,
                         mean_p_resolve=float(p.mean()),
                         n_lt50=int((p < 0.5).sum()), n_lt90=int((p < 0.9).sum())))
    return pd.DataFrame(rows)


def sweep_accuracy(terms, anchor, accs, coverage=40, platform="ont_ul"):
    base = platform_model_calibrated(platform)
    rows = []
    for a in accs:
        rl = ReadLengthModel(base.kind, base.params)
        rl.name = f"sweep_acc_{a}"; rl.accuracy = a
        p = _eval_with(rl, terms, anchor, coverage)
        rows.append(dict(accuracy=a, error_rate=1 - a, platform_len=platform,
                         mean_p_resolve=float(p.mean()),
                         n_lt50=int((p < 0.5).sum()), n_lt90=int((p < 0.9).sum())))
    return pd.DataFrame(rows)


def _eval_with(rl, terms, anchor, coverage):
    pr = []
    for Lc, Ic, Cc in [("sd_len", "sd_id", "sd_cn"), ("st_len", "st_id", "st_cn"),
                       ("mf_len", "mf_id", "mf_cn")]:
        L = terms[Lc].values.astype(float); I = terms[Ic].values; CN = terms[Cc].values
        n = len(L); lam_sp = np.full(n, np.inf); pa = np.ones(n)
        nz = L > 0
        if nz.any():
            lam_sp[nz] = lam_span(rl, coverage, L[nz], np.asarray(anchor)[nz])
        hi = nz & np.isfinite(I)
        if hi.any():
            pa[hi] = assign_snr_fast(I[hi], rl, rl.accuracy, d_min=E.D_MIN)
            pa[hi] = pa[hi] ** np.clip(CN[hi] - 1.0, 0.0, None)
        sf2 = lambda r: stats.poisson.sf(E.K_MIN - 1, np.maximum(r, 1e-12))
        psp = np.where(np.isfinite(lam_sp), sf2(np.where(np.isfinite(lam_sp), lam_sp, 0.)), 1.)
        nst = np.where(nz, np.maximum(1.0, L / rl.mean_length), 1.0)
        pt = np.where(nz, np.clip(pa, 0., 1.) ** nst, 0.)
        pr.append(np.where(np.isfinite(lam_sp), 1 - (1 - psp) * (1 - pt), 1.))
    return np.vstack(pr).min(axis=0)


def robustness(gf, terms, anchor, y, platform="ont_ul", coverage=40):
    """AUC against the empirical label under variations of the model's free choices."""
    import copy
    rows = []
    k0, d0, ab0, mi0 = E.K_MIN, E.D_MIN, E.ANCHOR_BASE, E.ANCHOR_MAX_INFLATE
    for kmin in [1, 3, 5]:
        for dmin in [1, 3, 6]:
            for ab, mi in [(2000, 6.0), (5000, 6.0), (10000, 6.0), (5000, 1.0)]:
                E.K_MIN, E.D_MIN = kmin, dmin
                E.ANCHOR_BASE, E.ANCHOR_MAX_INFLATE = ab, mi
                anc = E.effective_anchor(gf["kmer21_uniq_frac"].values, base=ab,
                                         max_inflate=mi)
                r = E.evaluate_design(terms, anc, platform, coverage)
                risk = 1 - r.p_resolve.values
                rows.append(dict(k_min=kmin, d_min=dmin, anchor_base=ab,
                                 anchor_max_inflate=mi,
                                 auc=float(roc_auc_score(y, risk)),
                                 frac_risk_gt50=float((risk > 0.5).mean())))
    E.K_MIN, E.D_MIN, E.ANCHOR_BASE, E.ANCHOR_MAX_INFLATE = k0, d0, ab0, mi0
    return pd.DataFrame(rows)
