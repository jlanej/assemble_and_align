#!/usr/bin/env python
"""
STEP B/C — turn the mechanistic risk into a CALIBRATED probability, and compare it
honestly against the baselines a practitioner would otherwise use.

Calibration
-----------
The mechanistic risk r = 1 - P(resolve) is a physical quantity on [0,1]; it is not a
calibrated probability of the empirical event "this locus is hard". We fit a
two-parameter monotone link
    logit P(hard) = a + b * logit(clip(r))
by maximum likelihood (Platt scaling in logit space). Two parameters and a strictly
monotone map cannot create rank information: ROC AUC of the calibrated score EQUALS
that of the raw mechanistic risk by construction. Calibration therefore changes only
the reliability of the numbers, never the discrimination — which is precisely why the
AUC comparison against a full logistic regression on raw features is a fair test of
how much the mechanism explains.

All reported metrics are OUT-OF-FOLD: 10-fold stratified CV, the link fitted on 9
folds and applied to the held-out fold, so Brier/ECE/reliability are not fitted on the
data they score.

Baselines
---------
  segdup_cov      segmental duplication coverage alone (the field's usual flag)
  is_cmrg         GIAB CMRG membership alone (only for the non-CMRG label)
  logistic_full   L2 logistic regression on the raw annotation feature matrix,
                  standardised, CV-scored out-of-fold — the purely statistical
                  ceiling given the same inputs
  mech_calibrated the calibrated mechanistic model
"""
import numpy as np
import pandas as pd
from scipy import optimize, stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss

EPS = 1e-6


def _logit(p):
    p = np.clip(np.asarray(p, float), EPS, 1 - EPS)
    return np.log(p / (1 - p))


def _sig(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -700, 700)))


def fit_platt(risk, y):
    """MLE of logit P(y=1) = a + b*logit(risk), b unconstrained (monotone if b>0)."""
    z = _logit(risk)
    y = np.asarray(y, float)

    def nll(th):
        p = _sig(th[0] + th[1] * z)
        p = np.clip(p, EPS, 1 - EPS)
        return -np.mean(y * np.log(p) + (1 - y) * np.log(1 - p))

    best, bestv = None, np.inf
    for a0, b0 in [(0.0, 1.0), (-2.0, 1.0), (0.0, 0.3), (-3.0, 2.0)]:
        r = optimize.minimize(nll, [a0, b0], method="L-BFGS-B")
        if r.fun < bestv:
            best, bestv = r.x, r.fun
    return best


def apply_platt(risk, th):
    return _sig(th[0] + th[1] * _logit(risk))


def cv_calibrate(risk, y, n_splits=10, seed=0):
    """Out-of-fold calibrated probabilities."""
    risk = np.asarray(risk, float); y = np.asarray(y).astype(int)
    oof = np.full(len(y), np.nan)
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, te in skf.split(risk.reshape(-1, 1), y):
        th = fit_platt(risk[tr], y[tr])
        oof[te] = apply_platt(risk[te], th)
    return oof, fit_platt(risk, y)


def cv_calibrate_isotonic(risk, y, n_splits=10, seed=0):
    """Out-of-fold ISOTONIC calibration of the mechanistic risk.

    The two-parameter logit link (`cv_calibrate`) is monotone but rigid: it cannot
    reproduce the observed shape, in which P(hard) rises steeply out of the
    no-ambiguous-element mass point and then flattens near 0.8-0.9 instead of
    continuing to 1. Measured on the discriminating subset only, that link is badly
    miscalibrated (see `ece_restricted`); its apparently small overall ECE comes
    entirely from the ~18.6k loci sitting in one well-fitted mass point.

    Isotonic regression is the right calibrator here: it is still a monotone map of
    the mechanistic score — so ROC AUC is unchanged, and the model gains no
    discrimination from calibration — but it is free to take whatever monotone shape
    the data require. Fitted per fold, applied to the held-out fold.
    """
    from sklearn.isotonic import IsotonicRegression
    risk = np.asarray(risk, float); y = np.asarray(y).astype(int)
    oof = np.full(len(y), np.nan)
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, te in skf.split(risk.reshape(-1, 1), y):
        ir = IsotonicRegression(out_of_bounds="clip", y_min=0.0, y_max=1.0)
        ir.fit(risk[tr], y[tr])
        oof[te] = ir.predict(risk[te])
    full = IsotonicRegression(out_of_bounds="clip", y_min=0.0, y_max=1.0).fit(risk, y)
    return oof, full


def ece_restricted(p, y, risk, thresh=1e-6, n_bins=10, min_n=30):
    """ECE computed ONLY on loci with a non-negligible mechanistic risk.

    Overall ECE is dominated by the large, easy, well-fitted mass point at risk ~ 0.
    Restricting to risk > `thresh` reports calibration where the model actually makes
    a non-trivial prediction, which is the number a consumer of the risk score cares
    about. Returns (ece, n) so the sample size is always stated with it.
    """
    p = np.asarray(p, float); y = np.asarray(y, float); risk = np.asarray(risk, float)
    m = np.isfinite(p) & (risk > thresh)
    if m.sum() < min_n:
        return float("nan"), int(m.sum())
    return ece(p[m], y[m], n_bins=n_bins, min_n=max(5, min_n // 3)), int(m.sum())


def cv_logistic(X, y, n_splits=10, seed=0, C=1.0):
    X = np.asarray(X, float); y = np.asarray(y).astype(int)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    oof = np.full(len(y), np.nan)
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, te in skf.split(X, y):
        m = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=4000, C=C, class_weight=None))
        m.fit(X[tr], y[tr])
        oof[te] = m.predict_proba(X[te])[:, 1]
    full = make_pipeline(StandardScaler(),
                         LogisticRegression(max_iter=4000, C=C)).fit(X, y)
    return oof, full


def ece(p, y, n_bins=10, min_n=30):
    """Expected calibration error, using the same mass-point-aware binning as
    `reliability` so the two agree and neither is dominated by ties."""
    r = reliability(p, y, n_bins=n_bins, min_n=min_n)
    if len(r) == 0:
        return float("nan")
    w = r.n.values / r.n.values.sum()
    return float(np.sum(w * np.abs(r.pred_mean.values - r.obs_rate.values)))


def reliability(p, y, n_bins=10, min_n=30):
    """Reliability table with binning that respects mass points in the score.

    The mechanistic risk is exactly (or numerically) zero at every locus with no
    ambiguous element — about 87% of genes. Equal-count quantile bins then produce
    nine bins with identical predicted values, which makes the reliability diagram
    uninterpretable and inflates ECE for a reason that is an artefact of binning
    rather than a property of the model. We therefore bin on the DISTINCT values of
    the predicted probability (rounded to 6 significant figures), merging adjacent
    distinct values until each bin holds at least `min_n` points, and cap the number
    of bins at `n_bins`. A large mass point becomes one honest bin instead of nine
    fake ones.
    """
    p = np.asarray(p, float); y = np.asarray(y, float)
    order = np.argsort(p, kind="mergesort"); p, y = p[order], y[order]
    # Predictions are only meaningful to ~1e-3 in probability, so group at that
    # resolution. Any group holding >= min_n points is a genuine MASS POINT and
    # becomes its own bin; the remaining (continuous) points are then split into
    # equal-count quantile bins so the tail is not collapsed into one bin.
    key = np.round(p, 3)
    edges = np.flatnonzero(np.diff(key) != 0) + 1
    groups = np.split(np.arange(len(p)), edges)
    mass = [g for g in groups if len(g) >= min_n]
    rest = np.concatenate([g for g in groups if len(g) < min_n]) \
        if any(len(g) < min_n for g in groups) else np.array([], int)
    n_free = max(n_bins - len(mass), 1)
    cont = [b for b in np.array_split(rest, n_free) if len(b) > 0] \
        if rest.size else []
    merged = sorted(mass + cont, key=lambda b: p[b].mean())
    rows = []
    for b in merged:
        rows.append(dict(n=len(b), pred_mean=float(p[b].mean()),
                         pred_lo=float(p[b].min()), pred_hi=float(p[b].max()),
                         obs_rate=float(y[b].mean()), obs_n_pos=int(y[b].sum()),
                         obs_lo=float(_beta_lo(y[b].sum(), len(b))),
                         obs_hi=float(_beta_hi(y[b].sum(), len(b)))))
    return pd.DataFrame(rows)


def _beta_lo(k, n, a=0.05):
    return 0.0 if k == 0 else stats.beta.ppf(a / 2, k, n - k + 1)


def _beta_hi(k, n, a=0.05):
    return 1.0 if k == n else stats.beta.ppf(1 - a / 2, k + 1, n - k)


def auc_ci(score, y, n_boot=2000, seed=0):
    """AUC with a bootstrap percentile CI and the DeLong-free Hanley SE for reference."""
    score = np.asarray(score, float); y = np.asarray(y).astype(int)
    ok = np.isfinite(score)
    score, y = score[ok], y[ok]
    a = roc_auc_score(y, score)
    rng = np.random.default_rng(seed)
    n = len(y); idx1 = np.flatnonzero(y == 1); idx0 = np.flatnonzero(y == 0)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        s1 = rng.choice(idx1, idx1.size, replace=True)
        s0 = rng.choice(idx0, idx0.size, replace=True)
        s = np.concatenate([s1, s0])
        boots[i] = roc_auc_score(y[s], score[s])
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return dict(auc=float(a), lo=float(lo), hi=float(hi),
                n=int(n), n_pos=int(idx1.size))


def decile_or(score, y, q=0.10):
    """Odds ratio for the top-q risk stratum vs the rest, with a Woolf 95% CI."""
    score = np.asarray(score, float); y = np.asarray(y).astype(int)
    ok = np.isfinite(score); score, y = score[ok], y[ok]
    thr = np.quantile(score, 1 - q)
    top = score >= thr
    a = int((y[top] == 1).sum()); b = int((y[top] == 0).sum())
    c = int((y[~top] == 1).sum()); d = int((y[~top] == 0).sum())
    ac, bc, cc, dc = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    or_ = (ac * dc) / (bc * cc)
    se = np.sqrt(1 / ac + 1 / bc + 1 / cc + 1 / dc)
    return dict(top_n=a + b, top_pos=a, top_rate=a / max(a + b, 1),
                rest_n=c + d, rest_pos=c, rest_rate=c / max(c + d, 1),
                odds_ratio=float(or_),
                or_lo=float(np.exp(np.log(or_) - 1.96 * se)),
                or_hi=float(np.exp(np.log(or_) + 1.96 * se)),
                enrichment=float((a / max(a + b, 1)) / max(c / max(c + d, 1), 1e-12)))


def evaluate(score, y, name, calibrated=None):
    score = np.asarray(score, float); y = np.asarray(y).astype(int)
    ok = np.isfinite(score)
    s, yy = score[ok], y[ok]
    row = dict(model=name, n=int(ok.sum()), n_pos=int(yy.sum()),
               prevalence=float(yy.mean()))
    row.update({k: v for k, v in auc_ci(s, yy).items()
                if k in ("auc", "lo", "hi")})
    row["auc_lo"] = row.pop("lo"); row["auc_hi"] = row.pop("hi")
    row["pr_auc"] = float(average_precision_score(yy, s))
    row["pr_baseline"] = float(yy.mean())
    p = calibrated if calibrated is None else np.asarray(calibrated, float)[ok]
    if p is not None:
        row["brier"] = float(brier_score_loss(yy, np.clip(p, 0, 1)))
        row["ece"] = ece(p, yy)
        row["brier_ref_prevalence"] = float(brier_score_loss(
            yy, np.full(len(yy), yy.mean())))
    d = decile_or(s, yy)
    row.update({f"top10_{k}": v for k, v in d.items()})
    return row
