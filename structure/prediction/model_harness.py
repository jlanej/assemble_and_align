"""Model-comparison harness: feature sets A/B/C/D, chromosome split, paired inference.

Nothing here is tuned on the test set. Regularisation is chosen by chromosome-grouped
CV inside the odd-chromosome fit set only. All AUC differences carry a paired-bootstrap
CI over identical test windows, plus a DeLong p-value.
"""
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.model_selection import GroupKFold, GridSearchCV
from sklearn.metrics import roc_auc_score, average_precision_score

ODD = [f"chr{i}" for i in range(1, 23, 2)]
EVEN = [f"chr{i}" for i in range(2, 23, 2)]

# ---- feature sets (PREDICTION_SPEC.md section 3) ----
SET_A = ["segdup_cov", "sat_cov", "censat_cov"]          # + one-hot context, added at build time
SET_B = ["kmer_mult_median_sketch", "kmer_frac_ge2_sketch", "self_kmer_frac_exact",
         "longest_nonuniq_run_exact", "kmer_p95_exceed"]
# cardinality/multiplicity proxies inside the structural set — pre-declared in the spec
CARD_PROXY = [f"{t}_{s}" for t in ("k31", "k16")
              for s in ("distinct_frac", "kmer_entropy", "max_mult", "mult_median", "selfrep_frac")]


def numify(df, cols):
    """Cast boolean/object feature columns to float — LogisticRegression needs numeric."""
    out = df[cols].copy()
    for c in cols:
        if out[c].dtype == bool or out[c].dtype == object:
            out[c] = out[c].astype(float)
    return out.astype(float)


def structural_cols(df):
    drop = {"wid", "seq_len", "extract_ok"}
    return [c for c in df.columns if c not in drop and c not in SET_A and c not in SET_B]


def add_context_onehot(df):
    oh = pd.get_dummies(df["context"], prefix="ctx").astype(float)
    return pd.concat([df, oh], axis=1), list(oh.columns)


# ---- DeLong's test for two correlated ROC AUCs (Sun & Xu 2014 fast version) ----
def _midrank(x):
    J = np.argsort(x)
    Z = x[J]
    N = len(x)
    T = np.zeros(N, float)
    i = 0
    while i < N:
        j = i
        while j < N and Z[j] == Z[i]:
            j += 1
        T[i:j] = 0.5 * (i + j - 1) + 1
        i = j
    T2 = np.empty(N, float)
    T2[J] = T
    return T2


def delong_var(y, scores):
    """scores: (k, n) array of k model scores on the same labels y."""
    y = np.asarray(y).astype(bool)
    pos = scores[:, y]
    neg = scores[:, ~y]
    m, n = pos.shape[1], neg.shape[1]
    k = scores.shape[0]
    tx = np.empty((k, m)); ty = np.empty((k, n)); tz = np.empty((k, m + n))
    for r in range(k):
        tx[r] = _midrank(pos[r]); ty[r] = _midrank(neg[r])
        tz[r] = _midrank(np.concatenate([pos[r], neg[r]]))
    aucs = (tz[:, :m].sum(1) / m - (m + 1) / 2.0) / n
    v01 = (tz[:, :m] - tx) / n
    v10 = 1.0 - (tz[:, m:] - ty) / m
    sx = np.cov(v01); sy = np.cov(v10)
    if k == 1:
        sx = np.array([[np.var(v01[0], ddof=1)]]); sy = np.array([[np.var(v10[0], ddof=1)]])
    return aucs, sx / m + sy / n


def delong_test(y, s1, s2):
    aucs, cov = delong_var(np.asarray(y), np.vstack([s1, s2]))
    L = np.array([1.0, -1.0])
    var = L @ cov @ L
    if var <= 0:
        return aucs[0], aucs[1], np.nan, np.nan
    z = (aucs[0] - aucs[1]) / np.sqrt(var)
    p = 2 * stats.norm.sf(abs(z))
    return aucs[0], aucs[1], float(z), float(p)


def _auc_fast(y_sorted_idx_scores, y):
    """AUC via rank-sum (Mann-Whitney), vectorised — no sklearn call overhead."""
    s = y_sorted_idx_scores
    n1 = y.sum(); n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    r = stats.rankdata(s)
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def paired_bootstrap_delta_fast(y, s1, s2, nboot=2000, seed=0):
    """Paired bootstrap over test windows, identical resample indices for both models.

    Uses the rank-sum AUC identity so each resample is two rankdata calls rather than two
    sklearn roc_auc_score calls; equivalent to paired_bootstrap_delta (verified) but ~10x faster.
    """
    rng = np.random.default_rng(seed)
    y = np.asarray(y).astype(int)
    n = len(y)
    d = np.empty(nboot)
    got = 0
    for _ in range(nboot):
        idx = rng.integers(0, n, n)
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        a1 = _auc_fast(s1[idx], yy)
        a2 = _auc_fast(s2[idx], yy)
        d[got] = a1 - a2
        got += 1
    d = d[:got]
    return dict(delta_mean=float(d.mean()), delta_lo=float(np.percentile(d, 2.5)),
                delta_hi=float(np.percentile(d, 97.5)), n_boot=got,
                frac_gt0=float((d > 0).mean()))


def boot_ci_fast(y, s, nboot=2000, seed=0):
    rng = np.random.default_rng(seed)
    y = np.asarray(y).astype(int)
    n = len(y)
    v = []
    for _ in range(nboot):
        idx = rng.integers(0, n, n)
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        v.append(_auc_fast(s[idx], yy))
    v = np.array(v)
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def paired_bootstrap_delta(y, s1, s2, nboot=2000, seed=0, metric="auc"):
    """Bootstrap over TEST WINDOWS, identical resample indices for both models."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y); n = len(y)
    fn = roc_auc_score if metric == "auc" else average_precision_score
    d = np.empty(nboot)
    a1s = np.empty(nboot); a2s = np.empty(nboot)
    got = 0
    for _ in range(nboot):
        idx = rng.integers(0, n, n)
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        a1 = fn(yy, s1[idx]); a2 = fn(yy, s2[idx])
        a1s[got], a2s[got], d[got] = a1, a2, a1 - a2
        got += 1
    d, a1s, a2s = d[:got], a1s[:got], a2s[:got]
    return dict(delta_mean=float(d.mean()), delta_lo=float(np.percentile(d, 2.5)),
                delta_hi=float(np.percentile(d, 97.5)), n_boot=got,
                frac_gt0=float((d > 0).mean()))


def boot_ci(y, s, nboot=2000, seed=0, metric="auc"):
    rng = np.random.default_rng(seed)
    y = np.asarray(y); n = len(y)
    fn = roc_auc_score if metric == "auc" else average_precision_score
    v = []
    for _ in range(nboot):
        idx = rng.integers(0, n, n)
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        v.append(fn(yy, s[idx]))
    v = np.array(v)
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def make_lr():
    return Pipeline([
        ("imp", SimpleImputer(strategy="median", add_indicator=True)),
        ("sc", StandardScaler()),
        ("lr", LogisticRegression(max_iter=4000, penalty="l2", solver="lbfgs")),
    ])


def fit_lr_cv(X, y, groups, Cs=(0.01, 0.1, 1.0, 10.0)):
    """Regularisation chosen by chromosome-grouped CV INSIDE the fit set only."""
    gkf = GroupKFold(n_splits=min(5, len(np.unique(groups))))
    gs = GridSearchCV(make_lr(), {"lr__C": list(Cs)}, scoring="roc_auc",
                      cv=gkf, n_jobs=1, refit=True)
    gs.fit(X, y, groups=groups)
    return gs.best_estimator_, gs.best_params_["lr__C"], float(gs.best_score_)


def make_gb():
    return Pipeline([("gb", HistGradientBoostingClassifier(
        max_iter=300, learning_rate=0.1, max_depth=None, early_stopping=True,
        validation_fraction=0.15, random_state=0))])
