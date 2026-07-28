#!/usr/bin/env python
"""
PROTOTYPE 2 / STEP C -- quantify callset instability and its structure.

Inputs   sweep_calls.parquet, sweep_runtime.parquet, corpus_manifest.csv,
         gene_features_hg38.parquet
Outputs  instability_per_variant.parquet   per consensus-variant agreement scores
         instability_per_locus.csv         per-locus instability + annotation features
         instability_by_class.csv          per-class summary (the headline table)
         concordance_matrix.csv            pairwise Jaccard between settings
         ensemble_eval.json                ROC/PR/calibration + ensemble cost
         regression_results.json           feature association tests

Method.  Calls from different settings are matched into "consensus variants" by
single-linkage clustering within (locus, variant class) using a type-aware position
tolerance, then each cluster's agreement score is the fraction of eligible settings
that called it.  A cluster is UNSTABLE if that fraction < 1.0, i.e. at least one
reasonable parameter choice would not have reported it.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy import stats

# position tolerance for calling two variants "the same event"
TOL = {'SNV': 0, 'INS': 25, 'DEL': 25, 'OTHER': 100}
SV_MIN = 50               # >= this length is analysed as an SV
STRATA_ALL = ['SNV', 'INDEL', 'SV']
RNG = np.random.default_rng(0)


# ------------------------------------------------------------------- clustering
def cluster(df, tol):
    """Single-linkage cluster on `pos` with gap tolerance `tol`. Returns labels."""
    o = np.argsort(df.pos.values, kind='stable')
    p = df.pos.values[o]
    lab = np.empty(len(p), dtype=int)
    if len(p) == 0:
        return pd.Series([], dtype=int, index=df.index)
    k = 0; lab[0] = 0
    for i in range(1, len(p)):
        if p[i] - p[i - 1] > tol:
            k += 1
        lab[i] = k
    out = np.empty(len(p), dtype=int)
    out[o] = lab
    return pd.Series(out, index=df.index)


def size_class(row):
    """Analysis stratum: SNV, small indel, or SV."""
    if row.vtype == 'SNV':
        return 'SNV'
    if row.vtype == 'OTHER':
        return 'SV'
    return 'SV' if row.svlen >= SV_MIN else 'INDEL'


def build_consensus(calls, settings_by_caller):
    """Cluster calls into consensus variants and score agreement across settings.

    Also returns, per (caller, stratum), a map from cluster key to the SET of
    settings that reported it -- required for the held-out-setting evaluation,
    which must know membership rather than just the count.
    """
    recs = []
    called_by_setting = {}
    for (locus, caller, stratum, vt), g in calls.groupby(
            ['locus', 'caller', 'stratum', 'vtype'], sort=False):
        tol = TOL[vt] if vt in TOL else 25
        if stratum == 'SV':
            tol = max(tol, 100)
        g = g.assign(cl=cluster(g, tol))
        n_elig = len(settings_by_caller[caller])
        for cl, gg in g.groupby('cl'):
            s = gg.setting.unique()
            pm = float(np.median(gg.pos))
            called_by_setting.setdefault((caller, stratum), {})[
                (locus, vt, pm)] = set(s)
            recs.append(dict(
                locus=locus, caller=caller, stratum=stratum, vtype=vt,
                pos_median=pm,
                pos_min=int(gg.pos.min()), pos_max=int(gg.pos.max()),
                pos_spread=int(gg.pos.max() - gg.pos.min()),
                pos_iqr=float(np.subtract(*np.percentile(gg.pos, [75, 25]))),
                svlen_median=float(np.median(gg.svlen)),
                svlen_spread=int(gg.svlen.max() - gg.svlen.min()),
                n_settings=len(s), n_eligible=n_elig,
                agreement=len(s) / n_elig,
                n_calls=len(gg)))
    cv = pd.DataFrame(recs)
    cv['unstable'] = cv.agreement < 1.0
    cv['singleton'] = cv.n_settings == 1
    # graded tiers: "missed by one setting" and "called by one setting" are very
    # different clinical situations, so the binary unstable flag is not enough.
    cv['tier'] = pd.cut(cv.agreement, [-.01, .25, .5, .75, .999, 1.01],
                        labels=['minority (<=25%)', 'low (25-50%)',
                                'mixed (50-75%)', 'near-unanimous (75-99%)',
                                'unanimous (100%)'])
    cv['fragile'] = cv.agreement < 0.75      # would flip under many reasonable choices
    return cv, called_by_setting


# ------------------------------------------------------------------ concordance
def jaccard_matrix(calls, caller):
    """Pairwise Jaccard of per-setting call sets (position-binned keys)."""
    d = calls[calls.caller == caller]
    keys = {}
    for st, g in d.groupby('setting'):
        keys[st] = set(zip(g.locus, g.vtype, (g.pos // 25)))
    st = sorted(keys)
    M = pd.DataFrame(index=st, columns=st, dtype=float)
    for a in st:
        for b in st:
            u = len(keys[a] | keys[b])
            M.loc[a, b] = (len(keys[a] & keys[b]) / u) if u else np.nan
    return M


# ------------------------------------------------------------- ensemble metrics
def roc_pr(score, label):
    """ROC-AUC, PR-AUC (average precision) and curves, computed directly."""
    from sklearn.metrics import (roc_auc_score, average_precision_score,
                                 roc_curve, precision_recall_curve)
    label = np.asarray(label).astype(int)
    if label.min() == label.max():
        return None
    fpr, tpr, _ = roc_curve(label, score)
    pr, rc, _ = precision_recall_curve(label, score)
    return dict(auc=float(roc_auc_score(label, score)),
                ap=float(average_precision_score(label, score)),
                n=int(len(label)), n_pos=int(label.sum()),
                fpr=fpr.tolist(), tpr=tpr.tolist(),
                precision=pr.tolist(), recall=rc.tolist())


def bootstrap_ci(fn, *arrs, B=2000, alpha=0.05):
    n = len(arrs[0])
    vals = []
    for _ in range(B):
        i = RNG.integers(0, n, n)
        try:
            v = fn(*[np.asarray(a)[i] for a in arrs])
        except Exception:
            continue
        if v is not None and np.isfinite(v):
            vals.append(v)
    if not vals:
        return (np.nan, np.nan)
    return (float(np.percentile(vals, 100 * alpha / 2)),
            float(np.percentile(vals, 100 * (1 - alpha / 2))))


def spearman_ci(x, y, B=2000):
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 5:
        return dict(n=int(len(x)), rho=np.nan, p=np.nan, ci=[np.nan, np.nan])
    r = stats.spearmanr(x, y)
    lo, hi = bootstrap_ci(lambda a, b: stats.spearmanr(a, b).statistic, x, y, B=B)
    return dict(n=int(len(x)), rho=float(r.statistic), p=float(r.pvalue),
                ci=[lo, hi])


# ------------------------------------------------------------------------- main
FEATURES = ['segdup_cov', 'best_paralog_identity', 'str_cov',
            'str_max_consensusSize', 'sat_cov', 'n_paralog_loci']
# features measured over the ACTUAL aligned window (see window_features.py).
# The gene-span features above cover only a few percent of a ~300 kb window and
# therefore mis-measure the exposure; both sets are reported.
WFEATURES = ['w_segdup_cov', 'w_segdup_max_fracMatch', 'w_str_cov',
             'w_str_max_period', 'w_str_max_consensusSize', 'w_sat_cov',
             'w_repeat_cov']


def main():
    calls = pd.read_parquet('sweep_calls.parquet')
    rt = pd.read_parquet('sweep_runtime.parquet')
    man = pd.read_csv('corpus_manifest.csv')
    feat = pd.read_parquet('gene_features_hg38.parquet')

    calls['stratum'] = calls.apply(size_class, axis=1)
    settings_by_caller = {c: sorted(g.setting.unique())
                          for c, g in calls.groupby('caller')}
    json.dump({k: v for k, v in settings_by_caller.items()},
              open('settings_by_caller.json', 'w'), indent=1)

    cv, called_by_setting = build_consensus(calls, settings_by_caller)
    cv = cv.merge(man[['locus_id', 'panel_class', 'ref_len', 'chrom',
                       'txStart', 'txEnd']],
                  left_on='locus', right_on='locus_id', how='left')
    cv.to_parquet('instability_per_variant.parquet', index=False)

    # ---------------------------------------------------------- per-locus table
    rows = []
    for (locus, caller, stratum), g in cv.groupby(['locus', 'caller', 'stratum']):
        rows.append(dict(
            locus=locus, caller=caller, stratum=stratum,
            panel_class=g.panel_class.iloc[0], ref_len=g.ref_len.iloc[0],
            n_consensus=len(g),
            frac_unstable=float(g.unstable.mean()),
            frac_fragile=float(g.fragile.mean()),
            n_unstable=int(g.unstable.sum()), n_fragile=int(g.fragile.sum()),
            frac_singleton=float(g.singleton.mean()),
            frac_unanimous=float((~g.unstable).mean()),
            mean_agreement=float(g.agreement.mean()),
            median_spread=float(g.pos_spread.median()),
            p95_spread=float(np.percentile(g.pos_spread, 95)),
            max_spread=int(g.pos_spread.max()),
            median_spread_multi=float(g[g.n_settings > 1].pos_spread.median())
            if (g.n_settings > 1).any() else np.nan))
    pl = pd.DataFrame(rows)
    f = feat.set_index('gene')
    for c in FEATURES + ['is_cmrg', 'cmrg_sv', 'cmrg_smv', 'span']:
        pl[c] = pl.locus.map(f[c]) if c in f.columns else np.nan
    pl['calls_per_kb'] = pl.n_consensus / (pl.ref_len / 1000)
    # window-level features, measured on the interval actually aligned
    if os.path.exists('window_features.csv'):
        wf = pd.read_csv('window_features.csv').set_index('locus')
        for c in WFEATURES:
            if c in wf.columns:
                pl[c] = pl.locus.map(wf[c])
    pl.to_csv('instability_per_locus.csv', index=False)

    # ------------------------------------------------------------ class summary
    cls = []
    for (pc, caller, stratum), g in cv.groupby(['panel_class', 'caller', 'stratum']):
        n = len(g)
        u = int(g.unstable.sum())
        # Wilson CI on the unstable fraction
        lo, hi = stats.binomtest(u, n).proportion_ci(0.95) if n else (np.nan, np.nan)
        cls.append(dict(
            panel_class=pc, caller=caller, stratum=stratum,
            n_loci=int(g.locus.nunique()), n_consensus_variants=n,
            frac_unstable=u / n, ci_lo=float(lo), ci_hi=float(hi),
            frac_fragile=float(g.fragile.mean()),
            frac_singleton=float(g.singleton.mean()),
            mean_agreement=float(g.agreement.mean()),
            median_pos_spread=float(g.pos_spread.median()),
            p95_pos_spread=float(np.percentile(g.pos_spread, 95))))
    cs = pd.DataFrame(cls).sort_values(['caller', 'stratum', 'panel_class'])
    cs.to_csv('instability_by_class.csv', index=False)

    # ------------------------------------------------------------- concordance
    mats = {}
    for caller in ['paftools', 'show-snps']:
        if caller in settings_by_caller:
            M = jaccard_matrix(calls, caller)
            M.to_csv(f'concordance_{caller}.csv')
            mats[caller] = M
    # cross-tool matrix: minimap2/paftools settings vs nucmer/show-snps settings
    sub = calls[calls.caller.isin(['paftools', 'show-snps'])]
    Mx = jaccard_matrix(sub.assign(caller='all'), 'all')
    Mx.to_csv('concordance_matrix.csv')

    # --------------------------------------------- feature association tests
    reg = {}
    for caller in pl.caller.unique():
        for stratum in ['SNV', 'INDEL', 'SV']:
            d = pl[(pl.caller == caller) & (pl.stratum == stratum)]
            d = d[d.n_consensus >= 5]
            if len(d) < 10:
                continue
            k = f'{caller}|{stratum}'
            reg[k] = dict(n_loci=int(len(d)), correlations={},
                          correlations_window={})
            for c in FEATURES:
                reg[k]['correlations'][c] = spearman_ci(d[c], d.frac_unstable)
            for c in WFEATURES:
                if c in d.columns:
                    reg[k]['correlations_window'][c] = spearman_ci(
                        d[c], d.frac_unstable)
            # OLS on window features, controlling for window length and call count.
            # Two nested models let us report incremental R^2 of the annotation
            # features over the length/count controls alone.
            try:
                import statsmodels.api as sm
                ctrl = pd.DataFrame(dict(log_len=np.log10(d.ref_len),
                                         log_n=np.log10(d.n_consensus)))
                full = ctrl.assign(w_segdup=d.w_segdup_cov.fillna(0),
                                   w_strcov=d.w_str_cov.fillna(0),
                                   w_satcov=d.w_sat_cov.fillna(0))
                y = d.frac_unstable.values
                m0 = sm.OLS(y, sm.add_constant(ctrl)).fit()
                m = sm.OLS(y, sm.add_constant(full)).fit()
                reg[k]['ols'] = dict(
                    r2=float(m.rsquared), r2_controls_only=float(m0.rsquared),
                    delta_r2=float(m.rsquared - m0.rsquared), n=int(m.nobs),
                    f_test_p=float(m.compare_f_test(m0)[1]),
                    params={a: float(b) for a, b in m.params.items()},
                    pvalues={a: float(b) for a, b in m.pvalues.items()},
                    ci={a: [float(lo), float(hi)] for a, (lo, hi)
                        in m.conf_int().iterrows()})
            except Exception as e:
                reg[k]['ols'] = dict(error=str(e))
    json.dump(reg, open('regression_results.json', 'w'), indent=1, default=str)

    # ------------------------------------------------- ensemble score evaluation
    ev = {}
    for caller in cv.caller.unique():
        for stratum in ['SNV', 'INDEL', 'SV']:
            d = cv[(cv.caller == caller) & (cv.stratum == stratum)]
            if len(d) < 50:
                continue
            # TRUE held-out-setting evaluation.  For each held-out setting h, the
            # score is agreement among the OTHER settings only (h contributes
            # nothing to it) and the label is whether h itself reports the call.
            # Score and label are computed from disjoint sets of settings, so the
            # score is NOT a function of the label -- unlike an in-sample
            # agreement-vs-unanimity comparison, which is separable by
            # construction and yields AUC 1.0 for any data.
            n_el = int(d.n_eligible.iloc[0])
            if n_el < 3:
                continue
            elig = settings_by_caller[caller]
            called = called_by_setting[(caller, stratum)]   # cluster_key -> set(settings)
            keys = list(zip(d.locus, d.vtype, d.pos_median))
            S, L, HELD = [], [], []
            for h in elig:
                for kk in keys:
                    st = called.get(kk, set())
                    k_others = len(st - {h})
                    S.append(k_others / (n_el - 1))
                    L.append(1 if h in st else 0)
                    HELD.append(h)
            S, L = np.asarray(S, float), np.asarray(L, int)
            r = roc_pr(S, L)
            if r is None:
                continue
            lo, hi = bootstrap_ci(lambda s, l: (roc_pr(s, l) or {}).get('auc'),
                                  S, L, B=300)
            # reliability: bin the score, compare to the OBSERVED held-out call rate
            bins = np.linspace(0, 1, 11)
            bi = np.clip(np.digitize(S, bins) - 1, 0, 9)
            calib, ece = [], 0.0
            for b in range(10):
                m = bi == b
                if m.sum() >= 20:
                    ms, ob = float(S[m].mean()), float(L[m].mean())
                    calib.append(dict(bin_mid=float((bins[b] + bins[b + 1]) / 2),
                                      n=int(m.sum()), mean_score=ms, observed=ob))
                    ece += (m.sum() / len(S)) * abs(ms - ob)
            ev[f'{caller}|{stratum}'] = dict(
                auc=r['auc'], auc_ci=[lo, hi], ap=r['ap'], n=r['n'],
                n_positive=r['n_pos'], prevalence=r['n_pos'] / r['n'],
                n_consensus_variants=int(len(d)), n_settings=n_el,
                ece=float(ece), brier=float(np.mean((S - L) ** 2)),
                fpr=r['fpr'], tpr=r['tpr'],
                precision=r['precision'], recall=r['recall'],
                calibration=calib)

    # ensemble cost: wall-seconds for one setting vs the whole sweep
    align = rt[rt.stage.str.startswith('align') | rt.stage.str.startswith('call')
               | (rt.stage == 'delta_filter')]
    per_setting = align.groupby('setting').seconds.sum()
    single_mm2 = float(per_setting.get('mm2_asm10', np.nan))
    ev['_cost'] = dict(
        total_sweep_seconds=float(align.seconds.sum()),
        n_settings=int(per_setting.size),
        seconds_single_default_setting=single_mm2,
        ensemble_runtime_multiple=float(align.seconds.sum() / single_mm2)
        if single_mm2 else None,
        mm2_only_multiple=float(
            per_setting[per_setting.index.str.startswith('mm2')].sum() / single_mm2)
        if single_mm2 else None,
        seconds_by_stage=align.groupby('stage').seconds.sum().round(2).to_dict())
    json.dump(ev, open('ensemble_eval.json', 'w'), indent=1, default=str)

    # ------------------------------------------- clinical cross-reference (CMRG)
    cmrg_genes = set(feat[feat.is_cmrg.fillna(False)].gene)
    hard = set(man[man.panel_class.isin(['hard_curated', 'segdup_extreme'])].locus_id)
    clin = {}
    for caller in ['paftools']:
        for stratum in STRATA_ALL:
            d = cv[(cv.caller == caller) & (cv.stratum == stratum)]
            if not len(d):
                continue
            in_cmrg = d.locus.isin(cmrg_genes)
            in_hard = d.locus.isin(hard)
            clin[f'{caller}|{stratum}'] = dict(
                n_total=int(len(d)),
                n_unstable=int(d.unstable.sum()),
                n_fragile=int(d.fragile.sum()),
                n_cmrg_loci=int(d[in_cmrg].locus.nunique()),
                n_unstable_in_cmrg=int(d[in_cmrg].unstable.sum()),
                frac_unstable_in_cmrg=float(d[in_cmrg].unstable.mean())
                if in_cmrg.any() else None,
                frac_unstable_outside_cmrg=float(d[~in_cmrg].unstable.mean())
                if (~in_cmrg).any() else None,
                n_unstable_in_hard=int(d[in_hard].unstable.sum()),
                frac_unstable_in_hard=float(d[in_hard].unstable.mean())
                if in_hard.any() else None,
                frac_of_unstable_calls_in_hard_or_cmrg=float(
                    (in_cmrg | in_hard)[d.unstable].mean()) if d.unstable.any() else None)
    json.dump(clin, open('clinical_crossref.json', 'w'), indent=1, default=str)

    print('consensus variants', cv.shape)
    print(cs[cs.caller == 'paftools'][
        ['panel_class', 'stratum', 'n_loci', 'n_consensus_variants',
         'frac_unstable', 'median_pos_spread']].to_string(index=False))
    print('cost', {k: v for k, v in ev['_cost'].items() if k != 'seconds_by_stage'})


if __name__ == '__main__':
    main()
