"""Run the pre-registered model comparison (PREDICTION_SPEC.md).

Tasks: primary IRREDUCIBLE; secondary score_degenerate, not-CONFIDENT;
       secondary-2 nloc99 count (conditional on enumeration), interchromosomality,
       IRREDUCIBLE vs SCORE_TIED_UNCORROBORATED.
Sets:  A annotation, B kmer-multiplicity, C structural, C_nocard structural minus
       cardinality proxies, C1 separation, C2 location-aware (transductive),
       D = A+B+C, D2 = A+B+C+C2.
"""
import json, time, glob, sys
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.linear_model import PoissonRegressor
from sklearn.model_selection import GroupKFold, GridSearchCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer

import model_harness as MH

ODD, EVEN = MH.ODD, MH.EVEN
NBOOT = 2000
GB_SETS = {"B_kmer", "C_structural", "D_combined", "D2_all"}
RESULTS = []


def log(*a):
    print(*a, flush=True)


def add(task, model, metric, value, lo=None, hi=None, n=None, note=""):
    RESULTS.append(dict(task=task, model=model, metric=metric, value=value,
                        ci_lo=lo, ci_hi=hi, n=n, note=note))


def load_all():
    st = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("handoff/struct_shard_*.parquet"))],
                   ignore_index=True)
    dw = pd.read_parquet("handoff/labels.parquet")
    df = dw.merge(st, on="wid", how="left", validate="one_to_one")
    for p in ("handoff/c2_features.parquet", "handoff/bitident_all.parquet"):
        if glob.glob(p):
            add_cols = [c for c in pd.read_parquet(p).columns
                        if c == "wid" or c.startswith(("c2_", "bitident_"))]
            df = df.merge(pd.read_parquet(p, columns=add_cols), on="wid",
                          how="left", validate="one_to_one")
    shp = sorted(glob.glob("handoff/shid_shard_*.parquet"))
    if shp:
        df = df.merge(pd.concat([pd.read_parquet(f) for f in shp], ignore_index=True),
                      on="wid", how="left", validate="one_to_one")
    df["modelled_array"] = (df.bitident_copies.fillna(0) > 0)
    return df


def feature_sets(df):
    df, ctx_cols = MH.add_context_onehot(df)
    A = MH.SET_A + ctx_cols
    B = MH.SET_B
    struct_all = [c for c in df.columns if c.startswith(("k31_", "k16_", "dfa_", "spec_",
                                                         "offslope", "corr_len", "far_flat",
                                                         "plateau_rate", "shid_"))] + ["gc", "n_frac"]
    struct_all = [c for c in struct_all if df[c].notna().sum() > 1000]
    C1 = [c for c in struct_all if c.startswith(("offslope", "corr_len", "far_flat", "plateau_rate"))]
    C = struct_all
    C_nocard = [c for c in C if c not in MH.CARD_PROXY]
    C2 = [c for c in df.columns if c.startswith("c2_")]
    sets = {"A_annotation": A, "B_kmer": B, "C_structural": C, "C_nocard": C_nocard,
            "C1_separation": C1, "D_combined": sorted(set(A + B + C))}
    if C2:
        sets["C2_location"] = C2
        sets["D2_all"] = sorted(set(A + B + C + C2))
        sets["B_plus_C2"] = sorted(set(B + C2))
    return df, sets


def run_binary(df, task, ymask_col, sets, restrict=None, tag_note=""):
    d = df if restrict is None else df[restrict].copy()
    tr = d[d.chrom.isin(ODD)]
    te = d[d.chrom.isin(EVEN)]
    hx = d[d.chrom == "chrX"]
    ytr = tr[ymask_col].astype(int).values
    yte = te[ymask_col].astype(int).values
    yhx = hx[ymask_col].astype(int).values
    log(f"\n=== {task}: train {len(tr)} (pos {ytr.sum()}) test {len(te)} (pos {yte.sum()}) chrX {len(hx)} (pos {yhx.sum()})")
    if ytr.sum() < 20 or yte.sum() < 20:
        log("  SKIP: too few positives")
        return {}
    scores, models = {}, {}
    for name, cols in sets.items():
        cols = [c for c in cols if c in d.columns]
        if not cols:
            continue
        t0 = time.time()
        Xtr = MH.numify(tr, cols); Xte = MH.numify(te, cols)
        est, C_, cvauc = MH.fit_lr_cv(Xtr, ytr, tr.chrom.values)
        s = est.predict_proba(Xte)[:, 1]
        auc = roc_auc_score(yte, s)
        ap = average_precision_score(yte, s)
        nb_ci = NBOOT if name in GB_SETS or name in ("A_annotation", "C_nocard", "C2_location") else 500
        lo, hi = MH.boot_ci_fast(yte, s, nboot=nb_ci, seed=1)
        add(task, name, "AUC", auc, lo, hi, len(yte), f"C={C_} cv_auc={cvauc:.4f} {tag_note}")
        add(task, name, "AP", ap, None, None, len(yte), tag_note)
        if len(yhx) > 50 and 0 < yhx.sum() < len(yhx):
            shx = est.predict_proba(MH.numify(hx, cols))[:, 1]
            add(task, name, "AUC_chrX", roc_auc_score(yhx, shx), None, None, len(yhx), tag_note)
        scores[name] = s
        models[name] = (est, cols)
        log(f"  {name:16s} AUC {auc:.4f} [{lo:.4f}-{hi:.4f}]  AP {ap:.4f}  ({time.time()-t0:.0f}s, C={C_})")
        # Secondary model: gradient boosting, as a check that the A/B/C/D comparison is not an
        # artefact of linearity. This is UNCONDITIONAL — it fits for every feature set and every
        # task, so the results table carries *_gb rows for all 9 sets across all 6 binary tasks.
        # (An edit intended to restrict this to GB_SETS silently failed to apply; GB_SETS below
        # therefore acts only as the wider-bootstrap selector. See PREDICTION_SPEC.md 9c item 3.)
        gb = MH.make_gb().fit(Xtr.values, ytr)
        sgb = gb.predict_proba(Xte.values)[:, 1]
        add(task, name + "_gb", "AUC", roc_auc_score(yte, sgb), None, None, len(yte), "gradient boosting " + tag_note)
    # paired comparisons
    for a, b in [("D_combined", "B_kmer"), ("C_structural", "B_kmer"), ("C_nocard", "B_kmer"),
                 ("C_structural", "A_annotation"), ("D2_all", "B_kmer"), ("B_plus_C2", "B_kmer"),
                 ("C2_location", "B_kmer"), ("D2_all", "D_combined")]:
        if a in scores and b in scores:
            bs = MH.paired_bootstrap_delta_fast(yte, scores[a], scores[b], nboot=NBOOT, seed=2)
            _, _, z, p = MH.delong_test(yte, scores[a], scores[b])
            add(task, f"{a}_minus_{b}", "dAUC", bs["delta_mean"], bs["delta_lo"], bs["delta_hi"],
                len(yte), f"paired bootstrap n={bs['n_boot']}; DeLong z={z:.3f} p={p:.3e} {tag_note}")
            log(f"  D({a} - {b}) = {bs['delta_mean']:+.5f} [{bs['delta_lo']:+.5f},{bs['delta_hi']:+.5f}] DeLong p={p:.2e}")
    return models


def run_count(df, sets):
    """nloc99 count regression, CONDITIONAL ON ENUMERATION (see spec section 6.1)."""
    d = df[df.nloc99.notna()].copy()
    tr = d[d.chrom.isin(ODD)]
    te = d[d.chrom.isin(EVEN)]
    ytr = tr.nloc99.values.astype(float)
    yte = te.nloc99.values.astype(float)
    note = "CONDITIONAL ON ENUMERATION (enumerated windows only; enriched for degeneracy)"
    log(f"\n=== nloc99 count: train {len(tr)} test {len(te)}  mean {ytr.mean():.3f}/{yte.mean():.3f}  {note}")
    for name, cols in sets.items():
        cols = [c for c in cols if c in d.columns]
        if not cols:
            continue
        pipe = Pipeline([("imp", SimpleImputer(strategy="median", add_indicator=True)),
                         ("sc", StandardScaler()),
                         ("po", PoissonRegressor(alpha=1.0, max_iter=3000))])
        gkf = GroupKFold(n_splits=5)
        gs = GridSearchCV(pipe, {"po__alpha": [0.1, 1.0, 10.0]},
                          scoring="neg_mean_poisson_deviance", cv=gkf, n_jobs=1)
        gs.fit(MH.numify(tr, cols), ytr, groups=tr.chrom.values)
        pred = gs.best_estimator_.predict(MH.numify(te, cols))
        rho, prho = stats.spearmanr(yte, pred)
        # Poisson pseudo-R2 vs an intercept-only model fitted on train
        def pdev(y, mu):
            mu = np.maximum(mu, 1e-9)
            with np.errstate(divide="ignore", invalid="ignore"):
                t = np.where(y > 0, y * np.log(y / mu), 0.0)
            return 2 * (t - (y - mu)).sum()
        dev_m = pdev(yte, pred)
        dev_0 = pdev(yte, np.full(len(yte), ytr.mean()))
        r2 = 1 - dev_m / dev_0
        add("nloc99_count", name, "spearman_rho", float(rho), None, None, len(yte), f"p={prho:.2e}; {note}")
        add("nloc99_count", name, "poisson_pseudo_R2", float(r2), None, None, len(yte), note)
        # calibration by predicted decile
        q = pd.qcut(pred, 10, labels=False, duplicates="drop")
        cal = pd.DataFrame({"q": q, "obs": yte, "pred": pred}).groupby("q").mean()
        add("nloc99_count", name, "calib_top_decile_obs", float(cal.obs.iloc[-1]), None, None, len(yte), note)
        add("nloc99_count", name, "calib_top_decile_pred", float(cal.pred.iloc[-1]), None, None, len(yte), note)
        log(f"  {name:16s} rho {rho:.4f}  pseudoR2 {r2:.4f}  top-decile obs {cal.obs.iloc[-1]:.2f} pred {cal.pred.iloc[-1]:.2f}")


def main():
    df = load_all()
    log(f"merged {df.shape}")
    df, sets = feature_sets(df)
    for k, v in sets.items():
        log(f"  set {k}: {len(v)} features")
    json.dump({k: v for k, v in sets.items()}, open("handoff/feature_sets.json", "w"), indent=1)

    df["y_irr"] = (df.degeneracy_class == "IRREDUCIBLE")
    df["y_score"] = df.score_degenerate.astype(bool)
    df["y_notconf"] = (df.trichotomy != "CONFIDENT")
    df["y_inter"] = df.interchromosomal.astype(bool)

    models = run_binary(df, "IRREDUCIBLE", "y_irr", sets)

    # ARTEFACT AUDIT (parent update 3): a structural feature that fires on bit-identical
    # modelled tandems would look predictive of IRREDUCIBLE for reasons that are not biology.
    # Refit and re-evaluate with every modelled-array window excluded from BOTH fit and test.
    log(f"\n### artefact audit: excluding {int(df.modelled_array.sum())} modelled-array windows")
    run_binary(df, "IRREDUCIBLE_no_modelled", "y_irr", sets, restrict=~df.modelled_array,
               tag_note="modelled-array windows excluded from fit and test")
    run_binary(df, "score_degenerate", "y_score", sets)
    run_binary(df, "not_CONFIDENT", "y_notconf", sets)
    run_binary(df, "interchromosomal", "y_inter", sets,
               restrict=df.nloc99.notna(),
               tag_note="CONDITIONAL ON ENUMERATION")
    run_binary(df, "IRR_vs_TIED", "y_irr", sets,
               restrict=df.degeneracy_class.isin(["IRREDUCIBLE", "SCORE_TIED_UNCORROBORATED"]),
               tag_note="restricted to score-tied windows")
    run_count(df, sets)

    pd.DataFrame(RESULTS).to_csv("prediction_results.csv", index=False)
    log(f"\nwrote prediction_results.csv ({len(RESULTS)} rows)")
    df.to_parquet("handoff/modelling_frame.parquet", index=False)


if __name__ == "__main__":
    main()
