#!/usr/bin/env python
"""
PROTOTYPE 1 driver — a-priori per-locus resolvability / risk map.

Joins every feature source, runs the design matrix, calibrates against two
independent empirical hardness labels, compares baselines, and exports the tables.
"""
import numpy as np
import pandas as pd
import json
import os
from resolvability_engine import run_matrix, DESIGN_TAGS, build_locus_terms, effective_anchor
import calibrate as C

PRIMARY_DESIGN = "ont_ul_40x"
OUT = "out"


def load_all():
    gf = pd.read_parquet("gene_features_hg38.parquet")
    for fn in ["seq_features_hg38.parquet", "paralog_structure_hg38.parquet",
               "str_identity_hg38.parquet", "xref_ambiguity_hg38_hs1.parquet",
               "kmer_features_hg38_k21.parquet", "kmer_features_hg38_k51.parquet"]:
        if os.path.exists(fn):
            d = pd.read_parquet(fn)
            gf = gf.merge(d, on="gene", how="left", suffixes=("", "_dup"))
            gf = gf[[c for c in gf.columns if not c.endswith("_dup")]]
            print(f"joined {fn}: +{d.shape[1]-1} cols -> {gf.shape}")
        else:
            print(f"MISSING {fn} — features from it will be absent")
    panel = pd.read_csv("locus_panel.csv")[["gene", "panel_class"]]
    gf = gf.merge(panel, on="gene", how="left")
    # clinical relevance universe from ClinVar: gene has >=1 P/LP allele, or a curated
    # gene-disease relationship. This is the population in which CMRG membership is a
    # meaningful hardness label — genome-wide, non-CMRG includes thousands of genes
    # that are hard but were never curated because they are not clinically actionable.
    if os.path.exists("clinvar_gene_summary.txt"):
        cvs = pd.read_csv("clinvar_gene_summary.txt", sep="\t", skiprows=1, low_memory=False)
        cvs.columns = [c.lstrip("#") for c in cvs.columns]
        plp = pd.to_numeric(cvs.Alleles_reported_Pathogenic_Likely_pathogenic,
                            errors="coerce").fillna(0)
        clin = set(cvs.loc[plp > 0, "Symbol"])
        if os.path.exists("clinvar_gene_condition.txt"):
            cvc = pd.read_csv("clinvar_gene_condition.txt", sep="\t", low_memory=False)
            cvc.columns = [c.lstrip("#") for c in cvc.columns]
            clin |= set(cvc.AssociatedGenes.dropna())
        gf["is_clinical"] = gf.gene.isin(clin)
        print(f"clinical universe: {int(gf.is_clinical.sum())} of {len(gf)} genes")
    else:
        gf["is_clinical"] = True
    return gf


def pick_uniq_col(gf):
    for c in ["kmer51_uniq_frac", "kmer21_uniq_frac"]:
        if c in gf.columns and gf[c].notna().mean() > 0.5:
            print(f"uniqueness column: {c}")
            return c
    return "kmer21_uniq_frac"


FEATURE_COLS = [
    "segdup_cov", "segdup_n", "segdup_max_fracMatch", "segdup_max_len",
    "str_cov", "str_n", "str_max_consensusSize", "str_max_period", "str_max_copyNum",
    "str_max_len", "sat_cov", "longline_cov", "dist_to_gap", "n_paralog_loci",
    "best_paralog_identity", "max_paralog_span", "span",
    "par_n_records", "par_n_partner_loci", "par_max_identity", "par_identity_2nd",
    "par_weighted_identity", "par_cn_estimate", "par_union_bp", "par_maxrec_len",
    "par_intrachrom_frac",
    "str_top_perMatch", "str_top_consensusSize", "str_top_copyNum", "str_top_len",
    "str_max_perMatch", "str_bp_ge1kb",
    "gc_frac", "gc_min_1kb", "gc_max_1kb", "hp_longest", "hp_frac_ge6",
    "hp_frac_ge10", "n_frac",
    "kmer21_uniq_frac", "kmer21_frac_mult_ge2", "kmer21_frac_mult_ge5",
    "kmer21_mult_p90", "kmer21_longest_nonuniq_run",
    "kmer51_uniq_frac", "kmer51_frac_mult_ge2", "kmer51_frac_mult_ge5",
    "kmer51_mult_p90", "kmer51_longest_nonuniq_run",
]


def main():
    os.makedirs(OUT, exist_ok=True)
    gf = load_all()
    uq = pick_uniq_col(gf)
    K = 51 if uq.startswith("kmer51") else 21
    # the marker-free branch must use the SAME k as the uniqueness column
    for suf in ["uniq_frac", "longest_nonuniq_run", "mult_median"]:
        gf[f"kmer51_{suf}"] = gf[f"kmer{K}_{suf}"]
    print(f"=== design matrix (marker-free branch on k={K}) ===")
    res = run_matrix(gf, uniq_col=uq)
    G = gf.merge(res.drop(columns=["gene"]).set_index(res.index), left_index=True,
                 right_index=True)
    G["risk_mech"] = 1.0 - G[f"p_resolve__{PRIMARY_DESIGN}"]

    # Label universes. `cmrg_clinical` is the scientifically defensible version of the
    # GIAB label: CMRG curation only ever considered clinically relevant genes, so
    # scoring it genome-wide puts thousands of never-curated hard genes (OR, GOLGA,
    # PRAME, NBPF families) into the negative class and measures the wrong thing.
    clin = G.is_clinical.values.astype(bool)
    labels = {
        "cmrg": (G.is_cmrg.astype(int).values, np.ones(len(G), bool)),
        "cmrg_clinical": (G.is_cmrg.astype(int).values, clin),
    }
    if "xr_hard" in G:
        labels["xref_hard"] = (G.xr_hard.fillna(False).astype(int).values,
                               np.ones(len(G), bool))
        labels["xref_hard_clinical"] = (G.xr_hard.fillna(False).astype(int).values, clin)

    feats = [c for c in FEATURE_COLS if c in G.columns]
    print(f"feature matrix: {len(feats)} cols")
    X = G[feats].values

    report, calib_store, rel_store = [], {}, {}
    for lname, (yfull, mask) in labels.items():
        idx = np.flatnonzero(mask)
        y = yfull[idx]
        print(f"=== label {lname}: n_pos={y.sum()} / {len(y)} ===")
        rm = G.risk_mech.values[idx]
        # two-parameter logit link (Platt) — reported for comparison
        oof_platt, th_full = C.cv_calibrate(rm, y)
        # isotonic link — monotone but flexible; this is the calibrator we ship
        oof_mech, iso_full = C.cv_calibrate_isotonic(rm, y)
        calib_store[lname] = dict(theta=[float(x) for x in th_full],
                                  idx=idx, oof=oof_mech, y=y)
        G[f"risk_cal_platt_{lname}"] = C.apply_platt(G.risk_mech.values, th_full)
        G[f"risk_cal_{lname}"] = iso_full.predict(G.risk_mech.values)
        r_platt = C.evaluate(rm, y, f"mech_platt[{lname}]", calibrated=oof_platt)
        r_iso = C.evaluate(rm, y, f"mech_calibrated[{lname}]", calibrated=oof_mech)
        for row, oof in ((r_platt, oof_platt), (r_iso, oof_mech)):
            e, n = C.ece_restricted(oof, y, rm)
            row["ece_risk_gt_1e6"] = e
            row["n_risk_gt_1e6"] = n
        report.append(r_iso); report.append(r_platt)
        report.append(C.evaluate(G.segdup_cov.values[idx], y, f"segdup_cov[{lname}]"))
        report.append(C.evaluate(G.kmer21_frac_mult_ge2.values[idx], y,
                                 f"kmer_nonuniq_frac[{lname}]"))
        if not lname.startswith("cmrg"):
            report.append(C.evaluate(G.is_cmrg.astype(float).values[idx], y,
                                     f"is_cmrg[{lname}]"))
        oof_lr, _ = C.cv_logistic(X[idx], y)
        r_lr = C.evaluate(oof_lr, y, f"logistic_full[{lname}]", calibrated=oof_lr)
        e, n = C.ece_restricted(oof_lr, y, rm)
        r_lr["ece_risk_gt_1e6"] = e; r_lr["n_risk_gt_1e6"] = n
        report.append(r_lr)
        rel_store[f"platt_{lname}"] = C.reliability(oof_platt, y)
        lrcol = np.full(len(G), np.nan); lrcol[idx] = oof_lr
        G[f"risk_logistic_{lname}"] = lrcol
        oofcol = np.full(len(G), np.nan); oofcol[idx] = oof_mech
        G[f"risk_cal_oof_{lname}"] = oofcol
        rel_store[f"mech_{lname}"] = C.reliability(oof_mech, y)
        rel_store[f"logistic_{lname}"] = C.reliability(oof_lr, y)
        # reliability restricted to loci where the model makes a non-trivial
        # prediction; the unrestricted table is dominated by the risk~0 mass point
        sel = rm > 1e-6
        if sel.sum() >= 60:
            rel_store[f"mechR_{lname}"] = C.reliability(oof_mech[sel], y[sel],
                                                        n_bins=8, min_n=25)
            rel_store[f"plattR_{lname}"] = C.reliability(oof_platt[sel], y[sel],
                                                         n_bins=8, min_n=25)
            rel_store[f"logisticR_{lname}"] = C.reliability(oof_lr[sel], y[sel],
                                                            n_bins=8, min_n=25)
        # mechanistic terms alone, for attribution of where the signal comes from
        report.append(C.evaluate(1 - G[f"p_span__{PRIMARY_DESIGN}"].values[idx], y,
                                 f"span_term_only[{lname}]"))
        report.append(C.evaluate(1 - G[f"p_assign__{PRIMARY_DESIGN}"].values[idx], y,
                                 f"assign_term_only[{lname}]"))

    rep = pd.DataFrame(report)
    rep.to_csv(f"{OUT}/model_comparison.csv", index=False)
    print(rep[["model", "n", "n_pos", "auc", "auc_lo", "auc_hi", "pr_auc",
               "top10_odds_ratio"]].to_string())

    for k, v in rel_store.items():
        v.to_csv(f"{OUT}/reliability_{k}.csv", index=False)
    with open(f"{OUT}/calibration_params.json", "w") as fh:
        json.dump({k: v["theta"] for k, v in calib_store.items()}, fh, indent=2)

    G.to_parquet(f"{OUT}/gene_risk_full.parquet", index=False)
    print("wrote", f"{OUT}/gene_risk_full.parquet", G.shape)
    return G, rep


if __name__ == "__main__":
    main()
