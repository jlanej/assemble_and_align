#!/usr/bin/env python
"""
STEP C export — per-locus risk track and gene tables.

Outputs (in out/):
  locus_risk_hg38.bed            BED9, sorted, score column = calibrated risk x 1000
  gene_risk_table.csv.gz         every gene: annotation features + P(resolve) per
                                 design + calibrated risk + limiting element +
                                 dominant term + route regime + empirical labels
  highest_risk_clinical.csv      ranked highest-risk clinically relevant genes
  panel_risk_table.csv           the 79-gene panel, all designs
  per_class_summary.csv          per-panel-class summary rows
"""
import numpy as np
import pandas as pd
import resolvability_engine as E
import sensitivity as S

OUT = "out"
PRIMARY_DESIGN = "ont_ul_40x"
LABEL_DESIGNS = [f"{p}_{c}x" for p, c in E.DESIGNS] + [E.COMBINED[0]]


def main():
    G = pd.read_parquet(f"{OUT}/gene_risk_full.parquet")
    terms = E.build_locus_terms(G)
    anchor = E.effective_anchor(G.kmer51_uniq_frac.values)

    # Recompute every p_resolve/p_span/p_assign column from the engine rather than
    # trusting the ones already in the parquet. The parquet is written by
    # run_prototype1 and then re-written here, so a stale column from an earlier
    # engine version can otherwise survive into the exports unnoticed.
    fresh = E.run_matrix(G, uniq_col="kmer51_uniq_frac")
    for c in fresh.columns:
        if c != "gene":
            G[c] = fresh[c].values
    # The pooled design must be at least as good as EACH OF ITS OWN ARMS. It is not
    # expected to beat designs it does not contain (e.g. ONT-UL at 60x).
    for plat, cov in (E.COMBINED[1], E.COMBINED[2]):
        d = G[f"p_resolve__{E.COMBINED[0]}"].values - G[f"p_resolve__{plat}_{cov}x"].values
        assert d.min() > -1e-9, f"combined worse than its own arm {plat}_{cov}x"

    # route regime per design
    for plat, cov in E.DESIGNS:
        tag = f"{plat}_{cov}x"
        d = S.route_decomposition(terms, anchor, plat, cov)
        G[f"regime__{tag}"] = d["regime"]
        G[f"span_route__{tag}"] = d["span"]
        G[f"tile_route__{tag}"] = d["tile"]

    risk_col = "risk_cal_xref_hard"        # calibrated against the measured label
    G["risk_calibrated"] = G[risk_col]
    G["risk_rank"] = G.risk_calibrated.rank(ascending=False, method="min").astype(int)

    # ---- BED9 track --------------------------------------------------------
    bed = pd.DataFrame(dict(
        chrom=G.chrom, start=G.txStart.astype(int), end=G.txEnd.astype(int),
        name=G.gene,
        score=np.clip(np.round(G.risk_calibrated * 1000), 0, 1000).astype(int),
        strand=G.strand,
        thickStart=G.txStart.astype(int), thickEnd=G.txEnd.astype(int),
        itemRgb=[rgb(v) for v in G.risk_calibrated.values]))
    ckey = bed.chrom.str.replace("chr", "", regex=False)
    order = np.lexsort((bed.start.values,
                        pd.Categorical(ckey, categories=[str(i) for i in range(1, 23)]
                                       + ["X", "Y", "M"], ordered=True).codes))
    bed = bed.iloc[order].reset_index(drop=True)
    hdr = ('track name="asm_locus_risk" description="A-priori per-locus assembly '
           'resolvability risk (1-P(resolve)), calibrated against hg38-to-CHM13 '
           f'placement ambiguity; design={PRIMARY_DESIGN}" itemRgb="On" useScore=0\n')
    with open(f"{OUT}/locus_risk_hg38.bed", "w") as fh:
        fh.write(hdr)
        bed.to_csv(fh, sep="\t", header=False, index=False)
    print(f"BED: {len(bed)} rows")

    # ---- full gene table ---------------------------------------------------
    keep = ["gene", "chrom", "txStart", "txEnd", "strand", "span", "panel_class",
            "is_cmrg", "cmrg_sv", "cmrg_smv", "is_clinical", "xr_hard",
            "xr_chain_ratio", "xr_n_secondary", "xr_primary_mapq", "xr_cov_primary",
            "xr_n_distinct_loci",
            "segdup_cov", "segdup_max_fracMatch", "str_cov", "str_max_copyNum",
            "sat_cov", "longline_cov", "dist_to_gap",
            "par_n_partner_loci", "par_max_identity", "par_identity_2nd",
            "par_weighted_identity", "par_cn_estimate", "par_top_partner",
            "par_maxrec_len", "str_top_perMatch", "str_top_consensusSize",
            "str_top_copyNum", "str_top_len",
            "gc_frac", "gc_min_1kb", "gc_max_1kb", "hp_longest", "hp_frac_ge6",
            "n_frac",
            "kmer21_uniq_frac", "kmer21_frac_mult_ge2", "kmer21_longest_nonuniq_run",
            "kmer51_uniq_frac", "kmer51_frac_mult_ge2", "kmer51_longest_nonuniq_run",
            "kmer51_mult_p90",
            "sd_len", "sd_id", "sd_cn", "st_len", "st_id", "st_cn",
            "mf_len", "mf_id", "mf_cn", "anchor_eff",
            "risk_mech", "risk_calibrated", "risk_rank",
            "risk_cal_cmrg", "risk_cal_cmrg_clinical", "risk_cal_xref_hard"]
    for tag in LABEL_DESIGNS:
        keep += [f"p_resolve__{tag}", f"p_span__{tag}", f"p_assign__{tag}",
                 f"limiting__{tag}", f"dominant__{tag}"]
        if f"regime__{tag}" in G:
            keep += [f"regime__{tag}", f"span_route__{tag}", f"tile_route__{tag}"]
    keep = [c for c in keep if c in G.columns]
    T = G[keep].sort_values("risk_rank")
    T.to_csv(f"{OUT}/gene_risk_table.csv.gz", index=False, compression="gzip")
    print(f"gene table: {T.shape}")

    # ---- highest-risk clinically relevant genes ----------------------------
    hi = T[T.is_clinical].head(200)
    hi.to_csv(f"{OUT}/highest_risk_clinical.csv", index=False)

    # ---- panel table -------------------------------------------------------
    T[T.panel_class.notna()].to_csv(f"{OUT}/panel_risk_table.csv", index=False)

    # ---- per-class summary -------------------------------------------------
    rows = []
    for cls, sub in G[G.panel_class.notna()].groupby("panel_class"):
        r = dict(stratum=cls, n=len(sub))
        for tag in ["hifi_revio_30x", "ont_r1041_std_30x", "ont_ul_30x",
                    "ont_ul_40x", "ont_ul_60x", E.COMBINED[0]]:
            if f"p_resolve__{tag}" in sub:
                r[f"median_p_resolve_{tag}"] = float(sub[f"p_resolve__{tag}"].median())
                r[f"n_hard_{tag}"] = int((sub[f"p_resolve__{tag}"] < 0.5).sum())
        r["median_risk_calibrated"] = float(sub.risk_calibrated.median())
        r["n_cmrg"] = int(sub.is_cmrg.sum())
        r["n_xref_hard"] = int(sub.xr_hard.fillna(False).sum())
        r["median_par_max_identity"] = float(sub.par_max_identity.median())
        r["median_kmer51_uniq_frac"] = float(sub.kmer51_uniq_frac.median())
        rows.append(r)
    # genome-wide reference row
    r = dict(stratum="all_genes_genomewide", n=len(G))
    for tag in ["hifi_revio_30x", "ont_r1041_std_30x", "ont_ul_30x", "ont_ul_40x",
                "ont_ul_60x", E.COMBINED[0]]:
        if f"p_resolve__{tag}" in G:
            r[f"median_p_resolve_{tag}"] = float(G[f"p_resolve__{tag}"].median())
            r[f"n_hard_{tag}"] = int((G[f"p_resolve__{tag}"] < 0.5).sum())
    r.update(median_risk_calibrated=float(G.risk_calibrated.median()),
             n_cmrg=int(G.is_cmrg.sum()), n_xref_hard=int(G.xr_hard.fillna(False).sum()),
             median_par_max_identity=float(G.par_max_identity.median()),
             median_kmer51_uniq_frac=float(G.kmer51_uniq_frac.median()))
    rows.append(r)
    pd.DataFrame(rows).to_csv(f"{OUT}/per_class_summary.csv", index=False)
    G.to_parquet(f"{OUT}/gene_risk_full.parquet", index=False)
    print("exports written")
    return T


def rgb(v):
    """Risk -> a colour-blind-safe blue(low) to orange(high) ramp for the BED track."""
    if not np.isfinite(v):
        return "128,128,128"
    v = float(np.clip(v, 0, 1))
    lo = np.array([49, 104, 175]); hi = np.array([214, 96, 21])
    c = (lo + (hi - lo) * v).astype(int)
    return f"{c[0]},{c[1]},{c[2]}"


if __name__ == "__main__":
    main()
