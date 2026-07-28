#!/usr/bin/env python
"""
Build per-gene assemblability/alignability annotation features on GRCh38.

Inputs (downloaded separately into data/):
  data/ucsc/ncbiRefSeqSelect.txt.gz   RefSeq Select transcripts (~MANE)
  data/ucsc/genomicSuperDups.txt.gz   segmental duplications
  data/ucsc/simpleRepeat.txt.gz       TRF tandem repeats
  data/ucsc/rmsk.txt.gz               RepeatMasker
  data/ucsc/gap.txt.gz                assembly gaps
  data/giab/HG002_GRCh38_CMRG_*.bed   GIAB challenging medically-relevant gene regions

Output:
  gene_features_hg38.parquet          one row per gene symbol, annotation features + CMRG labels
"""
import numpy as np
import pandas as pd

PRIMARY = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
FLANK = 50_000


def load_inputs():
    gcols = ["bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd",
             "exonCount", "exonStarts", "exonEnds", "score", "gene", "cdsStartStat",
             "cdsEndStat", "exonFrames"]
    g = pd.read_csv("data/ucsc/ncbiRefSeqSelect.txt.gz", sep="\t", names=gcols, dtype={"chrom": str})
    g = g[g.chrom.isin(PRIMARY)].copy()
    g["span"] = g.txEnd - g.txStart
    genes = (g.sort_values("span", ascending=False)
               .drop_duplicates("gene")[["gene", "chrom", "txStart", "txEnd", "strand",
                                         "exonCount", "name", "span"]]
               .sort_values(["chrom", "txStart"])
               .reset_index(drop=True))

    sdcols = ["bin", "chrom", "chromStart", "chromEnd", "name", "score", "strand", "otherChrom",
              "otherStart", "otherEnd", "otherSize", "uid", "posBasesHit", "testResult", "verdict",
              "chits", "ccov", "alignfile", "alignL", "indelN", "indelS", "alignB", "matchB",
              "mismatchB", "transitionsB", "transversionsB", "fracMatch", "fracMatchIndel",
              "jcK", "k2K"]
    sd = pd.read_csv("data/ucsc/genomicSuperDups.txt.gz", sep="\t", names=sdcols,
                     dtype={"chrom": str, "otherChrom": str})
    sd = sd[sd.chrom.isin(PRIMARY)].copy()
    sd["len"] = sd.chromEnd - sd.chromStart

    srcols = ["bin", "chrom", "chromStart", "chromEnd", "name", "period", "copyNum",
              "consensusSize", "perMatch", "perIndel", "score", "A", "C", "G", "T",
              "entropy", "sequence"]
    sr = pd.read_csv("data/ucsc/simpleRepeat.txt.gz", sep="\t", names=srcols,
                     dtype={"chrom": str, "sequence": str})
    sr = sr[sr.chrom.isin(PRIMARY)].copy()
    sr["len"] = sr.chromEnd - sr.chromStart

    rmcols = ["bin", "swScore", "milliDiv", "milliDel", "milliIns", "genoName", "genoStart",
              "genoEnd", "genoLeft", "strand", "repName", "repClass", "repFamily", "repStart",
              "repEnd", "repLeft", "id"]
    rm = pd.read_csv("data/ucsc/rmsk.txt.gz", sep="\t", names=rmcols, dtype={"genoName": str},
                     usecols=["genoName", "genoStart", "genoEnd", "repName", "repClass",
                              "repFamily", "milliDiv"])
    rm = rm[rm.genoName.isin(PRIMARY)].copy()
    rm["len"] = rm.genoEnd - rm.genoStart

    gapcols = ["bin", "chrom", "chromStart", "chromEnd", "ix", "n", "size", "type", "bridge"]
    gap = pd.read_csv("data/ucsc/gap.txt.gz", sep="\t", names=gapcols, dtype={"chrom": str})
    gap = gap[gap.chrom.isin(PRIMARY)].copy()

    cmrg_sv = pd.read_csv("data/giab/HG002_GRCh38_CMRG_SV_v1.00.bed", sep="\t",
                          names=["chrom", "start", "end"])
    cmrg_smv = pd.read_csv("data/giab/HG002_GRCh38_CMRG_smallvar_v1.00.bed", sep="\t",
                           names=["chrom", "start", "end"])
    return genes, sd, sr, rm, gap, cmrg_sv, cmrg_smv


def merged_coverage(cs, ce):
    """Total length covered by the union of intervals [cs, ce)."""
    o = np.argsort(cs)
    cs, ce = cs[o], ce[o]
    total = 0
    cur_s, cur_e = cs[0], ce[0]
    for x, y in zip(cs[1:], ce[1:]):
        if x > cur_e:
            total += cur_e - cur_s
            cur_s, cur_e = x, y
        else:
            cur_e = max(cur_e, y)
    return total + (cur_e - cur_s)


def per_gene_features(genes, iv, chrom_col, start_col, end_col, prefix,
                      stat_cols=None, flank=FLANK):
    """Coverage fraction, interval count, max interval length and max of stat_cols
    within each gene window (txStart-flank, txEnd+flank)."""
    stat_cols = stat_cols or []
    out = {f"{prefix}_cov": np.zeros(len(genes)),
           f"{prefix}_n": np.zeros(len(genes), int),
           f"{prefix}_maxlen": np.zeros(len(genes))}
    for s in stat_cols:
        out[f"{prefix}_max_{s}"] = np.full(len(genes), np.nan)

    for chrom, sub_g in genes.groupby("chrom"):
        sub = iv[iv[chrom_col] == chrom]
        if len(sub) == 0:
            continue
        order = np.argsort(sub[start_col].values)
        sub = sub.iloc[order]
        st, en = sub[start_col].values, sub[end_col].values
        stats = {s: sub[s].values for s in stat_cols}
        gs = np.maximum(0, sub_g.txStart.values - flank)
        ge = sub_g.txEnd.values + flank
        hi = np.searchsorted(st, ge, side="right")
        for row, a, b, h in zip(sub_g.index, gs, ge, hi):
            if h == 0:
                continue
            cand = np.nonzero(en[:h] > a)[0]
            if cand.size == 0:
                continue
            cs = np.maximum(st[cand], a)
            ce = np.minimum(en[cand], b)
            keep = ce > cs
            if not keep.any():
                continue
            cs, ce, cand = cs[keep], ce[keep], cand[keep]
            out[f"{prefix}_cov"][row] = merged_coverage(cs, ce) / (b - a)
            out[f"{prefix}_n"][row] = cand.size
            out[f"{prefix}_maxlen"][row] = (en[cand] - st[cand]).max()
            for s in stat_cols:
                out[f"{prefix}_max_{s}"][row] = np.nanmax(stats[s][cand])
    return pd.DataFrame(out, index=genes.index)


def overlap_flag(genes, iv, flank=0):
    flag = np.zeros(len(genes), bool)
    for chrom, sub_g in genes.groupby("chrom"):
        sub = iv[iv.chrom == chrom]
        if len(sub) == 0:
            continue
        order = np.argsort(sub.start.values)
        st, en = sub.start.values[order], sub.end.values[order]
        for row, a0, b0 in zip(sub_g.index, sub_g.txStart.values, sub_g.txEnd.values):
            a, b = max(0, a0 - flank), b0 + flank
            h = np.searchsorted(st, b, side="right")
            if h and np.any(en[:h] > a):
                flag[row] = True
    return flag


def paralog_structure(genes, sd, flank=FLANK):
    """Distinct partner loci, best partner identity, largest paralogous block per gene."""
    n = len(genes)
    npar = np.zeros(n, int)
    bestid = np.full(n, np.nan)
    par_span = np.zeros(n)
    for chrom, sub_g in genes.groupby("chrom"):
        sub = sd[sd.chrom == chrom]
        if len(sub) == 0:
            continue
        order = np.argsort(sub.chromStart.values)
        sub = sub.iloc[order]
        st, en = sub.chromStart.values, sub.chromEnd.values
        fm, oc, os_ = sub.fracMatch.values, sub.otherChrom.values, sub.otherStart.values
        for row, a0, b0 in zip(sub_g.index, sub_g.txStart.values, sub_g.txEnd.values):
            a, b = max(0, a0 - flank), b0 + flank
            h = np.searchsorted(st, b, side="right")
            if h == 0:
                continue
            cand = np.nonzero(en[:h] > a)[0]
            if cand.size == 0:
                continue
            npar[row] = len({(oc[i], os_[i] // 100_000) for i in cand})
            bestid[row] = fm[cand].max()
            par_span[row] = (en[cand] - st[cand]).max()
    return npar, bestid, par_span


def dist_to_gap(genes, gap):
    d = np.full(len(genes), np.inf)
    for chrom, sub_g in genes.groupby("chrom"):
        gp = gap[gap.chrom == chrom]
        if len(gp) == 0:
            continue
        gs, ge = gp.chromStart.values, gp.chromEnd.values
        for row, a, b in zip(sub_g.index, sub_g.txStart.values, sub_g.txEnd.values):
            d[row] = np.maximum(0, np.maximum(gs - b, a - ge)).min()
    return d


def main():
    genes, sd, sr, rm, gap, cmrg_sv, cmrg_smv = load_inputs()

    parts = [genes]
    parts.append(per_gene_features(genes, sd, "chrom", "chromStart", "chromEnd", "segdup",
                                   stat_cols=["fracMatch", "len"]))
    parts.append(per_gene_features(genes, sr, "chrom", "chromStart", "chromEnd", "str",
                                   stat_cols=["consensusSize", "period", "copyNum", "len"]))
    sat = rm[rm.repClass.isin(["Satellite", "Low_complexity"])]
    parts.append(per_gene_features(genes, sat, "genoName", "genoStart", "genoEnd", "sat",
                                   stat_cols=["len"]))
    line = rm[(rm.repClass == "LINE") & (rm.len > 5000)]
    parts.append(per_gene_features(genes, line, "genoName", "genoStart", "genoEnd", "longline",
                                   stat_cols=["len"]))
    G = pd.concat(parts, axis=1)

    G["cmrg_sv"] = overlap_flag(genes, cmrg_sv)
    G["cmrg_smv"] = overlap_flag(genes, cmrg_smv)
    G["is_cmrg"] = G.cmrg_sv | G.cmrg_smv
    G["dist_to_gap"] = dist_to_gap(genes, gap)
    npar, bestid, par_span = paralog_structure(genes, sd)
    G["n_paralog_loci"] = npar
    G["best_paralog_identity"] = bestid
    G["max_paralog_span"] = par_span

    G.to_parquet("gene_features_hg38.parquet", index=False)
    print(f"genes={len(G)} cmrg={int(G.is_cmrg.sum())} "
          f"cmrg_sv={int(G.cmrg_sv.sum())} segdup_genes={int((G.segdup_cov > 0).sum())}")
    return G


if __name__ == "__main__":
    main()
