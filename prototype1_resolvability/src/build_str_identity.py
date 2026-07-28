#!/usr/bin/env python
"""
STEP A extension 4 — tandem-repeat UNIT identity per gene.

For a paralogous duplication the ambiguous copies are the two segdup arms and the
relevant identity is segdup fracMatch. For a tandem repeat the ambiguous copies are
the repeat UNITS and the relevant identity is TRF's perMatch (percentage of matches
between adjacent units), which the existing parquet does not carry. Without it the
assignment term cannot be evaluated for VNTR loci, so we add:

  str_top_perMatch      perMatch of the LONGEST overlapping TRF array
  str_top_consensusSize consensus unit size of that array
  str_top_copyNum       copy number of that array
  str_top_len           length of that array
  str_max_perMatch      max perMatch over arrays >= 1 kb (most self-similar array)
  str_bp_ge1kb          total bp in arrays >= 1 kb inside the window
"""
import numpy as np
import pandas as pd

PRIMARY = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
FLANK = 10_000
SRCOLS = ["bin", "chrom", "chromStart", "chromEnd", "name", "period", "copyNum",
          "consensusSize", "perMatch", "perIndel", "score", "A", "C", "G", "T",
          "entropy", "sequence"]


def main():
    gf = pd.read_parquet("gene_features_hg38.parquet")
    sr = pd.read_csv("data/ucsc/simpleRepeat.txt.gz", sep="\t", names=SRCOLS,
                     dtype={"chrom": str}, usecols=["chrom", "chromStart", "chromEnd",
                                                    "period", "copyNum", "consensusSize",
                                                    "perMatch"])
    sr = sr[sr.chrom.isin(PRIMARY)].reset_index(drop=True)
    sr["len"] = sr.chromEnd - sr.chromStart
    print(f"TRF records: {len(sr):,}")
    rows = []
    for chrom, sub_g in gf.groupby("chrom", sort=True):
        s = sr[sr.chrom == chrom].sort_values("chromStart")
        st, en = s.chromStart.values, s.chromEnd.values
        pm, cs_, cn, ln = (s.perMatch.values, s.consensusSize.values,
                           s.copyNum.values, s["len"].values)
        for gene, gs, ge in zip(sub_g.gene.values, sub_g.txStart.values, sub_g.txEnd.values):
            a, b = max(0, int(gs) - FLANK), int(ge) + FLANK
            r = dict(gene=gene, str_top_perMatch=np.nan, str_top_consensusSize=np.nan,
                     str_top_copyNum=np.nan, str_top_len=0.0,
                     str_max_perMatch=np.nan, str_bp_ge1kb=0.0)
            h = np.searchsorted(st, b, side="right") if len(s) else 0
            cand = np.nonzero(en[:h] > a)[0] if h else np.array([], int)
            if cand.size:
                j = cand[np.argmax(ln[cand])]
                r.update(str_top_perMatch=float(pm[j]), str_top_consensusSize=float(cs_[j]),
                         str_top_copyNum=float(cn[j]), str_top_len=float(ln[j]))
                big = cand[ln[cand] >= 1000]
                if big.size:
                    r["str_max_perMatch"] = float(pm[big].max())
                    r["str_bp_ge1kb"] = float(ln[big].sum())
            rows.append(r)
        print(f"  {chrom} ({len(sub_g)})", flush=True)
    out = pd.DataFrame(rows)
    out.to_parquet("str_identity_hg38.parquet", index=False)
    print(out.shape, "arrays>=1kb:", int((out.str_bp_ge1kb > 0).sum()))


if __name__ == "__main__":
    main()
