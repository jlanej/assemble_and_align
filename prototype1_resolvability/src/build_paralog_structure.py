#!/usr/bin/env python
"""
STEP A extension 3 — real paralog partner structure per gene from genomicSuperDups.

The existing parquet has only summary terms (best_paralog_identity, n_paralog_loci).
The resolvability model needs the actual partner set, because P(assign) depends on
(a) the identity to the MOST SIMILAR competing copy, which is what a read must be
distinguished from, and (b) how MANY competing copies there are.

For each gene window (txStart-10kb, txEnd+10kb) we collect every segdup record whose
GRCh38 interval overlaps the window, and derive:
  par_n_records          overlapping segdup alignments
  par_n_partner_loci     distinct partner loci (partner intervals merged if they
                         overlap or are within 10 kb of each other)
  par_max_identity       max fracMatch = identity to the most similar copy
  par_max_identity_indel max fracMatchIndel of that same record
  par_identity_2nd       identity to the second most similar DISTINCT partner locus
  par_top_partner        chrom:start-end of the most similar partner
  par_top_partner_len    aligned length of the most similar partner alignment
  par_weighted_identity  identity weighted by overlap with the gene body, so a
                         high-identity dup that barely clips the gene does not
                         dominate a lower-identity dup that covers it entirely
  par_cn_estimate        1 + par_n_partner_loci = estimated copy number of the
                         ambiguous element (haploid)
  par_intrachrom_frac    fraction of partner loci on the same chromosome
  par_union_bp           bases of the gene window inside any segdup
  par_maxrec_len         longest overlapping segdup record (GRCh38 side)
Also writes the full long-form partner table for the panel loci.
"""
import numpy as np
import pandas as pd

PRIMARY = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
FLANK = 10_000
MERGE_GAP = 10_000

SDCOLS = ["bin", "chrom", "chromStart", "chromEnd", "name", "score", "strand", "otherChrom",
          "otherStart", "otherEnd", "otherSize", "uid", "posBasesHit", "testResult", "verdict",
          "chits", "ccov", "alignfile", "alignL", "indelN", "indelS", "alignB", "matchB",
          "mismatchB", "transitionsB", "transversionsB", "fracMatch", "fracMatchIndel",
          "jcK", "k2K"]


def merge_intervals(iv, gap=MERGE_GAP):
    """iv: list of (chrom, start, end). Returns merged list."""
    out = []
    for chrom in sorted({c for c, _, _ in iv}):
        xs = sorted((s, e) for c, s, e in iv if c == chrom)
        cs, ce = xs[0]
        for s, e in xs[1:]:
            if s <= ce + gap:
                ce = max(ce, e)
            else:
                out.append((chrom, cs, ce)); cs, ce = s, e
        out.append((chrom, cs, ce))
    return out


def main():
    gf = pd.read_parquet("gene_features_hg38.parquet")
    sd = pd.read_csv("data/ucsc/genomicSuperDups.txt.gz", sep="\t", names=SDCOLS,
                     dtype={"chrom": str, "otherChrom": str}, low_memory=False)
    sd = sd[sd.chrom.isin(PRIMARY)].reset_index(drop=True)
    print(f"segdup records on primary chroms: {len(sd):,}")

    panel = set(pd.read_csv("locus_panel.csv").gene)
    rows, long_rows = [], []
    for chrom, sub_g in gf.groupby("chrom", sort=True):
        s = sd[sd.chrom == chrom].sort_values("chromStart")
        st, en = s.chromStart.values, s.chromEnd.values
        fm, fmi = s.fracMatch.values, s.fracMatchIndel.values
        oc, os_, oe = s.otherChrom.values, s.otherStart.values, s.otherEnd.values
        alen = (en - st)
        for gene, gs, ge in zip(sub_g.gene.values, sub_g.txStart.values, sub_g.txEnd.values):
            a, b = max(0, int(gs) - FLANK), int(ge) + FLANK
            rec = dict(gene=gene, par_n_records=0, par_n_partner_loci=0,
                       par_max_identity=np.nan, par_max_identity_indel=np.nan,
                       par_identity_2nd=np.nan, par_top_partner="",
                       par_top_partner_len=np.nan, par_weighted_identity=np.nan,
                       par_cn_estimate=1, par_intrachrom_frac=np.nan,
                       par_union_bp=0.0, par_maxrec_len=0.0)
            if len(s):
                h = np.searchsorted(st, b, side="right")
                cand = np.nonzero(en[:h] > a)[0] if h else np.array([], int)
            else:
                cand = np.array([], int)
            if cand.size:
                ov = np.minimum(en[cand], b) - np.maximum(st[cand], a)
                rec["par_n_records"] = int(cand.size)
                rec["par_maxrec_len"] = float(alen[cand].max())
                rec["par_union_bp"] = float(sum(e - x for _, x, e in merge_intervals(
                    [(chrom, int(max(st[i], a)), int(min(en[i], b))) for i in cand], gap=0)))
                parts = merge_intervals([(oc[i], int(os_[i]), int(oe[i])) for i in cand])
                rec["par_n_partner_loci"] = len(parts)
                rec["par_cn_estimate"] = 1 + len(parts)
                rec["par_intrachrom_frac"] = float(np.mean([c == chrom for c, _, _ in parts]))
                # identity per distinct partner locus = max fracMatch of records hitting it
                best = {}
                for i in cand:
                    key = None
                    for p in parts:
                        if oc[i] == p[0] and os_[i] < p[2] and oe[i] > p[1]:
                            key = p; break
                    if key is None:
                        key = (oc[i], int(os_[i]), int(oe[i]))
                    if key not in best or fm[i] > best[key][0]:
                        best[key] = (fm[i], fmi[i], alen[i])
                ranked = sorted(best.items(), key=lambda kv: -kv[1][0])
                rec["par_max_identity"] = float(ranked[0][1][0])
                rec["par_max_identity_indel"] = float(ranked[0][1][1])
                rec["par_top_partner"] = f"{ranked[0][0][0]}:{ranked[0][0][1]}-{ranked[0][0][2]}"
                rec["par_top_partner_len"] = float(ranked[0][1][2])
                if len(ranked) > 1:
                    rec["par_identity_2nd"] = float(ranked[1][1][0])
                # gene-body-overlap weighted identity
                gov = np.maximum(0, np.minimum(en[cand], ge) - np.maximum(st[cand], gs))
                w = gov if gov.sum() > 0 else ov
                rec["par_weighted_identity"] = float(np.average(fm[cand], weights=w)) \
                    if w.sum() > 0 else float(fm[cand].max())
                if gene in panel:
                    for (pc, ps, pe), (f, fi, al) in ranked:
                        long_rows.append(dict(gene=gene, gene_chrom=chrom,
                                              gene_start=int(gs), gene_end=int(ge),
                                              partner_chrom=pc, partner_start=ps,
                                              partner_end=pe, partner_span=pe - ps,
                                              identity=f, identity_indel=fi,
                                              align_len=al,
                                              same_chrom=bool(pc == chrom)))
            rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_parquet("paralog_structure_hg38.parquet", index=False)
    pd.DataFrame(long_rows).sort_values(["gene", "identity"], ascending=[True, False]) \
        .to_csv("panel_paralog_partners.csv", index=False)
    print(out.shape, "genes with >=1 partner:", int((out.par_n_partner_loci > 0).sum()))
    print("panel partner rows:", len(long_rows))


if __name__ == "__main__":
    main()
