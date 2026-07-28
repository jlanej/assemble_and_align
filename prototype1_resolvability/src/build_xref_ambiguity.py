#!/usr/bin/env python
"""
STEP C — an EMPIRICAL hardness label independent of GIAB curation:
cross-reference placement ambiguity between two finished human references.

Rationale. GRCh38 and T2T-CHM13v2.0 are both high-quality assemblies of human
sequence. If a GRCh38 locus cannot be placed unambiguously into CHM13 — it
multi-maps, its best alignment has low MAPQ, its alignment is broken into many
pieces, or competing secondary alignments score nearly as well as the primary —
then aligners cannot reliably decide where that sequence belongs even in the
easiest possible case (two curated references, no sequencing error, no
haplotype divergence beyond one individual's). Any real assembly-to-reference
alignment inherits that ambiguity plus its own noise. This is therefore a lower
bound on locus difficulty, measured rather than curated.

Method. For each gene, extract GRCh38 gene body +/- 10 kb, align to hs1
(T2T-CHM13v2.0) with minimap2 -x asm5 (finished-to-finished divergence regime),
reporting up to 20 secondary alignments, then measure per query:
  xr_n_aln            total alignment records
  xr_n_secondary      secondary (non-primary) records
  xr_primary_mapq     MAPQ of the primary alignment (0 = ambiguous placement)
  xr_mapq0            primary MAPQ == 0
  xr_best_dv          per-base divergence of the primary alignment (minimap2 de:f)
  xr_cov_primary      query fraction covered by the primary alignment
  xr_cov_all          query fraction covered by the union of all alignments
  xr_n_distinct_loci  distinct target loci hit (merged within 100 kb)
  xr_score_margin     (primary AS - best secondary AS) / primary AS; 0 means a
                      competing placement scores as well as the chosen one
  xr_n_chunks         primary-strand alignment blocks for this query, i.e. how
                      fragmented the placement is
  xr_unplaced         no alignment at all

Composite label `xr_hard`: a locus is called cross-reference-hard if the primary
placement is ambiguous or incomplete:
   MAPQ == 0  OR  score margin < 0.02  OR  primary coverage < 0.90  OR unplaced.
The threshold set is declared here and applied uniformly; the continuous terms are
exported too so the label definition can be varied downstream.
"""
import numpy as np
import pandas as pd
import pysam
import subprocess
import sys
import os

REF_Q = "data/seq/hg38.fa.bgz"
REF_T = "data/seq/hs1.fa.bgz"
FLANK = 10_000
MAXWIN = 400_000     # cap very long genes; a 400 kb probe is ample for placement
THREADS = 8


def write_queries(gf, fn):
    fa = pysam.FastaFile(REF_Q)
    n = 0
    with open(fn, "w") as out:
        for chrom, sub in gf.groupby("chrom", sort=True):
            clen = fa.get_reference_length(chrom)
            for gene, s, e in zip(sub.gene.values, sub.txStart.values, sub.txEnd.values):
                lo = max(0, int(s) - FLANK); hi = min(clen, int(e) + FLANK)
                if hi - lo > MAXWIN:
                    mid = (lo + hi) // 2
                    lo, hi = mid - MAXWIN // 2, mid + MAXWIN // 2
                seq = fa.fetch(chrom, lo, hi).upper()
                if seq.count("N") == len(seq):
                    continue
                out.write(f">{gene}|{chrom}:{lo}-{hi}\n")
                for i in range(0, len(seq), 80):
                    out.write(seq[i:i + 80] + "\n")
                n += 1
    print(f"wrote {n} query windows to {fn}", flush=True)
    return n


def run_minimap2(qfn, paf):
    # -p 0.05 so near-tie competing placements are actually REPORTED, -N 50 to keep
    # them; asm5 is the finished-to-finished divergence regime for two human refs.
    cmd = ["minimap2", "-x", "asm5", "-t", str(THREADS), "-N", "50", "-p", "0.05",
           "--secondary=yes", "-c", REF_T, qfn]
    print(" ".join(cmd), flush=True)
    with open(paf, "w") as fh, open(paf + ".log", "w") as lg:
        subprocess.run(cmd, stdout=fh, stderr=lg, check=True)
    print(f"PAF lines: {sum(1 for _ in open(paf)):,}", flush=True)


def merge_len(iv, gap=0):
    if not iv:
        return 0
    xs = sorted(iv); tot = 0; cs, ce = xs[0]
    for s, e in xs[1:]:
        if s <= ce + gap:
            ce = max(ce, e)
        else:
            tot += ce - cs; cs, ce = s, e
    return tot + ce - cs


def parse_paf(paf, genes):
    per = {}
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        qname, qlen, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
        tname, ts, te, mapq = f[5], int(f[7]), int(f[8]), int(f[11])
        tags = dict()
        for t in f[12:]:
            k, _, v = t.split(":", 2)
            tags[k] = v
        tp = tags.get("tp", "P")
        AS = float(tags.get("AS", 0))
        dv = float(tags.get("de", tags.get("dv", "nan")))
        s1 = float(tags.get("s1", "nan"))
        s2 = float(tags.get("s2", "nan"))
        g = qname.split("|")[0]
        d = per.setdefault(g, dict(qlen=qlen, recs=[]))
        d["recs"].append(dict(qs=qs, qe=qe, t=tname, ts=ts, te=te, mapq=mapq,
                             tp=tp, AS=AS, dv=dv, s1=s1, s2=s2))
    rows = []
    for g in genes:
        d = per.get(g)
        r = dict(gene=g, xr_n_aln=0, xr_n_secondary=0, xr_primary_mapq=np.nan,
                 xr_mapq0=np.nan, xr_best_dv=np.nan, xr_cov_primary=np.nan,
                 xr_cov_all=np.nan, xr_n_distinct_loci=0, xr_score_margin=np.nan,
                 xr_n_chunks=0, xr_unplaced=True, xr_qlen=np.nan,
                 xr_chain_ratio=np.nan, xr_s1=np.nan, xr_s2=np.nan)
        if d is None:
            rows.append(r); continue
        recs = d["recs"]; qlen = d["qlen"]
        prim = [x for x in recs if x["tp"] == "P"]
        sec = [x for x in recs if x["tp"] != "P"]
        r.update(xr_qlen=qlen, xr_n_aln=len(recs), xr_n_secondary=len(sec),
                 xr_unplaced=False)
        r["xr_cov_all"] = merge_len([(x["qs"], x["qe"]) for x in recs]) / qlen
        if prim:
            best = max(prim, key=lambda x: x["AS"])
            chunk = [x for x in prim if x["t"] == best["t"]
                     and min(x["te"], best["te"] + 2_000_000) > max(x["ts"], best["ts"] - 2_000_000)]
            r["xr_primary_mapq"] = float(best["mapq"])
            r["xr_mapq0"] = float(best["mapq"] == 0)
            r["xr_best_dv"] = best["dv"]
            r["xr_cov_primary"] = merge_len([(x["qs"], x["qe"]) for x in chunk]) / qlen
            r["xr_n_chunks"] = len(chunk)
            comp = [x["AS"] for x in recs if x is not best]
            if comp and best["AS"] > 0:
                r["xr_score_margin"] = (best["AS"] - max(comp)) / best["AS"]
            elif best["AS"] > 0:
                r["xr_score_margin"] = 1.0
            # minimap2 chaining scores on the primary record: s1 = best chain score,
            # s2 = best chain score of the competing (second-best) placement. The
            # ratio s2/s1 is the aligner's own internal ambiguity measure and is
            # populated even when MAPQ is 60 and no secondary record is emitted.
            r["xr_s1"], r["xr_s2"] = best["s1"], best["s2"]
            if np.isfinite(best["s1"]) and best["s1"] > 0:
                r["xr_chain_ratio"] = (0.0 if not np.isfinite(best["s2"])
                                       else best["s2"] / best["s1"])
        loci = []
        for x in recs:
            loci.append((x["t"], x["ts"], x["te"]))
        keys = set()
        for t in sorted({l[0] for l in loci}):
            xs = sorted((s, e) for c, s, e in loci if c == t)
            cs, ce = xs[0]
            for s, e in xs[1:]:
                if s <= ce + 100_000:
                    ce = max(ce, e)
                else:
                    keys.add((t, cs, ce)); cs, ce = s, e
            keys.add((t, cs, ce))
        r["xr_n_distinct_loci"] = len(keys)
        rows.append(r)
    out = pd.DataFrame(rows)
    # Composite label. The dominant continuous term is xr_chain_ratio = s2/s1: how
    # close the best COMPETING placement in CHM13 comes to the chosen one. A ratio
    # >= 0.5 means a rival locus explains half the chaining evidence, i.e. placement
    # rests on a minority of the anchors. Thresholds declared here, applied uniformly.
    out["xr_hard"] = (out.xr_unplaced
                      | (out.xr_mapq0 == 1)
                      | (out.xr_chain_ratio.fillna(0) >= 0.5)
                      | (out.xr_score_margin.fillna(1) < 0.02)
                      | (out.xr_cov_primary.fillna(1) < 0.90))
    return out


def main():
    gf = pd.read_parquet("gene_features_hg38.parquet")
    qfn, paf = "xref_queries.fa", "xref_hg38_to_hs1.paf"
    if not os.path.exists(qfn) or os.path.getsize(qfn) == 0:
        write_queries(gf, qfn)
    if not os.path.exists(paf) or os.path.getsize(paf) == 0:
        run_minimap2(qfn, paf)
    out = parse_paf(paf, list(gf.gene.values))
    out.to_parquet("xref_ambiguity_hg38_hs1.parquet", index=False)
    print(out.shape, "xr_hard:", int(out.xr_hard.sum()),
          "unplaced:", int(out.xr_unplaced.sum()),
          "mapq0:", int((out.xr_mapq0 == 1).sum()))


if __name__ == "__main__":
    main()
