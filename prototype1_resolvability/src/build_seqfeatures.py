#!/usr/bin/env python
"""
STEP A extension 1 — sequence-derived per-gene terms from GRCh38.

For every gene in gene_features_hg38.parquet, compute over the gene body plus a
10 kb flank on each side:
  gc_frac              GC / (A+C+G+T)
  gc_min_1kb           minimum GC in any 1 kb window (GC-poor extreme)
  gc_max_1kb           maximum GC in any 1 kb window (GC-rich extreme)
  hp_longest           longest homopolymer run (bp)
  hp_frac_ge6          fraction of bases inside homopolymer runs >= 6 bp
  hp_frac_ge10         fraction of bases inside homopolymer runs >= 10 bp
  n_frac               fraction of N bases (assembly gap / unplaced sequence)

Method: one pass per chromosome. The chromosome is loaded as a byte array, the
per-base homopolymer run length is obtained by run-length encoding the sequence,
and per-gene statistics are slices of those arrays. 1 kb window GC extremes use a
non-overlapping tiling of the interval (windows fully inside the interval only).
"""
import numpy as np
import pandas as pd
import pysam
import sys

REF = "data/seq/hg38.fa.bgz"
FLANK = 10_000
WIN = 1_000

def per_base_run_length(arr):
    """int16 per-base homopolymer run length (clipped at 32767)."""
    n = arr.size
    if n == 0:
        return np.zeros(0, dtype=np.int16)
    change = np.flatnonzero(arr[1:] != arr[:-1]) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [n]))
    lens = (ends - starts).astype(np.int64)
    return np.repeat(np.minimum(lens, 32767).astype(np.int16), lens)

def main():
    gf = pd.read_parquet("gene_features_hg38.parquet")
    fa = pysam.FastaFile(REF)
    rows = []
    for chrom, sub in gf.groupby("chrom", sort=True):
        clen = fa.get_reference_length(chrom)
        seq = np.frombuffer(fa.fetch(chrom).upper().encode(), dtype=np.uint8)
        A, C, G, T, N = (ord(x) for x in "ACGTN")
        is_g = (seq == G) | (seq == C)
        is_acgt = is_g | (seq == A) | (seq == T)
        is_n = ~is_acgt
        rl = per_base_run_length(seq)
        rl = np.where(is_acgt, rl, 0).astype(np.int16)   # runs of N are not homopolymers
        for gene, s, e in zip(sub.gene.values, sub.txStart.values, sub.txEnd.values):
            lo = max(0, int(s) - FLANK)
            hi = min(clen, int(e) + FLANK)
            g = is_g[lo:hi]; ok = is_acgt[lo:hi]; r = rl[lo:hi]
            nb = int(ok.sum()); L = hi - lo
            gc = float(g.sum()) / nb if nb else np.nan
            nw = L // WIN
            if nw >= 1:
                gw = g[: nw * WIN].reshape(nw, WIN).sum(1)
                ow = ok[: nw * WIN].reshape(nw, WIN).sum(1)
                valid = ow >= WIN * 0.9
                if valid.any():
                    f = gw[valid] / ow[valid]
                    gcmin, gcmax = float(f.min()), float(f.max())
                else:
                    gcmin = gcmax = np.nan
            else:
                gcmin = gcmax = np.nan
            rows.append(dict(
                gene=gene, seq_win_len=L, n_frac=1.0 - (nb / L if L else 0),
                gc_frac=gc, gc_min_1kb=gcmin, gc_max_1kb=gcmax,
                hp_longest=int(r.max()) if r.size else 0,
                hp_frac_ge6=float((r >= 6).sum()) / nb if nb else np.nan,
                hp_frac_ge10=float((r >= 10).sum()) / nb if nb else np.nan,
            ))
        del seq, is_g, is_acgt, is_n, rl
        print(f"{chrom} done ({len(sub)} genes)", flush=True)
    out = pd.DataFrame(rows)
    out.to_parquet("seq_features_hg38.parquet", index=False)
    print(out.shape, out.isna().sum().sum())

if __name__ == "__main__":
    main()
