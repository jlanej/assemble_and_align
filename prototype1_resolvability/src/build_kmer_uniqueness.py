#!/usr/bin/env python
"""
STEP A extension 2 — per-locus k-mer uniqueness on GRCh38.

Genome-wide EXACT multiplicity on a hash-defined 1/S sample of k-mer SPACE
-------------------------------------------------------------------------
Exact multiplicity for all ~3.0e9 k-mers of GRCh38 does not fit in memory here.
Instead we sample k-mer *space*, not k-mer *positions*: a k-mer is retained iff
h(canonical_kmer) % S == 0, where h is a splitmix64 finalizer. Because the
predicate depends only on the k-mer's sequence, EVERY occurrence of a retained
k-mer is retained and every occurrence of a dropped k-mer is dropped. The
multiplicity we report for a retained k-mer is therefore its EXACT multiplicity
over the indexed reference, not an estimate. Only the *set* of k-mers we can
report on is a random 1/S subsample of k-mer space, so a per-locus unique
fraction is an unbiased estimate of the true per-locus unique fraction with
binomial sampling error ~ sqrt(f(1-f)/m), m = retained k-mers in that window.

Indexed reference = the 24 primary GRCh38 chromosomes + chrM only. ALT/decoy/
patch contigs are EXCLUDED on purpose: they are redundant copies of primary
sequence, and counting them would inflate multiplicity for reasons that have
nothing to do with whether a diploid genome can be assembled.

k encoding: k <= 32 uses exact 2-bit packing (collision-free). k > 32 uses an
ntHash-style 64-bit rolling hash of the canonical k-mer; with ~2.5e8 retained
distinct k-mers the expected number of 64-bit collisions is ~3e-3, i.e. none.

Per gene window (gene body +/- 10 kb) we report, for each k:
  kmer{K}_n_sampled            retained k-mers in the window
  kmer{K}_uniq_frac            fraction with reference multiplicity == 1
  kmer{K}_mult_median          median multiplicity
  kmer{K}_mult_p90             90th percentile multiplicity
  kmer{K}_frac_mult_ge2        fraction with multiplicity >= 2
  kmer{K}_frac_mult_ge5        fraction with multiplicity >= 5
  kmer{K}_longest_nonuniq_run  longest consecutive run of retained k-mers with
                               multiplicity >= 2, scaled by S to approximate bp
"""
import numpy as np
import pandas as pd
import pysam
import sys

REF = "data/seq/hg38.fa.bgz"
FLANK = 10_000
SAMPLE_S = 12
BLOCK = 16_000_000
PRIMARY = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y", "M"]]

CODE = np.full(256, 255, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    CODE[b] = i
for i, b in enumerate(b"acgt"):
    CODE[b] = i

U64 = np.uint64
_rng = np.random.default_rng(20240727)
HBASE = _rng.integers(1, 2**63 - 1, size=4, dtype=np.uint64) * U64(2) + U64(1)


def mix64(x):
    x = np.asarray(x, dtype=np.uint64).copy()
    x ^= (x >> U64(30)); x *= U64(0xBF58476D1CE4E5B9)
    x ^= (x >> U64(27)); x *= U64(0x94D049BB133111EB)
    x ^= (x >> U64(31))
    return x


def _rol(v, r):
    r = int(r) % 64
    if r == 0:
        return v
    return (v << U64(r)) | (v >> U64(64 - r))


def canonical_kmers(codes, k):
    """Returns (ids uint64, valid bool) for every k-mer window of `codes`.
    ids are canonical (min of forward / reverse-complement representation)."""
    n = codes.size
    if n < k:
        return np.zeros(0, np.uint64), np.zeros(0, bool)
    bad = codes == 255
    c = np.where(bad, np.uint8(0), codes).astype(np.uint64)
    m = n - k + 1
    if k <= 32:
        fwd = np.zeros(m, np.uint64)
        rev = np.zeros(m, np.uint64)
        for j in range(k):
            fwd = (fwd << U64(2)) | c[j:j + m]
            rev |= (U64(3) - c[k - 1 - j: k - 1 - j + m]) << U64(2 * (k - 1 - j))
        ids = np.minimum(fwd, rev)
    else:
        H = HBASE
        Hc = H[::-1]                       # complement lookup: base b -> H[3-b]
        fwd = np.zeros(m, np.uint64)
        rev = np.zeros(m, np.uint64)
        for j in range(k):
            b = c[j:j + m]
            fwd ^= _rol(H[b], k - 1 - j)
            rev ^= _rol(Hc[b], j)
        ids = np.minimum(mix64(fwd), mix64(rev))
    cb = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
    valid = (cb[k:] - cb[:-k]) == 0
    return ids, valid


def retained(ids, valid, S):
    return valid & ((mix64(ids) % U64(S)) == U64(0))


def build_indexes(fa, ks, chroms, S=SAMPLE_S):
    keep = {k: [] for k in ks}
    for ci, chrom in enumerate(chroms):
        codes = CODE[np.frombuffer(fa.fetch(chrom).encode(), dtype=np.uint8)]
        n = codes.size
        for k in ks:
            for st in range(0, max(1, n - k + 1), BLOCK):
                en = min(n, st + BLOCK + k - 1)
                ids, valid = canonical_kmers(codes[st:en], k)
                if ids.size == 0:
                    continue
                sel = retained(ids, valid, S)
                if sel.any():
                    keep[k].append(ids[sel])
        del codes
        print(f"  idx {ci+1}/{len(chroms)} {chrom} "
              + " ".join(f"k{k}={sum(a.size for a in keep[k]):,}" for k in ks), flush=True)
    out = {}
    for k in ks:
        allk = np.concatenate(keep[k]); keep[k] = None
        u, cnt = np.unique(allk, return_counts=True)
        del allk
        out[k] = (u, np.minimum(cnt, 65535).astype(np.uint16))
        print(f"  k={k}: occ->distinct {u.size:,}  frac_mult1={(cnt == 1).mean():.4f}",
              flush=True)
    return out


def longest_run_true(b):
    if b.size == 0:
        return 0
    d = np.diff(np.concatenate(([0], b.astype(np.int8), [0])))
    s = np.flatnonzero(d == 1); e = np.flatnonzero(d == -1)
    return int((e - s).max()) if s.size else 0


def score_genes(fa, gf, idx, S=SAMPLE_S):
    ks = sorted(idx)
    cols = {}
    for k in ks:
        for suf in ["n_sampled", "uniq_frac", "mult_median", "mult_p90",
                    "frac_mult_ge2", "frac_mult_ge5", "longest_nonuniq_run"]:
            cols[f"kmer{k}_{suf}"] = np.full(len(gf), np.nan)
    pos_of = {g: i for i, g in enumerate(gf.gene.values)}
    for chrom, sub in gf.groupby("chrom", sort=True):
        clen = fa.get_reference_length(chrom)
        codes = CODE[np.frombuffer(fa.fetch(chrom).encode(), dtype=np.uint8)]
        for gene, s, e in zip(sub.gene.values, sub.txStart.values, sub.txEnd.values):
            lo = max(0, int(s) - FLANK); hi = min(clen, int(e) + FLANK)
            w = codes[lo:hi]
            i = pos_of[gene]
            for k in ks:
                u, cnt = idx[k]
                ids, valid = canonical_kmers(w, k)
                if ids.size == 0:
                    continue
                sel = retained(ids, valid, S)
                m = int(sel.sum())
                cols[f"kmer{k}_n_sampled"][i] = m
                if m == 0:
                    continue
                kk = ids[sel]
                p = np.clip(np.searchsorted(u, kk), 0, u.size - 1)
                mult = np.where(u[p] == kk, cnt[p], 1).astype(np.int32)
                cols[f"kmer{k}_uniq_frac"][i] = float((mult == 1).mean())
                cols[f"kmer{k}_mult_median"][i] = float(np.median(mult))
                cols[f"kmer{k}_mult_p90"][i] = float(np.percentile(mult, 90))
                cols[f"kmer{k}_frac_mult_ge2"][i] = float((mult >= 2).mean())
                cols[f"kmer{k}_frac_mult_ge5"][i] = float((mult >= 5).mean())
                cols[f"kmer{k}_longest_nonuniq_run"][i] = longest_run_true(mult >= 2) * S
        del codes
        print(f"  scored {chrom} ({len(sub)} genes)", flush=True)
    return pd.DataFrame(cols)


def main():
    ks = [int(x) for x in sys.argv[1:]] or [21, 51]
    gf = pd.read_parquet("gene_features_hg38.parquet")
    fa = pysam.FastaFile(REF)
    chroms = [c for c in PRIMARY if c in set(fa.references)]
    print(f"=== index: k={ks} S={SAMPLE_S} over {len(chroms)} primary sequences ===",
          flush=True)
    idx = build_indexes(fa, ks, chroms)
    d = score_genes(fa, gf, idx)
    out = pd.concat([gf[["gene"]].reset_index(drop=True), d], axis=1)
    out["kmer_sample_S"] = SAMPLE_S
    tag = "_".join(str(k) for k in ks)
    fn = f"kmer_features_hg38_k{tag}.parquet"
    out.to_parquet(fn, index=False)
    print(out.shape, "written", fn)


if __name__ == "__main__":
    main()
