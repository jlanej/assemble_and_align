"""Per-window FracMinHash sketches at k=31 for location-aware features (set C2).

Why k=31 and not k=16: 4^16 = 4.3e9 is the same order as the 3.1 Gb genome, so a 16-mer
recurs by chance many times and a k=16 sketch links essentially every window to every
chromosome (measured: median 22 of 22 partner chromosomes, i.e. fully saturated and
uninformative). 4^31 = 4.6e18 makes chance recurrence negligible, so a shared 31-mer is
evidence of actual sequence sharing. Scale 1/50 keeps ~200 sketch k-mers per 10-kb window.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, json, time
import numpy as np
import pandas as pd
import pysam

FASTA = "data/seq/hs1.fa.bgz"
K = 31
SCALE = 50
MASK64 = (1 << 64) - 1
_MAP = str.maketrans("ACGT", "\x00\x01\x02\x03")


def _hash64(x):
    x = np.asarray(x, dtype=np.uint64)
    with np.errstate(over="ignore"):
        x = x ^ (x >> np.uint64(30)); x = x * np.uint64(0xBF58476D1CE4E5B9)
        x = x ^ (x >> np.uint64(27)); x = x * np.uint64(0x94D049BB133111EB)
        x = x ^ (x >> np.uint64(31))
    return x


def sketch(seq):
    a = np.frombuffer(seq.upper().translate(_MAP).encode("latin-1"), dtype=np.uint8)
    ok = a < 4
    n = len(a) - K + 1
    if n <= 0:
        return np.empty(0, np.uint64)
    fwd = np.zeros(n, np.uint64)
    rev = np.zeros(n, np.uint64)
    bad = np.zeros(n, bool)
    for j in range(K):
        b = a[j:j + n].astype(np.uint64) & np.uint64(3)
        fwd = (fwd << np.uint64(2)) | b
        rev = rev | ((np.uint64(3) - b) << np.uint64(2 * j))
        bad |= ~ok[j:j + n]
    can = np.minimum(fwd, rev)[~bad]
    if len(can) == 0:
        return np.empty(0, np.uint64)
    keep = _hash64(can) < np.uint64(MASK64 // SCALE)
    return np.unique(can[keep])


def run_shard(args):
    shard, nshard = args
    win = pd.read_parquet("handoff/windows.parquet").iloc[shard::nshard]
    fa = pysam.FastaFile(FASTA)
    wids, codes = [], []
    t0 = time.time()
    for n, (wid, chrom, start, end) in enumerate(
            zip(win.wid.values, win.chrom.values, win.start.values, win.end.values)):
        try:
            s = fa.fetch(str(chrom), int(start), int(end))
        except Exception:
            continue
        sk = sketch(s)
        if len(sk):
            wids.append(np.full(len(sk), int(wid), np.int64))
            codes.append(sk)
        if shard == 0 and n % 5000 == 0:
            print(f"sk31 shard0 {n}/{len(win)} {time.time()-t0:.0f}s", flush=True)
    if wids:
        pd.DataFrame({"wid": np.concatenate(wids), "code": np.concatenate(codes)}) \
          .to_parquet(f"handoff/sk31_shard_{shard:02d}.parquet", index=False)
    return shard, time.time() - t0


if __name__ == "__main__":
    import multiprocessing as mp
    nshard = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    t0 = time.time()
    with mp.Pool(nshard) as pool:
        res = pool.map(run_shard, [(i, nshard) for i in range(nshard)])
    json.dump({"wall_seconds": time.time() - t0, "cpu_seconds_sum": sum(r[1] for r in res)},
              open("handoff/sk31_timing.json", "w"), indent=1)
    print(f"SK31 DONE wall {time.time()-t0:.0f}s")
