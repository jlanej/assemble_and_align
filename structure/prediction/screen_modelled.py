"""Genome-wide per-window screen for BIT-IDENTICAL duplication (modelled-array detector).

Rationale and why the obvious alternatives fail (parent-verified):
  - Random probe pairs FAIL and fixed-stride window hashing FAILS, because neither lands on
    an exact multiple of the ~47 kb rDNA model period.
  - Per-window shift identity at periods a 10-kb window can probe (<= 5 kb) does NOT work as
    a modelled-array flag either: it fires on real, homogenised alpha-satellite HOR (measured
    here: 3,115 windows on every chromosome, including chr7 at 1,022 bp and chr17 at 2,715 bp
    periods, which are real biology). The parent's criterion requires a period > 10 kb, which
    exceeds a single window, so the window must be compared against genomic CONTEXT.
  - WHAT WORKS per window: ask whether the window's exact 10-kb sequence occurs bit-identically
    elsewhere within +/- CONTEXT bp. A modelled tandem array reproduces its unit exactly, so
    every window inside one has bit-identical copies at multiples of the unit length. Real
    satellite, even recently homogenised, carries per-copy differences and does not.
    Implemented with str.find (C memmem) so it is exact and fast.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, json, time
import numpy as np
import pandas as pd
import pysam

FASTA = "data/seq/hs1.fa.bgz"
CONTEXT = 250_000     # +/- window; comfortably spans several ~47 kb model units
MIN_SEP = 5_000       # a hit must start at least this far from the window's own position


def run_shard(args):
    shard, nshard = args
    win = pd.read_parquet("handoff/windows.parquet").iloc[shard::nshard]
    fa = pysam.FastaFile(FASTA)
    clen = {c: fa.get_reference_length(c) for c in win.chrom.unique()}
    rows = []
    t0 = time.time()
    for n, (wid, chrom, start, end) in enumerate(
            zip(win.wid.values, win.chrom.values, win.start.values, win.end.values)):
        chrom = str(chrom); start = int(start); end = int(end)
        rec = {"wid": int(wid), "bitident_copies": 0, "bitident_nearest_sep": np.nan}
        L = end - start
        if L < 1000:
            rows.append(rec); continue
        w = fa.fetch(chrom, start, end).upper()
        if "N" in w:
            rec["bitident_copies"] = -1          # N-containing: not screenable this way
            rows.append(rec); continue
        cs = max(0, start - CONTEXT); ce = min(clen[chrom], end + CONTEXT)
        ctx = fa.fetch(chrom, cs, ce).upper()
        own = start - cs
        seps, i = [], ctx.find(w)
        while i != -1:
            if abs(i - own) >= MIN_SEP:
                seps.append(abs(i - own))
            i = ctx.find(w, i + 1)
        rec["bitident_copies"] = len(seps)
        if seps:
            rec["bitident_nearest_sep"] = float(min(seps))
        rows.append(rec)
        if shard == 0 and n % 5000 == 0:
            print(f"bi shard0 {n}/{len(win)} {time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(rows).to_parquet(f"handoff/bitident_shard_{shard:02d}.parquet", index=False)
    return shard, time.time() - t0


if __name__ == "__main__":
    import multiprocessing as mp
    nshard = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    t0 = time.time()
    with mp.Pool(nshard) as pool:
        res = pool.map(run_shard, [(i, nshard) for i in range(nshard)])
    json.dump({"wall_seconds": time.time() - t0, "cpu_seconds_sum": sum(r[1] for r in res)},
              open("handoff/bitident_timing.json", "w"), indent=1)
    print(f"BITIDENT DONE wall {time.time()-t0:.0f}s")
