"""Shift-identity screen: per-window modelled-array detection.

Adopted from the parent's calibrated screen, which established that:
  - random probe pairs and fixed-stride window hashing BOTH FAIL, because they never land
    on an exact multiple of the ~47 kb rDNA model period;
  - what works is the shift-identity profile: for candidate period p, the fraction of bases
    with s[i] == s[i+p], swept finely;
  - the discriminator is IDENTITY *AT A LARGE PERIOD*. Near-perfect identity at p > 10 kb is
    a modelled array. High identity at a 171-bp multiple is real, homogenised alpha-satellite
    HOR and must NOT be excluded (chr19_peri: 0.9132 at period 340 bp = 2 x 170 is real).

Computed exactly via FFT (one rfft per base) so the full period profile costs one pass.
Used here for two purposes:
  1. a per-window feature (max shift identity, and its period), and
  2. a per-window MODELLED flag, so the feature-importance audit can show whether any
     structural feature is really just detecting bit-identical modelled tandems.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, json, time
import numpy as np
import pandas as pd
import pysam

FASTA = "data/seq/hs1.fa.bgz"
LARGE_PERIOD = 10_000       # the parent's threshold: identity at p > 10 kb indicates a model
MODELLED_ID = 0.90          # chr13p_acro measured 0.9556; assembled regions all <= 0.7385
_MAP = str.maketrans("ACGT", "\x00\x01\x02\x03")


def shift_identity_profile(a, ok, maxlag):
    """identity(p) = #{i: s[i]==s[i+p], both valid} / #{i: both valid}, exact, via FFT."""
    n = len(a)
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    num = np.zeros(nfft)
    for b in range(4):
        v = ((a == b) & ok).astype(np.float64)
        F = np.fft.rfft(v, nfft)
        num += np.fft.irfft(F * np.conj(F), nfft)
    vo = ok.astype(np.float64)
    Fo = np.fft.rfft(vo, nfft)
    den = np.fft.irfft(Fo * np.conj(Fo), nfft)
    ml = min(maxlag, n - 1)
    nu = num[:ml + 1]
    de = den[:ml + 1]
    with np.errstate(invalid="ignore", divide="ignore"):
        idp = np.where(de >= 100, nu / de, np.nan)   # need >=100 comparable bases
    return idp


def region_screen(chrom, start, end, fa, min_period=100):
    """Region-level screen matching the parent's protocol (their table is the validation target)."""
    seq = fa.fetch(chrom, start, end).upper()
    a = np.frombuffer(seq.translate(_MAP).encode("latin-1"), dtype=np.uint8)
    ok = a < 4
    L = len(a)
    idp = shift_identity_profile(a, ok, L // 2)
    p = np.arange(len(idp))
    big = (p >= LARGE_PERIOD) & np.isfinite(idp)
    small = (p >= min_period) & (p < LARGE_PERIOD) & np.isfinite(idp)
    res = {"chrom": chrom, "start": start, "end": end, "len": L,
           "n_frac": float(1 - ok.mean())}
    if big.any():
        i = int(np.nanargmax(np.where(big, idp, -np.inf)))
        res["max_id_large_period"] = float(idp[i])
        res["large_period_bp"] = int(i)
    if small.any():
        j = int(np.nanargmax(np.where(small, idp, -np.inf)))
        res["max_id_small_period"] = float(idp[j])
        res["small_period_bp"] = int(j)
    res["modelled"] = int(res.get("max_id_large_period", 0) >= MODELLED_ID)
    return res


def run_shard(args):
    """Per-window shift identity. maxlag = 5 kb (half a 10-kb window)."""
    shard, nshard = args
    win = pd.read_parquet("handoff/windows.parquet").iloc[shard::nshard]
    fa = pysam.FastaFile(FASTA)
    rows = []
    t0 = time.time()
    for n, (wid, chrom, start, end) in enumerate(
            zip(win.wid.values, win.chrom.values, win.start.values, win.end.values)):
        try:
            seq = fa.fetch(str(chrom), int(start), int(end)).upper()
        except Exception:
            rows.append({"wid": int(wid)})
            continue
        a = np.frombuffer(seq.translate(_MAP).encode("latin-1"), dtype=np.uint8)
        ok = a < 4
        if len(a) < 1000 or ok.mean() < 0.5:
            rows.append({"wid": int(wid)})
            continue
        idp = shift_identity_profile(a, ok, len(a) // 2)
        p = np.arange(len(idp))
        rec = {"wid": int(wid)}
        for tag, sel in (("hor", (p >= 100) & (p < 1000)),
                         ("kb", (p >= 1000) & (p <= len(a) // 2))):
            s = sel & np.isfinite(idp)
            if s.any():
                i = int(np.nanargmax(np.where(s, idp, -np.inf)))
                rec[f"shid_{tag}_max"] = float(idp[i])
                rec[f"shid_{tag}_period"] = int(i)
        # 171-bp alpha-satellite ladder: identity at multiples of the monomer
        mult = [171 * k for k in range(1, 12) if 171 * k < len(a) // 2]
        vals = [idp[m] for m in mult if np.isfinite(idp[m])]
        if vals:
            rec["shid_alpha_ladder_max"] = float(np.nanmax(vals))
        rows.append(rec)
        if shard == 0 and n % 5000 == 0:
            print(f"shid shard0 {n}/{len(win)} {time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(rows).to_parquet(f"handoff/shid_shard_{shard:02d}.parquet", index=False)
    return shard, time.time() - t0


if __name__ == "__main__":
    import multiprocessing as mp
    if sys.argv[1] == "regions":
        # validate against the parent's calibrated table
        fa = pysam.FastaFile(FASTA)
        REGIONS = {
            "chr13p_acro": ("chr13", 5_780_000, 9_340_000),
            "chr15p_acro": ("chr15", 2_510_000, 4_700_000),
            "chr6_peri":   ("chr6", 59_560_000, 61_060_000),
            "chr7_peri":   ("chr7", 61_430_000, 62_910_000),
            "chr20_peri":  ("chr20", 26_930_000, 28_390_000),
            "chr17_peri":  ("chr17", 24_170_000, 25_500_000),
            "chr19_peri":  ("chr19", 26_010_000, 27_290_000),
            "chr5_peri":   ("chr5", 47_290_000, 48_410_000),
            "chr11_peri":  ("chr11", 52_710_000, 53_820_000),
            "chr5_control": ("chr5", 114_920_000, 118_480_000),
        }
        out = []
        for nm, (c, s, e) in REGIONS.items():
            r = region_screen(c, s, e, fa)
            r["region"] = nm
            out.append(r)
            print(f"{nm:14s} max_id@large {r.get('max_id_large_period', float('nan')):.4f} "
                  f"@ {r.get('large_period_bp', -1):,} bp   "
                  f"small {r.get('max_id_small_period', float('nan')):.4f} @ {r.get('small_period_bp', -1)} bp   "
                  f"MODELLED={r['modelled']}", flush=True)
        pd.DataFrame(out).to_csv("handoff/region_screen.csv", index=False)
    else:
        nshard = int(sys.argv[1])
        t0 = time.time()
        with mp.Pool(nshard) as pool:
            res = pool.map(run_shard, [(i, nshard) for i in range(nshard)])
        json.dump({"wall_seconds": time.time() - t0, "cpu_seconds_sum": sum(r[1] for r in res)},
                  open("handoff/shid_timing.json", "w"), indent=1)
        print(f"SHID DONE wall {time.time()-t0:.0f}s")
