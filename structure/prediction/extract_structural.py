"""Genome-wide structural (self-similarity geometry) features for CHM13 10-kb windows.

Every statistic is computed from the window's own sequence only. No aligner is used
anywhere. Box counts of the k-mer self-match point set are EXACT (validated against
the user's dot_plot.compute_dotplot match set) and are obtained via a sparse
incidence-matrix product, so the O(matches) point set is never enumerated.

Window length is effectively constant, so it cannot drive between-window contrasts
(see PREDICTION_SPEC.md section 4): 305,469 of the 305,492 windows are exactly 10 kb, and the
23 exceptions are all chromosome-terminal remainders (255 bp to 9,566 bp). Of those, the 4
shorter than 2 kb are refused outright and carry extract_ok = 0; the remaining 19 are processed
and their true length is recorded in seq_len, so any length dependence remains auditable rather
than assumed away.
"""
import os, sys, json, time
# one BLAS thread per worker: the parallelism is across windows, and nested BLAS
# threading oversubscribes the machine (observed load 50 on 10 cores).
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
import scipy.sparse as sp
import pandas as pd
import pysam

FASTA = "data/seq/hs1.fa.bgz"
BOX_EPS = np.array([10, 20, 50, 100, 200, 500, 1000])
BOX_EPS_FIT = np.array([10, 20, 50, 100, 200])   # a priori: occupancy < 0.1 in both exemplars
MAXLAG = 2000                                     # L/5 for a 10-kb window
DFA_S = np.array([8, 12, 18, 27, 40, 60, 90, 135, 200, 300, 450, 675, 1000])
SPEC_PERIODS = (10.0, 2000.0)
MONOMER_BAND = (100, 400)     # alpha-satellite monomer ~171 bp, fixed a priori
HOR_BAND = (400, 2000)        # higher-order repeat, fixed a priori

_MAP = str.maketrans("ACGT", "\x00\x01\x02\x03")


def base_arr(s):
    return np.frombuffer(s.upper().translate(_MAP).encode("latin-1"), dtype=np.uint8)


def kmer_codes_dir(a, ok, k):
    n = len(a) - k + 1
    if n <= 0:
        return None
    idx = np.arange(n)[:, None] + np.arange(k)[None, :]
    win = a[idx]
    valid = ok[idx].all(1)
    pw = (4 ** np.arange(k - 1, -1, -1)).astype(np.int64)
    fwd = (win.astype(np.int64) * pw).sum(1)
    rev = ((3 - win[:, ::-1]).astype(np.int64) * pw).sum(1)
    return fwd, rev, valid


def _fit_slope(logx, logy):
    m = np.isfinite(logx) & np.isfinite(logy)
    if m.sum() < 3:
        return np.nan, np.nan
    x, y = logx[m], logy[m]
    A = np.vstack([x, np.ones_like(x)]).T
    coef = np.linalg.lstsq(A, y, rcond=None)[0]
    yhat = A @ coef
    ss = ((y - y.mean()) ** 2).sum()
    r2 = 1 - ((y - yhat) ** 2).sum() / ss if ss > 1e-12 else np.nan
    return float(coef[0]), float(r2)


def _boxcount(fwd, rev, valid, L):
    """Exact box counts of the self-match point set; no pair enumeration."""
    pos = np.nonzero(valid)[0]
    if len(pos) < 10:
        return None
    f = fwd[valid]
    r = rev[valid]
    uniq, inv = np.unique(np.concatenate([f, r]), return_inverse=True)
    invf, invr = inv[:len(f)], inv[len(f):]
    nF, nR, nD = [], [], []
    ones = np.ones(len(pos), np.float32)
    for eps in BOX_EPS:
        nb = int(np.ceil(L / eps))
        rows = pos // eps
        Af = sp.csr_matrix((ones, (rows, invf)), shape=(nb, len(uniq)))
        Ar = sp.csr_matrix((ones, (rows, invr)), shape=(nb, len(uniq)))
        Af.data[:] = 1.0
        Ar.data[:] = 1.0
        nF.append((Af @ Af.T).nnz)
        nR.append((Af @ Ar.T).nnz)
        nD.append(nb)
    return np.array(nF, float), np.array(nR, float), np.array(nD, float)


def _offset_spectrum_slow(codes, valid, maxlag):
    """Reference implementation: m(d) = # positions with kmer_i == kmer_{i+d}, d = 1..maxlag.
    Kept as the validation target for _offset_spectrum below."""
    c = codes.copy()
    c[~valid] = -1
    ml = min(maxlag, len(c) - 1)
    m = np.empty(ml, float)
    den = np.empty(ml, float)
    for i in range(1, ml + 1):
        left, right = c[:-i], c[i:]
        v = (left >= 0) & (right >= 0)
        den[i - 1] = v.sum()
        m[i - 1] = np.count_nonzero((left == right) & v)
    return np.arange(1, ml + 1), m, den


def _offset_spectrum(codes, valid, maxlag):
    """Exact m(d), den(d) for d = 1..maxlag without looping over lags.

    Positions are grouped by k-mer code; every within-group position pair contributes
    to |delta pos| (each unordered pair counted once). den(d) is the autocorrelation of
    the validity mask. Verified bit-identical to _offset_spectrum_slow on both exemplar
    windows at k = 16 and k = 31.
    """
    pos = np.nonzero(valid)[0]
    c = codes[valid]
    ml = int(min(maxlag, len(codes) - 1))
    m = np.zeros(ml + 1, np.int64)
    if len(pos) > 1:
        o = np.argsort(c, kind="stable")
        cs, ps = c[o], pos[o]
        b = np.nonzero(np.diff(cs))[0] + 1
        starts = np.concatenate([[0], b])
        ends = np.concatenate([b, [len(cs)]])
        sz = ends - starts
        for s, e in zip(starts[sz > 1], ends[sz > 1]):
            g = ps[s:e]
            if len(g) <= 1500:
                dif = np.abs(g[:, None] - g[None, :]).ravel()
                dif = dif[(dif > 0) & (dif <= ml)]
                if len(dif):
                    m += np.bincount(dif, minlength=ml + 1)
            else:                      # FFT path for very high-multiplicity codes
                n = len(valid)
                ind = np.zeros(n, np.float64)
                ind[g] = 1.0
                nfft = 1 << int(np.ceil(np.log2(2 * n)))
                F = np.fft.rfft(ind, nfft)
                ac = np.rint(np.fft.irfft(F * np.conj(F), nfft)[:ml + 1]).astype(np.int64)
                ac[0] = 0
                m += 2 * ac
    v = valid.astype(np.float64)
    n = len(v)
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    F = np.fft.rfft(v, nfft)
    den = np.rint(np.fft.irfft(F * np.conj(F), nfft)[:ml + 1]).astype(np.int64)
    return np.arange(1, ml + 1), (m[1:] // 2).astype(float), den[1:].astype(float)


def _band_peak(d, rate, lo, hi, ref):
    sel = (d >= lo) & (d <= hi)
    r = np.nan_to_num(rate, nan=0.0)[sel]
    dd = d[sel]
    if len(r) == 0 or r.max() <= 0:
        return np.nan, 0.0, 0.0
    i = int(np.argmax(r))
    prom = float(r[i] / ref) if (ref and ref > 0) else np.nan
    return float(dd[i]), float(r[i]), prom


def _peak_stats(d, rate, ref):
    r = np.nan_to_num(rate, nan=0.0)
    if r.max() <= 0:
        return {}
    i = int(np.argmax(r))
    P1, A1 = float(d[i]), float(r[i])
    nh = 0
    for h in range(2, 21):
        t = P1 * h
        if t > d[-1]:
            break
        j = int(np.clip(np.searchsorted(d, t), 0, len(d) - 1))
        if r[max(0, j - 2):min(len(r), j + 3)].max() >= 0.25 * A1:
            nh += 1
    s = r.sum()
    p = r / s if s > 0 else None
    ent = float(-(p[p > 0] * np.log(p[p > 0])).sum() / np.log(len(r))) if p is not None else np.nan
    return dict(period1=P1, amp1=A1, peak_prom=(A1 / ref if ref > 0 else np.nan),
                n_harmonics=nh, offset_entropy=ent)


def _dfa(x, scales):
    y = np.cumsum(x - x.mean())
    N = len(y)
    F = []
    for s in scales:
        s = int(s)
        if s < 4 or s > N // 4:
            F.append(np.nan)
            continue
        nseg = N // s
        seg = y[:nseg * s].reshape(nseg, s)
        t = np.arange(s)
        A = np.vstack([t, np.ones(s)]).T
        coef = np.linalg.lstsq(A, seg.T, rcond=None)[0]
        resid = seg.T - A @ coef
        F.append(np.sqrt((resid ** 2).mean()))
    return np.array(F, float)


def _spectral(x):
    v = x - x.mean()
    P = np.abs(np.fft.rfft(v)) ** 2
    freq = np.fft.rfftfreq(len(v))
    with np.errstate(divide="ignore"):
        per = np.where(freq > 0, 1.0 / np.maximum(freq, 1e-30), np.inf)
    band = (per >= SPEC_PERIODS[0]) & (per <= SPEC_PERIODS[1]) & (P > 0)
    if band.sum() < 20:
        return np.nan, np.nan, np.nan, np.nan
    beta, r2 = _fit_slope(np.log10(freq[band]), np.log10(P[band]))
    Pb, pb = P[band], per[band]
    i = int(np.argmax(Pb))
    med = np.median(Pb)
    return -beta, r2, float(pb[i]), float(Pb[i] / med if med > 0 else np.nan)


NEAR_BAND = (1, 200)      # a priori: monomer-to-HOR lag range
FAR_BAND = (200, 2000)    # a priori: above HOR, up to L/5
SK_SCALE = 200            # FracMinHash: keep 1 in 200 canonical k-mers by hash
MASK64 = (1 << 64) - 1


def _hash64(x):
    """SplitMix64 finaliser — fixed, reproducible integer hash for FracMinHash."""
    x = np.asarray(x, dtype=np.uint64)
    with np.errstate(over="ignore"):
        x = x ^ (x >> np.uint64(30)); x = x * np.uint64(0xBF58476D1CE4E5B9)
        x = x ^ (x >> np.uint64(27)); x = x * np.uint64(0x94D049BB133111EB)
        x = x ^ (x >> np.uint64(31))
    return x


def _sep_features(d, rate):
    """Banded decay slopes and correlation length of the offset-rate profile (set C1).

    Motivated by the parent's fixed-cardinality similarity-vs-separation result; these
    are the WITHIN-WINDOW (near-field, <= 2 kb) analogue and are slopes/ratios of a rate,
    hence size-independent. See PREDICTION_SPEC.md section 9a.

    NOTE: corr_len_e here uses the AMENDED definition (Amendment 3 in the spec) — first lag
    below 1/e of the smoothed near-field MAXIMUM, not of the lag-1..20 mean. The original
    definition was degenerate (it returned the constant 1.0 on both exemplar windows because
    the lag-1 rate lies below that mean).
    """
    out = {}
    r = np.nan_to_num(rate, nan=0.0)
    if r.max() <= 0:
        return out
    for tag, (lo, hi) in (("near", NEAR_BAND), ("far", FAR_BAND)):
        sel = (d >= lo) & (d <= hi) & (r > 0)
        if sel.sum() >= 5:
            s, r2 = _fit_slope(np.log10(d[sel].astype(float)), np.log10(r[sel]))
            out[f"offslope_{tag}"] = s
            out[f"offslope_{tag}_r2"] = r2
    if "offslope_near" in out and "offslope_far" in out and abs(out["offslope_near"]) > 1e-9:
        out["offslope_ratio"] = out["offslope_far"] / out["offslope_near"]
    if "offslope_far" in out:
        out["far_flatness"] = abs(out["offslope_far"])
    # correlation length: smoothed profile, measured from the near-field maximum so that
    # a single low lag-1 value cannot trigger the threshold immediately
    w = 11
    ker = np.ones(w) / w
    rs = np.convolve(r, ker, mode="same")
    near = rs[(d >= 1) & (d <= 50)]
    if len(near) and near.max() > 0:
        peak = float(near.max())
        thr = peak / np.e
        below = np.nonzero((d > int(d[(d >= 1) & (d <= 50)][int(np.argmax(near))])) & (rs < thr))[0]
        out["corr_len_e"] = float(d[below[0]]) if len(below) else float(d[-1])
        out["plateau_rate"] = peak
        out["corr_len_censored"] = 0.0 if len(below) else 1.0
    return out


def window_features(seq, want_sketch=False):
    L = len(seq)
    a = base_arr(seq)
    ok = a < 4
    out = {"seq_len": L, "n_frac": float(1.0 - ok.mean()) if L else np.nan}
    sketch = None
    if L < 2000 or ok.mean() < 0.5:
        out["extract_ok"] = 0
        return (out, None) if want_sketch else out
    out["extract_ok"] = 1
    out["gc"] = float((((a == 1) | (a == 2)) & ok).sum() / max(ok.sum(), 1))

    for tag, k in (("k31", 31), ("k16", 16)):
        r = kmer_codes_dir(a, ok, k)
        if r is None:
            continue
        f, rv, v = r
        if int(v.sum()) < 100:
            continue
        can = np.minimum(f, rv)
        canv = can[v]
        u, cnt = np.unique(canv, return_counts=True)
        mult = cnt[np.searchsorted(u, canv)]
        out[f"{tag}_distinct_frac"] = len(u) / len(canv)
        out[f"{tag}_selfrep_frac"] = float((mult > 1).mean())
        out[f"{tag}_mult_median"] = float(np.median(mult))
        out[f"{tag}_max_mult"] = float(cnt.max())
        p = cnt / cnt.sum()
        out[f"{tag}_kmer_entropy"] = float(-(p * np.log(p)).sum() / np.log(len(u))) if len(u) > 1 else 0.0

        bc = _boxcount(f, rv, v, L)
        if bc is not None:
            nF, nR, nD = bc
            sel = np.isin(BOX_EPS, BOX_EPS_FIT)
            lx = np.log10(1.0 / BOX_EPS[sel].astype(float))
            nb = nD[sel]
            offF = np.maximum(nF[sel] - nb, 0.0)
            offR = np.maximum(nR[sel], 0.0)
            out[f"{tag}_Dbox_full"], out[f"{tag}_Dbox_full_r2"] = _fit_slope(lx, np.log10(nF[sel]))
            if (offF > 0).sum() >= 3:
                out[f"{tag}_Dbox_off"], out[f"{tag}_Dbox_off_r2"] = _fit_slope(lx[offF > 0], np.log10(offF[offF > 0]))
            if (offR > 0).sum() >= 3:
                out[f"{tag}_Dbox_rc"], out[f"{tag}_Dbox_rc_r2"] = _fit_slope(lx[offR > 0], np.log10(offR[offR > 0]))
            out[f"{tag}_offdiag_dens"] = float(offF[2] / max(nb[2], 1))
            out[f"{tag}_rc_dens"] = float(offR[2] / max(nb[2], 1))
            mu = float(np.nanmean(offF))
            out[f"{tag}_lacunarity"] = float(np.nanstd(offF) / mu) if mu > 1e-9 else 0.0

        d, m, den = _offset_spectrum(can, v, MAXLAG)
        with np.errstate(invalid="ignore", divide="ignore"):
            rate = np.where(den > 0, m / den, np.nan)
        out[f"{tag}_offrate_mean"] = float(np.nanmean(rate))
        floor = 1.0 / max(np.nanmedian(den), 1.0)
        ref = max(float(np.nanmean(rate)), floor)
        for kk, vv in _peak_stats(d, rate, ref).items():
            out[f"{tag}_{kk}"] = vv
        pm, am, prm = _band_peak(d, rate, *MONOMER_BAND, ref=ref)
        ph, ah, prh = _band_peak(d, rate, *HOR_BAND, ref=ref)
        out[f"{tag}_mono_period"], out[f"{tag}_mono_amp"], out[f"{tag}_mono_prom"] = pm, am, prm
        out[f"{tag}_hor_period"], out[f"{tag}_hor_amp"], out[f"{tag}_hor_prom"] = ph, ah, prh
        out[f"{tag}_hier_ratio"] = (ah / am) if am > 0 else np.nan
        pr = np.nan_to_num(rate, nan=0.0)
        nz = pr > 0
        if nz.sum() >= 3:
            out[f"{tag}_offdecay"], out[f"{tag}_offdecay_r2"] = _fit_slope(
                np.log10(d[nz].astype(float)), np.log10(pr[nz]))
        if tag == "k16":
            out.update(_sep_features(d, rate))          # set C1
            if want_sketch:
                h = _hash64(canv.astype(np.uint64))
                keep = h < np.uint64(MASK64 // SK_SCALE)
                sketch = np.unique(canv[keep].astype(np.uint64))

    xv = ((a == 0) | (a == 2)).astype(float)[ok]     # purine walk
    if len(xv) > 2000:
        F = _dfa(xv, DFA_S)
        g = np.isfinite(F) & (F > 0)
        if g.sum() >= 4:
            out["dfa_alpha"], out["dfa_r2"] = _fit_slope(np.log10(DFA_S[g].astype(float)), np.log10(F[g]))
        out["spec_beta"], out["spec_beta_r2"], out["spec_period"], out["spec_prom"] = _spectral(xv)
    return (out, sketch) if want_sketch else out


def run_shard(args):
    shard, nshard = args
    win = pd.read_parquet("handoff/windows.parquet")
    win = win.iloc[shard::nshard]
    fa = pysam.FastaFile(FASTA)
    rows = []
    swids, scodes = [], []
    t0 = time.time()
    for n, (wid, chrom, start, end) in enumerate(
            zip(win.wid.values, win.chrom.values, win.start.values, win.end.values)):
        try:
            seq = fa.fetch(str(chrom), int(start), int(end))
        except Exception:
            rows.append({"wid": int(wid), "extract_ok": 0})
            continue
        fe, sk = window_features(seq, want_sketch=True)
        fe["wid"] = int(wid)
        rows.append(fe)
        if sk is not None and len(sk):
            swids.append(np.full(len(sk), int(wid), np.int64))
            scodes.append(sk)
        if shard == 0 and n % 2000 == 0:
            print(f"shard0 {n}/{len(win)} {time.time()-t0:.0f}s", flush=True)
    df = pd.DataFrame(rows)
    df.to_parquet(f"handoff/struct_shard_{shard:02d}.parquet", index=False)
    if swids:
        pd.DataFrame({"wid": np.concatenate(swids), "code": np.concatenate(scodes)}) \
          .to_parquet(f"handoff/sketch_shard_{shard:02d}.parquet", index=False)
    return shard, len(df), time.time() - t0


if __name__ == "__main__":
    import multiprocessing as mp
    nshard = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    t0 = time.time()
    with mp.Pool(nshard) as pool:
        res = pool.map(run_shard, [(i, nshard) for i in range(nshard)])
    wall = time.time() - t0
    cpu = sum(r[2] for r in res)
    json.dump({"n_shards": nshard, "wall_seconds": wall, "cpu_seconds_sum": cpu,
               "rows": sum(r[1] for r in res)}, open("handoff/struct_timing.json", "w"), indent=1)
    print(f"DONE wall {wall:.0f}s cpu-sum {cpu:.0f}s rows {sum(r[1] for r in res)}")
