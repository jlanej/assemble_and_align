"""Build location-aware structural-sharing features (set C2) from per-window sketches.

Each window is a FracMinHash sketch (k=16, scale 1/200) of its canonical k-mers. An
inverted index maps sketch k-mer -> windows; from it we score how each window's structure
is distributed across chromosomes and separations.

TRANSDUCTIVE, and labelled as such wherever quoted: the index is built from the reference
sequence alone (no aligner, no label), but it sees sequence from all chromosomes including
the test chromosomes. See PREDICTION_SPEC.md section 9a.
"""
import glob
import numpy as np
import pandas as pd
import scipy.sparse as sp

# k-mers shared by more than this many windows are genome-ubiquitous; including them
# would make every satellite window a partner of every other and swamp the signal.
MAX_WIN_PER_KMER = 2000   # k=31 sketch; at k=16 chance recurrence saturated this entirely


def main():
    sk = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("handoff/sk31_shard_*.parquet"))],
                   ignore_index=True)
    win = pd.read_parquet("handoff/windows.parquet")
    print(f"sketch rows {len(sk):,}  windows with sketch {sk.wid.nunique():,}", flush=True)

    wid_u = np.sort(win.wid.values)
    wpos = {w: i for i, w in enumerate(wid_u)}
    nW = len(wid_u)
    chrom_of = win.set_index("wid").loc[wid_u, "chrom"].values
    start_of = win.set_index("wid").loc[wid_u, "start"].values.astype(np.int64)
    chrom_codes, chrom_names = pd.factorize(pd.Series(chrom_of))
    nC = len(chrom_names)

    rows = np.fromiter((wpos[w] for w in sk.wid.values), dtype=np.int64, count=len(sk))
    codes, cols = np.unique(sk.code.values, return_inverse=True)
    nK = len(codes)
    print(f"distinct sketch kmers {nK:,}", flush=True)

    A = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(nW, nK))
    A.data[:] = 1.0
    # drop genome-ubiquitous k-mers
    per_k = np.asarray(A.sum(0)).ravel()
    keep = per_k <= MAX_WIN_PER_KMER
    print(f"kmers kept {keep.sum():,} / {nK:,} (dropped {(~keep).sum():,} with >{MAX_WIN_PER_KMER} windows)", flush=True)
    A = A[:, keep].tocsr()

    # window x chromosome sharing counts: A @ (kmer x chrom) incidence
    Kc = sp.csr_matrix((np.ones(A.shape[1] * 0 + 1, np.float32), ([0], [0])), shape=(1, 1))  # placeholder
    # build kmer x chrom by summing window rows per chromosome
    Wc = sp.csr_matrix((np.ones(nW, np.float32), (np.arange(nW), chrom_codes)), shape=(nW, nC))
    KxC = (A.T @ Wc).tocsr()                      # kmer x chrom counts
    WxC = (A @ KxC).toarray()                     # window x chrom shared-kmer mass
    print("WxC built", WxC.shape, flush=True)

    own = WxC[np.arange(nW), chrom_codes].copy()
    tot = WxC.sum(1)
    off = tot - own
    with np.errstate(invalid="ignore", divide="ignore"):
        frac_off = np.where(tot > 0, off / tot, 0.0)
    Woff = WxC.copy()
    Woff[np.arange(nW), chrom_codes] = 0.0
    n_partner_chrom = (Woff > 0).sum(1)
    max_off = Woff.max(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        max_off_share = np.where(tot > 0, max_off / tot, 0.0)
        P = np.where(tot[:, None] > 0, WxC / np.maximum(tot[:, None], 1e-9), 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        logP = np.where(P > 0, np.log(P), 0.0)
    chrom_entropy = -(P * logP).sum(1) / np.log(nC)

    # partner windows and their separations (same chromosome only)
    AAT = (A @ A.T).tocsr()
    n_partner_win = np.diff(AAT.indptr) - 1
    sep_med = np.full(nW, np.nan)
    sep_iqr = np.full(nW, np.nan)
    frac_far = np.full(nW, np.nan)
    ind, ptr = AAT.indices, AAT.indptr
    data = AAT.data

    # ---- separation-binned sketch Jaccard: genome-scale flatness features ----
    # Implements the parent's re-established result as per-window features: plateau
    # height (similarity level) and separation slope (decay). Jaccard between equal-length
    # (10 kb) windows, so tile length is constant and cannot drive the contrast.
    BINS = [(10_000, 50_000), (50_000, 200_000), (200_000, 1_000_000), (1_000_000, 10_000_000)]
    sz = np.asarray(A.sum(1)).ravel()
    jac_bin = np.full((nW, len(BINS)), np.nan)
    for i in range(nW):
        sl = slice(ptr[i], ptr[i + 1])
        js_all = ind[sl]; dv_all = data[sl]
        keepj = (js_all != i) & (chrom_codes[js_all] == chrom_codes[i])
        js = js_all[keepj]; inter = dv_all[keepj]
        if len(js) == 0:
            frac_far[i] = 0.0
            continue
        s_all = np.abs(start_of[js] - start_of[i])
        sep_med[i] = float(np.median(s_all))
        sep_iqr[i] = float(np.percentile(s_all, 75) - np.percentile(s_all, 25))
        frac_far[i] = float((s_all > 1_000_000).mean())
        union = sz[i] + sz[js] - inter
        with np.errstate(invalid="ignore", divide="ignore"):
            j = np.where(union > 0, inter / union, 0.0)
        s = s_all
        for bi, (lo, hi) in enumerate(BINS):
            sel = (s >= lo) & (s < hi)
            if sel.sum() >= 3:
                jac_bin[i, bi] = float(j[sel].mean())
        if i % 50000 == 0:
            print(f"  jac {i}/{nW}", flush=True)

    # plateau height = mean over the 50 kb-1 Mb bins (the parent's flat range)
    plateau = np.nanmean(jac_bin[:, 1:3], axis=1)
    # separation slope: OLS of Jaccard on log10(separation) across available bins
    centres = np.log10([np.sqrt(lo * hi) for lo, hi in BINS])
    slope = np.full(nW, np.nan)
    for i in range(nW):
        y = jac_bin[i]
        m_ = np.isfinite(y)
        if m_.sum() >= 3:
            x = centres[m_]
            slope[i] = float(np.polyfit(x, y[m_], 1)[0])

    out = pd.DataFrame({
        "wid": wid_u,
        "c2_jac_10_50kb": jac_bin[:, 0],
        "c2_jac_50_200kb": jac_bin[:, 1],
        "c2_jac_200kb_1Mb": jac_bin[:, 2],
        "c2_jac_gt1Mb": jac_bin[:, 3],
        "c2_plateau_height": plateau,
        "c2_sep_slope": slope,
        "c2_n_partner_chrom": n_partner_chrom.astype(float),
        "c2_frac_offchrom": frac_off,
        "c2_chrom_entropy": chrom_entropy,
        "c2_max_offchrom_share": max_off_share,
        "c2_n_partner_win": n_partner_win.astype(float),
        "c2_partner_sep_median": sep_med,
        "c2_partner_sep_iqr": sep_iqr,
        "c2_frac_partner_far": frac_far,
        "c2_sketch_size": np.asarray(A.sum(1)).ravel(),
    })
    out.to_parquet("handoff/c2_features_k31.parquet", index=False)
    print("wrote handoff/c2_features.parquet", out.shape, flush=True)
    print(out.describe().to_string())


if __name__ == "__main__":
    main()
