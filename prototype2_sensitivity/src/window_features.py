#!/usr/bin/env python
"""
Annotation features computed over the ACTUAL aligned corpus window
(gene span +/- flank), not over the gene span alone.

This matters: instability is a property of the window that was aligned, so the
covariate must be measured on the same interval.  Gene-span features (from
gene_features_hg38.parquet) describe only a small fraction of a ~300 kb window
and therefore mis-measure the exposure for this experiment.

Output: window_features.csv, one row per corpus locus.
"""
import gzip
import numpy as np, pandas as pd

MAN = 'corpus_manifest.csv'


def load_intervals(path, chrom_col, start_col, end_col, extra=None, keep=None):
    """Stream a UCSC .txt.gz into per-chrom interval lists."""
    out = {}
    with gzip.open(path, 'rt') as fh:
        for ln in fh:
            f = ln.rstrip('\n').split('\t')
            c = f[chrom_col]
            if keep and not keep(f):
                continue
            try:
                s, e = int(f[start_col]), int(f[end_col])
            except (ValueError, IndexError):
                continue
            vals = tuple(f[i] for i in (extra or []))
            out.setdefault(c, []).append((s, e) + vals)
    for c in out:
        out[c].sort()
    return out


def overlap_stats(ivs, s, e):
    """Covered fraction, count, max overlap length, and overlapping records."""
    if not ivs:
        return 0.0, 0, 0, []
    segs, hits = [], []
    for iv in ivs:
        a, b = iv[0], iv[1]
        if b <= s:
            continue
        if a >= e:
            break
        segs.append((max(a, s), min(b, e)))
        hits.append(iv)
    if not segs:
        return 0.0, 0, 0, []
    segs.sort()
    merged = [list(segs[0])]
    for a, b in segs[1:]:
        if a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    cov = sum(b - a for a, b in merged) / (e - s)
    return cov, len(hits), max(b - a for a, b in segs), hits


def main():
    man = pd.read_csv(MAN)
    sd = load_intervals('data/ucsc/genomicSuperDups.txt.gz', 1, 2, 3, extra=[26])
    # simpleRepeat: idx5=period, idx6=copyNum, idx7=consensusSize
    sr = load_intervals('data/ucsc/simpleRepeat.txt.gz', 1, 2, 3, extra=[5, 7, 6])
    rm = load_intervals('data/ucsc/rmsk.txt.gz', 5, 6, 7, extra=[11, 12],
                        keep=lambda f: f[11] in ('Satellite', 'LINE'))

    rows = []
    for _, r in man.iterrows():
        c, s, e = r.chrom, int(r.ref_start), int(r.ref_end)
        L = e - s
        sc, sn, sm, sh = overlap_stats(sd.get(c, []), s, e)
        rc, rn, rm_, rh = overlap_stats(sr.get(c, []), s, e)
        ac, an, am, ah = overlap_stats(rm.get(c, []), s, e)
        # segdup identity: max fracMatch among overlapping segdup records
        fm = [float(h[2]) for h in sh if h[2] not in ('', 'N/A')]
        # tandem-repeat unit sizes among overlapping TRF records
        # h = (start, end, period, consensusSize, copyNum)
        per = [int(h[2]) for h in rh if h[2].isdigit()]
        con = [int(h[3]) for h in rh if h[3].isdigit()]
        sat = [h for h in ah if h[2] == 'Satellite']
        satcov = overlap_stats(sorted(sat), s, e)[0] if sat else 0.0
        rows.append(dict(
            locus=r.locus_id, panel_class=r.panel_class, chrom=c,
            win_start=s, win_end=e, win_len=L,
            w_segdup_cov=sc, w_segdup_n=sn, w_segdup_maxlen=sm,
            w_segdup_max_fracMatch=max(fm) if fm else np.nan,
            w_str_cov=rc, w_str_n=rn, w_str_maxlen=rm_,
            w_str_max_period=max(per) if per else 0,
            w_str_max_consensusSize=max(con) if con else 0,
            w_sat_cov=satcov,
            w_repeat_cov=ac, w_repeat_n=an,
            w_n_frac=float(r.ref_n_frac) if pd.notna(r.ref_n_frac) else np.nan,
            qry_ref_len_ratio=float(r.len_ratio) if pd.notna(r.len_ratio) else np.nan))
    df = pd.DataFrame(rows)
    df.to_csv('window_features.csv', index=False)
    print(df.groupby('panel_class')[
        ['w_segdup_cov', 'w_segdup_max_fracMatch', 'w_str_cov',
         'w_str_max_period', 'w_sat_cov']].mean().round(4).to_string())


def _isnum(x):
    try:
        float(x); return True
    except ValueError:
        return False


if __name__ == '__main__':
    main()
