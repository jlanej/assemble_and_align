"""Aggregate a PAF into per-window (10 kb, CHM13 frame) evidence.

PAF columns (0-based): 0 qname 1 qlen 2 qstart 3 qend 4 strand 5 tname 6 tlen
                       7 tstart 8 tend 9 nmatch 10 alen 11 mapq  then tags.
Coordinates: PAF is 0-based half-open on BOTH sides -> same convention as BED.
VERIFIED empirically on paf/mm_asm10.mat.paf (not assumed from the spec): min tstart == 0 and
min qstart == 0 (so the start is 0-based); 0 records have tend > the chromosome length in
hs1.fa.bgz.fai and 35 records have tend == the chromosome length exactly (so the end is
exclusive, half-open). See the verification cell in the session log.
Tags used: tp:A (P primary / S secondary / I inversion), s1:i, s2:i, de:f, cm:i, NM:i.
"""
import sys, gzip, numpy as np, pandas as pd

WIN = 10_000

def open_maybe_gz(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)

def parse_paf(path, primary_only=True):
    rows = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 12:
                continue
            tp = 'P'; s1 = np.nan; s2 = np.nan; de = np.nan; cm = np.nan; nm = np.nan
            for t in f[12:]:
                if   t.startswith('tp:A:'): tp = t[5]
                elif t.startswith('s1:i:'): s1 = float(t[5:])
                elif t.startswith('s2:i:'): s2 = float(t[5:])
                elif t.startswith('de:f:'): de = float(t[5:])
                elif t.startswith('cm:i:'): cm = float(t[5:])
                elif t.startswith('NM:i:'): nm = float(t[5:])
            if primary_only and tp == 'S':
                continue
            rows.append((f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]),
                         int(f[9]), int(f[10]), int(f[11]), tp, s1, s2, de, cm, nm))
    df = pd.DataFrame(rows, columns=['qname','qstart','qend','strand','tname','tstart','tend',
                                     'nmatch','alen','mapq','tp','s1','s2','de','cm','nm'])
    df['s2s1'] = np.where(df.s1 > 0, df.s2.fillna(0.0) / df.s1, 0.0)
    return df


def to_windows(df, win_index):
    """Explode each alignment block across the 10 kb windows it covers and aggregate.

    cov_bp is UNION coverage (clipped to <= WIN): overlapping alignment blocks claiming the
    same reference base are counted once, otherwise a doubly-claimed window would report
    cov_bp > WIN and look better-covered than a cleanly-covered one. The multiplicity that
    the union discards is retained separately as `cov_bp_sum` and `n_blocks`.

    NOTE on s2/s1: minimap2 emits s2 per CHAIN, not per alignment block, and a whole-contig
    query produces many chains. MEASURED on paf/mm_asm10.mat.paf: 65 query contigs carry a
    mean of 52.4 distinct s2 values (max 783) across a mean of 165 alignment blocks per contig
    (max 2945) — so one s2 value is shared by roughly three blocks on average, and the same
    value recurs across widely separated reference loci. s2s1 computed here is therefore a
    CHAIN-level statistic that is far coarser than the window it is attributed to; its median
    over primary records is 1.000 (saturated) and it carries no per-locus information.
    The locus-level ambiguity signal is measured separately by the chunked run
    (CHM13 10 kb windows as individual queries), where one query IS one locus.
    """
    from collections import defaultdict
    acc = defaultdict(lambda: dict(iv=[], covsum=0, s2s1=0.0, mapq_min=99, nblk=0, blklen=[],
                                   qnames=set(), strands=set(), de_w=0.0, qmid=[], s1max=0.0,
                                   qproj=[], ivq=[], maxsep=0.0))
    for r in df.itertuples(index=False):
        off = win_index.get(r.tname)
        if off is None:
            continue
        w0 = r.tstart // WIN
        w1 = (r.tend - 1) // WIN
        for w in range(w0, w1 + 1):
            ws = w * WIN
            we = ws + WIN
            lo = max(r.tstart, ws)
            hi = min(r.tend, we)
            if hi <= lo:
                continue
            ov = hi - lo
            a = acc[off + w]
            a['iv'].append((lo - ws, hi - ws))
            a['ivq'].append(r.qname)
            a['covsum'] += ov
            a['s2s1'] = max(a['s2s1'], r.s2s1)
            a['s1max'] = max(a['s1max'], r.s1 if r.s1 == r.s1 else 0.0)
            a['mapq_min'] = min(a['mapq_min'], r.mapq)
            a['nblk'] += 1
            # LOCAL block length: the part of this block inside THIS window. The whole-block
            # length is a contig-scale number and cannot express 'the window shattered'.
            a['blklen'].append(hi - lo)
            a['qnames'].add(r.qname)
            a['strands'].add(r.strand)
            a['de_w'] += (r.de if r.de == r.de else 0.0) * ov
            a['qmid'].append((r.qstart + r.qend) // 2)
            # Project the WINDOW MIDPOINT into query coordinates using this block's
            # linear ref->query correspondence. Unlike the block midpoint, this is tied to
            # the homologous locus and is therefore comparable across settings that
            # segment the same alignment differently.
            wmid = (max(ws, r.tstart) + min(we, r.tend)) // 2
            tspan = r.tend - r.tstart
            if tspan > 0:
                frac = (wmid - r.tstart) / tspan
                qproj = (r.qstart + frac * (r.qend - r.qstart)) if r.strand == '+' \
                        else (r.qend - frac * (r.qend - r.qstart))
                a['qproj'].append((ov, qproj))

    # F2 support: the largest separation between query loci that each claim a substantial
    # (>= CONTRADICT_FRAC) share of the window. Different query sequences => infinite
    # separation (encoded as np.inf).
    CONTRADICT_FRAC = 0.20
    for wid, a in acc.items():
        claims = {}
        for (lo, hi), qn, (w, q) in zip(a['iv'], a['ivq'], a['qproj']):
            claims.setdefault((qn, round(q / 1e6)), [0, qn, q])
            claims[(qn, round(q / 1e6))][0] += hi - lo
        big = [v for v in claims.values() if v[0] >= CONTRADICT_FRAC * WIN]
        sep = 0.0
        for i in range(len(big)):
            for j in range(i + 1, len(big)):
                if big[i][1] != big[j][1]:
                    sep = np.inf
                else:
                    sep = max(sep, abs(big[i][2] - big[j][2]))
        a['maxsep'] = sep

    def union_len(ivs):
        ivs = sorted(ivs)
        tot = 0
        ce = -1
        cs = -1
        for s, e in ivs:
            if s > ce:
                if ce > cs:
                    tot += ce - cs
                cs, ce = s, e
            else:
                ce = max(ce, e)
        if ce > cs:
            tot += ce - cs
        return tot

    out = []
    for wid, a in acc.items():
        # dominant query name = the one contributing most covered bp in this window
        qb = {}
        for (lo, hi), qn in zip(a['iv'], a['ivq']):
            qb[qn] = qb.get(qn, 0) + (hi - lo)
        dom_q = max(qb, key=qb.get)
        # projected query position: coverage-weighted over blocks from the dominant query
        pv = [(w, q) for (w, q), qn in zip(a['qproj'], a['ivq']) if qn == dom_q]
        qpos = sum(w * q for w, q in pv) / sum(w for w, q in pv) if pv else np.nan
        out.append((wid, union_len(a['iv']), a['covsum'], a['s2s1'], a['s1max'], a['mapq_min'],
                    a['nblk'], float(np.median(a['blklen'])), len(a['qnames']), len(a['strands']),
                    a['de_w'] / a['covsum'] if a['covsum'] else np.nan,
                    dom_q, qpos, a['maxsep']))
    return pd.DataFrame(out, columns=['wid','cov_bp','cov_bp_sum','s2s1_contig','s1_max',
                                      'mapq_min','n_blocks','median_blocklen','n_qnames',
                                      'n_strands','de_mean','top_qname','qproj','max_qsep']
                        ).set_index('wid')


def build_win_index(fai_path, exclude=('chrY','chrM')):
    fai = pd.read_csv(fai_path, sep='\t', header=None,
                      names=['chrom','length','off','lb','lw'])
    fai = fai[~fai.chrom.isin(exclude)].reset_index(drop=True)
    idx = {}
    off = 0
    for c, L in zip(fai.chrom, fai.length):
        idx[c] = off
        off += int(np.ceil(L / WIN))
    return idx, off
