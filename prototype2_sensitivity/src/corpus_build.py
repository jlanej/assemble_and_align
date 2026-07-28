#!/usr/bin/env python
"""
PROTOTYPE 2 / STEP A -- build the alignment-representation-sensitivity test corpus.

Design.  The "assembly" is T2T-CHM13v2.0 (hs1) regional sequence; the "reference" is
GRCh38 (hg38).  Both are finished, high-quality genomes staged locally, so for a given
locus the underlying sequence pair is FIXED.  Any callset difference observed later
between aligner/parameter settings is therefore purely a representation/algorithm
artifact, not assembly error.  This isolates representation instability by construction.

The hg38 -> hs1 counterpart discovery step (locating the CHM13 homologue) uses ONE
FIXED minimap2 setting and is deliberately performed here, BEFORE the sweep, so the
sweep cannot confound corpus definition with the quantity being measured.

Outputs
  corpus/ref/<locus>.fa    GRCh38 locus + flank            (alignment target)
  corpus/qry/<locus>.fa    CHM13 counterpart + flank       (alignment query = "assembly")
  corpus_manifest.csv      one row per locus, fully documenting provenance
"""
import gzip, os, subprocess, sys, shutil
import pandas as pd, numpy as np

HG38 = 'data/seq/hg38.fa.bgz'
HS1  = 'data/seq/hs1.fa.bgz'
FLANK = 150_000          # flank added to each side of the gene span on GRCh38
QRY_PAD = 50_000         # extra pad added to the CHM13 counterpart interval
CLUSTER_GAP = 300_000    # target-side gap tolerance when clustering mapping blocks
THREADS = 8
PRIMARY = {f'chr{c}' for c in list(range(1, 23)) + ['X', 'Y']}


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, text=True,
                          capture_output=True, **kw)


def chrom_sizes(fai):
    return {l.split('\t')[0]: int(l.split('\t')[1])
            for l in open(fai) if l.strip()}


def revcomp(s):
    return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]


def faidx(fa, region):
    """Return (header, sequence) for a samtools region string."""
    out = sh(f'samtools faidx {fa} "{region}"').stdout.splitlines()
    return out[0][1:], ''.join(out[1:]).upper()


def write_fa(path, name, seq, width=60):
    with open(path, 'w') as fh:
        fh.write(f'>{name}\n')
        for i in range(0, len(seq), width):
            fh.write(seq[i:i + width] + '\n')


# ----------------------------------------------------------------- locus table
def build_locus_table(panel_csv, refseq_gz):
    pan = pd.read_csv(panel_csv)
    loci = pan[['gene', 'chrom', 'txStart', 'txEnd', 'strand', 'panel_class']].copy()

    # documented GRCh38 reference errors -> known-answer positive controls.
    # false duplication: chr21p extra copy (GRC issue HG-2544) covering CBS/U2AF1/CRYAA.
    # collapsed duplication: genes where GRCh38 merged two true copies into one.
    FALSE_DUP = ['CBS', 'CRYAA', 'U2AF1', 'KCNE1', 'SIK1', 'ICOSLG', 'TRPM3']
    COLLAPSED = ['MAP2K3', 'KCNJ18', 'KCNJ12', 'FANCD2', 'GPRIN2', 'DUSP22',
                 'KMT2C', 'LPA', 'MUC3A', 'KATNAL2', 'TAS2R46']
    want = set(FALSE_DUP + COLLAPSED) - set(loci.gene)
    rows = []
    with gzip.open(refseq_gz, 'rt') as fh:
        for ln in fh:
            f = ln.rstrip('\n').split('\t')
            sym = f[12] if len(f) > 12 else None
            if sym in want and f[2] in PRIMARY:
                cls = ('known_falsedup' if sym in FALSE_DUP else 'known_collapsed')
                rows.append(dict(gene=sym, chrom=f[2], txStart=int(f[4]),
                                 txEnd=int(f[5]), strand=f[3], panel_class=cls))
    ke = pd.DataFrame(rows).drop_duplicates('gene')

    # the artifactual chr21p copy itself, as its own locus
    p21 = pd.DataFrame([dict(gene='chr21p_falsedup', chrom='chr21', txStart=6_427_259,
                             txEnd=6_580_181, strand='+', panel_class='known_falsedup')])
    return pd.concat([loci, ke, p21], ignore_index=True)


# ------------------------------------------------ counterpart discovery (FIXED)
def find_counterparts(loci, sizes38, workdir):
    """One fixed minimap2 -x asm20 run per chromosome, hg38 locus -> hs1 chromosome."""
    os.makedirs(workdir, exist_ok=True)
    hs1_sizes = chrom_sizes(HS1 + '.fai')
    best = {}
    for chrom, grp in loci.groupby('chrom'):
        if chrom not in hs1_sizes:
            continue
        qfa = f'{workdir}/{chrom}_hg38loci.fa'
        with open(qfa, 'w') as out:
            for _, r in grp.iterrows():
                s = max(0, r.ref_start); e = min(sizes38[chrom], r.ref_end)
                _, seq = faidx(HG38, f'{chrom}:{s+1}-{e}')
                out.write(f'>{r.locus_id}\n{seq}\n')
        tfa = f'{workdir}/{chrom}_hs1.fa'
        if not os.path.exists(tfa):
            _, seq = faidx(HS1, chrom)
            write_fa(tfa, chrom, seq)
        paf = f'{workdir}/{chrom}.map.paf'
        sh(f'minimap2 -cx asm20 -t {THREADS} --secondary=no {tfa} {qfa} > {paf} 2>/dev/null')

        # collect blocks, then CLUSTER them on the target with a fixed gap tolerance
        # and keep the single best-scoring cluster.  Naive min/max over all blocks
        # would fuse distant paralogous hits into a spurious multi-Mb interval.
        blocks = {}
        for ln in open(paf):
            f = ln.split('\t')
            blocks.setdefault((f[0], f[4], f[5]), []).append(
                (int(f[7]), int(f[8]), int(f[9])))
        by_q = {}
        for (q, strand, tname), bl in blocks.items():
            bl.sort()
            clusters, cur = [], [bl[0][0], bl[0][1], bl[0][2]]
            for ts, te, nm in bl[1:]:
                if ts - cur[1] <= CLUSTER_GAP:
                    cur[1] = max(cur[1], te); cur[2] += nm
                else:
                    clusters.append(cur); cur = [ts, te, nm]
            clusters.append(cur)
            cs, ce, cnm = max(clusters, key=lambda c: c[2])
            if q not in by_q or cnm > by_q[q][0]:
                by_q[q] = (cnm, strand, tname, cs, ce)
        for q, (nm, strand, tname, ts, te) in by_q.items():
            best[q] = dict(qry_chrom=tname, qry_strand=strand,
                           qry_start=max(0, ts - QRY_PAD),
                           qry_end=min(hs1_sizes[tname], te + QRY_PAD),
                           map_matching_bases=nm)
        os.remove(tfa)
    return best


def main():
    os.makedirs('corpus/ref', exist_ok=True)
    os.makedirs('corpus/qry', exist_ok=True)
    sizes38 = chrom_sizes(HG38 + '.fai')

    loci = build_locus_table('locus_panel.csv', 'data/ucsc/ncbiRefSeqSelect.txt.gz')
    loci = loci[loci.chrom.isin(PRIMARY)].copy()
    loci['locus_id'] = loci.gene.str.replace(r'[^A-Za-z0-9_]', '_', regex=True)
    loci = loci.drop_duplicates('locus_id').reset_index(drop=True)
    loci['ref_start'] = (loci.txStart - FLANK).clip(lower=0)
    loci['ref_end'] = [min(sizes38[c], e + FLANK) for c, e in zip(loci.chrom, loci.txEnd)]

    # Shrink the flank away from GRCh38 assembly gaps: if the padded interval runs
    # into an N-run outside the gene span, pull the boundary back to real sequence.
    # The gene span itself is never trimmed, so gap-adjacent loci stay in the corpus
    # (with their residual N content recorded in the manifest).
    st, en = [], []
    for _, r in loci.iterrows():
        _, s = faidx(HG38, f'{r.chrom}:{r.ref_start+1}-{r.ref_end}')
        gs, ge = r.txStart - r.ref_start, r.txEnd - r.ref_start
        i = 0
        while i < gs and s[i] == 'N':
            i += 1
        j = len(s)
        while j > ge and s[j - 1] == 'N':
            j -= 1
        st.append(r.ref_start + i); en.append(r.ref_start + j)
    loci['ref_start'], loci['ref_end'] = st, en
    loci['ref_len'] = loci.ref_end - loci.ref_start

    best = find_counterparts(loci, sizes38, 'corpus/_map')

    recs = []
    for _, r in loci.iterrows():
        b = best.get(r.locus_id)
        rec = r.to_dict()
        if b is None:
            rec.update(status='no_chm13_counterpart')
            recs.append(rec); continue
        rec.update(b)
        _, rseq = faidx(HG38, f'{r.chrom}:{r.ref_start+1}-{r.ref_end}')
        _, qseq = faidx(HS1, f"{b['qry_chrom']}:{b['qry_start']+1}-{b['qry_end']}")
        if b['qry_strand'] == '-':
            qseq = revcomp(qseq)
        write_fa(f'corpus/ref/{r.locus_id}.fa', f'{r.chrom}_{r.ref_start}_{r.ref_end}', rseq)
        write_fa(f'corpus/qry/{r.locus_id}.fa', f'chm13_{r.locus_id}', qseq)
        rec.update(status='ok', qry_len=len(qseq),
                   ref_n_frac=rseq.count('N') / max(1, len(rseq)),
                   qry_n_frac=qseq.count('N') / max(1, len(qseq)),
                   len_ratio=len(qseq) / max(1, len(rseq)))
        recs.append(rec)

    man = pd.DataFrame(recs)
    man.to_csv('corpus_manifest.csv', index=False)
    shutil.rmtree('corpus/_map', ignore_errors=True)
    print(man.status.value_counts().to_dict())
    print(man.groupby('panel_class').size().to_dict())


if __name__ == '__main__':
    main()
