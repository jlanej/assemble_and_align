#!/usr/bin/env python
"""TRACK 3 / STEP 2 -- the Prototype 2 sweep re-run on a REAL de novo assembly.

Protocol is copied from Prototype 2's sweep.py without modification to the
aligner settings, the caller thresholds, or the consensus rules, so the two
experiments differ in exactly ONE term: the query sequence is NA19240 HPRC
release2 assembly sequence instead of CHM13 reference sequence.

DELIBERATE DEVIATION (logged in PREREGISTRATION.md §5): svim-asm is not run.
It consumed 59% of Prototype 2's compute budget, is an SV caller that produced
n=184 small-indel consensus variants against paftools' 10,727, and does not
enter the headline SNV/indel instability comparison this track is matched on.
Aligner settings and paftools/MUMmer callers are unchanged.

Each locus is run TWICE, once per haplotype, as an independent query.
"""
import os, re, sys, glob, time, shutil, tempfile, subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd

REF_DIR, QRY_DIR, OUT = 'corpus/ref', 'corpus/qry', 'sweep_out'
PT_FIXED = '-l 1000 -L 5000 -q 0'          # identical to Prototype 2

MM2 = {
    'mm2_asm5': '-x asm5', 'mm2_asm10': '-x asm10', 'mm2_asm20': '-x asm20',
    'mm2_asm10_z50': '-x asm10 -z 50,25', 'mm2_asm10_z400': '-x asm10 -z 400,200',
    'mm2_asm10_z1000': '-x asm10 -z 1000,500', 'mm2_asm10_r1k': '-x asm10 -r 1k',
    'mm2_asm10_r10k': '-x asm10 -r 10k', 'mm2_asm10_r500k': '-x asm10 -r 10k,500k',
    'mm2_asm10_g1k': '-x asm10 -g 1k', 'mm2_asm10_g100k': '-x asm10 -g 100k',
    'mm2_asm10_O8_24': '-x asm10 -O 8,24', 'mm2_asm10_O32_82': '-x asm10 -O 32,82',
    'mm2_asm10_E3_1': '-x asm10 -E 3,1', 'mm2_asm10_E4_2': '-x asm10 -E 4,2',
    'mm2_asm10_secno': '-x asm10 --secondary=no', 'mm2_asm10_N5': '-x asm10 -N 5',
    'mm2_asm10_p01': '-x asm10 -p 0.1', 'mm2_asm10_p09': '-x asm10 -p 0.9',
    'mm2_asm10_k15w10': '-x asm10 -k 15 -w 10', 'mm2_asm10_k25w25': '-x asm10 -k 25 -w 25',
    'mm2_asm5_z1000': '-x asm5 -z 1000,500', 'mm2_asm20_z50': '-x asm20 -z 50,25',
    'mm2_asm10_noflt': '-x asm10 -p 0 -N 100',
}
NUC = {
    'nuc_c65_1': ('-c 65', '-1'), 'nuc_c65_m': ('-c 65', '-m'),
    'nuc_c65_q': ('-c 65', '-q'), 'nuc_c65_r': ('-c 65', '-r'),
    'nuc_c20_1': ('-c 20 -l 15', '-1'), 'nuc_c200_1': ('-c 200', '-1'),
    'nuc_c65_none': ('-c 65', ''), 'nuc_mm_1': ('--maxmatch -c 65', '-1'),
}


def sh(cmd, timeout=3600):
    try:
        return subprocess.run(cmd, shell=True, text=True, capture_output=True,
                              timeout=timeout)
    except subprocess.TimeoutExpired:
        class R: returncode = 124; stdout = ''; stderr = 'timeout'
        return R()


def classify(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return 'SNV', 0
    d = len(alt) - len(ref)
    return ('INS' if d > 0 else 'DEL'), abs(d)


def parse_vcf(path, caller):
    recs = []
    if not os.path.exists(path):
        return recs
    for ln in open(path):
        if ln.startswith('#'):
            continue
        f = ln.rstrip('\n').split('\t')
        if len(f) < 5:
            continue
        pos, ref, alt = int(f[1]), f[3].upper(), f[4].upper()
        if alt in ('.', '') or ',' in alt:
            continue
        vt, svlen = classify(ref, alt)
        recs.append((caller, vt, pos, svlen, vt))
    return recs


def parse_snps(path, caller='show-snps'):
    recs, run = [], None
    if not os.path.exists(path):
        return recs
    for ln in open(path):
        f = ln.rstrip('\n').split('\t')
        if len(f) < 4:
            continue
        try:
            p1 = int(f[0])
        except ValueError:
            continue
        s1, s2 = f[1].upper(), f[2].upper()
        if s1 != '.' and s2 != '.':
            if run:
                recs.append(run); run = None
            recs.append((caller, 'SNV', p1, 0, 'SNV'))
            continue
        vt = 'DEL' if s2 == '.' else 'INS'
        if run and run[1] == vt and ((vt == 'DEL' and p1 == run[2] + run[3])
                                     or (vt == 'INS' and p1 == run[2])):
            run = (caller, vt, run[2], run[3] + 1, vt)
        else:
            if run:
                recs.append(run)
            run = (caller, vt, p1, 1, vt)
    if run:
        recs.append(run)
    return recs


def parse_diff(path, caller='show-diff'):
    recs = []
    if not os.path.exists(path):
        return recs
    for ln in open(path):
        f = ln.rstrip('\n').split('\t')
        if len(f) < 5:
            continue
        kind = f[1]
        try:
            s, e = int(f[2]), int(f[3])
        except ValueError:
            continue
        if kind in ('GAP', 'BRK', 'JMP', 'INV', 'SEQ', 'DUP'):
            recs.append((caller, 'OTHER', min(s, e), abs(e - s), kind))
    return recs


def run_job(job):
    locus, hap = job
    ref, qry = f'{REF_DIR}/{locus}.fa', f'{QRY_DIR}/{locus}.{hap}.fa'
    if not os.path.exists(qry):
        return pd.DataFrame(), pd.DataFrame()
    wd = tempfile.mkdtemp(prefix=f'sw_{locus}_{hap}_', dir=OUT)
    calls, times = [], []
    if not os.path.exists(ref + '.fai'):
        sh(f'samtools faidx {ref}')

    for name, flags in MM2.items():
        paf = f'{wd}/{name}.paf'
        t = time.time()
        r = sh(f'minimap2 -c {flags} --cs -t 1 {ref} {qry} 2>/dev/null '
               f'| sort -k6,6 -k8,8n > {paf}')
        nblk = sum(1 for _ in open(paf)) if os.path.exists(paf) else 0
        times.append(dict(locus=locus, hap=hap, setting=name, stage='align_paf',
                          seconds=time.time() - t, ok=r.returncode == 0, n_blocks=nblk))
        vcf = f'{wd}/{name}.pt.vcf'
        t = time.time()
        r = sh(f'paftools.js call {PT_FIXED} -f {ref} -s asm {paf} > {vcf} 2>/dev/null')
        times.append(dict(locus=locus, hap=hap, setting=name, stage='call_paftools',
                          seconds=time.time() - t, ok=r.returncode == 0, n_blocks=0))
        for c in parse_vcf(vcf, 'paftools'):
            calls.append((locus, hap, name, 'minimap2') + c)

    for name, (nf, ff) in NUC.items():
        pre = f'{wd}/{name}'
        t = time.time()
        r = sh(f'nucmer {nf} -t 1 -p {pre} {ref} {qry} 2>/dev/null')
        times.append(dict(locus=locus, hap=hap, setting=name, stage='align_delta',
                          seconds=time.time() - t, ok=r.returncode == 0, n_blocks=0))
        d = pre + '.delta'
        if not os.path.exists(d):
            continue
        if ff:
            sh(f'delta-filter {ff} {d} > {pre}.f.delta 2>/dev/null')
            d = pre + '.f.delta'
        t = time.time()
        sh(f'show-snps -HTlr {d} > {pre}.snps 2>/dev/null')
        sh(f'show-diff -qH {d} > {pre}.diff 2>/dev/null')
        times.append(dict(locus=locus, hap=hap, setting=name, stage='call_showsnps',
                          seconds=time.time() - t, ok=True, n_blocks=0))
        for c in parse_snps(f'{pre}.snps'):
            calls.append((locus, hap, name, 'nucmer') + c)
        for c in parse_diff(f'{pre}.diff'):
            calls.append((locus, hap, name, 'nucmer') + c)

    shutil.rmtree(wd, ignore_errors=True)
    return (pd.DataFrame(calls, columns=['locus', 'hap', 'setting', 'tool', 'caller',
                                         'vtype', 'pos', 'svlen', 'raw_type']),
            pd.DataFrame(times))


def main():
    os.makedirs(OUT, exist_ok=True)
    jobs = sorted((os.path.basename(p).split('.')[0], os.path.basename(p).split('.')[1])
                  for p in glob.glob(f'{QRY_DIR}/*.fa'))
    if len(sys.argv) > 1:
        jobs = jobs[:int(sys.argv[1])]
    C, T = [], []
    nw = int(os.environ.get('NW', '10'))
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=nw) as ex:
        futs = {ex.submit(run_job, j): j for j in jobs}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                c, t = f.result()
                C.append(c); T.append(t)
            except Exception as e:
                print(f'FAIL {futs[f]}: {e}', flush=True)
            if i % 10 == 0:
                print(f'{i}/{len(jobs)} jobs  {time.time()-t0:.0f}s', flush=True)
    calls = pd.concat(C, ignore_index=True)
    rt = pd.concat(T, ignore_index=True)
    calls.to_parquet('sweep_calls_real.parquet', index=False)
    rt.to_parquet('sweep_runtime_real.parquet', index=False)
    print('calls', calls.shape, 'runtime rows', rt.shape)
    print(calls.groupby(['tool', 'caller']).size().to_dict())


if __name__ == '__main__':
    main()
