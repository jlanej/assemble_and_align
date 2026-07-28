#!/usr/bin/env python
"""
PROTOTYPE 2 / STEP B -- multi-tool, multi-parameter alignment sweep.

For every locus in the fixed corpus, align the SAME query sequence to the SAME
reference sequence under 32 aligner settings spanning two genuinely different
algorithms, and derive variant calls from each alignment with up to three
independent callers.  Because the sequence pair is fixed, every callset
difference is attributable to alignment representation or caller behaviour.

Axes
  ALIGNER  minimap2 2.31 (seed-chain-extend)  x 24 settings
             presets asm5/asm10/asm20; z-drop; chaining bandwidth -r; max gap -g;
             gap open/extend -O/-E; seeding -k/-w; secondary reporting -N/-p/--secondary
           MUMmer4 nucmer (maximal exact matches + clustering) x 8 settings
             cluster length -c/-l, --maxmatch, delta-filter -1/-m/-q/-r/none
  CALLER   paftools.js call   on minimap2 PAF   (small variants + SVs)
           svim-asm haploid   on minimap2 BAM   (SVs; independent caller, SAME alignment)
           show-snps/-diff    on nucmer delta   (small variants / breakpoints)

Outputs (parquet, tidy)
  sweep_calls.parquet     one row per (locus, setting, caller, variant)
  sweep_runtime.parquet   one row per (locus, setting, stage) with wall seconds
"""
import os, re, subprocess, sys, time, glob, shutil, tempfile
# ThreadPoolExecutor, not ProcessPoolExecutor: the sandbox denies the POSIX semaphore
# query that process pools require, and all real work happens in subprocesses anyway.
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd

REF_DIR, QRY_DIR = 'corpus/ref', 'corpus/qry'
OUT = 'sweep_out'
# caller settings held FIXED across the aligner sweep so aligner variance is isolated.
# thresholds are lowered from paftools defaults (-l 10000 -L 50000 -q 5) because at
# segmental-duplication loci alignment blocks are short and MAPQ is 0 by construction;
# the defaults would silently discard exactly the calls this experiment is about.
PT_FIXED = '-l 1000 -L 5000 -q 0'

MM2 = {
    # name              : extra flags appended after the preset
    'mm2_asm5':          '-x asm5',
    'mm2_asm10':         '-x asm10',
    'mm2_asm20':         '-x asm20',
    'mm2_asm10_z50':     '-x asm10 -z 50,25',
    'mm2_asm10_z400':    '-x asm10 -z 400,200',
    'mm2_asm10_z1000':   '-x asm10 -z 1000,500',
    'mm2_asm10_r1k':     '-x asm10 -r 1k',
    'mm2_asm10_r10k':    '-x asm10 -r 10k',
    'mm2_asm10_r500k':   '-x asm10 -r 10k,500k',
    'mm2_asm10_g1k':     '-x asm10 -g 1k',
    'mm2_asm10_g100k':   '-x asm10 -g 100k',
    'mm2_asm10_O8_24':   '-x asm10 -O 8,24',
    'mm2_asm10_O32_82':  '-x asm10 -O 32,82',
    'mm2_asm10_E3_1':    '-x asm10 -E 3,1',
    'mm2_asm10_E4_2':    '-x asm10 -E 4,2',
    'mm2_asm10_secno':   '-x asm10 --secondary=no',
    'mm2_asm10_N5':      '-x asm10 -N 5',
    'mm2_asm10_p01':     '-x asm10 -p 0.1',
    'mm2_asm10_p09':     '-x asm10 -p 0.9',
    'mm2_asm10_k15w10':  '-x asm10 -k 15 -w 10',
    'mm2_asm10_k25w25':  '-x asm10 -k 25 -w 25',
    'mm2_asm5_z1000':    '-x asm5 -z 1000,500',
    'mm2_asm20_z50':     '-x asm20 -z 50,25',
    'mm2_asm10_noflt':   '-x asm10 -p 0 -N 100',
}
NUC = {
    # name          : (nucmer flags, delta-filter flags or '' for unfiltered)
    'nuc_c65_1':      ('-c 65',            '-1'),
    'nuc_c65_m':      ('-c 65',            '-m'),
    'nuc_c65_q':      ('-c 65',            '-q'),
    'nuc_c65_r':      ('-c 65',            '-r'),
    'nuc_c20_1':      ('-c 20 -l 15',      '-1'),
    'nuc_c200_1':     ('-c 200',           '-1'),
    'nuc_c65_none':   ('-c 65',            ''),
    'nuc_mm_1':       ('--maxmatch -c 65', '-1'),
}


def sh(cmd, timeout=1800):
    return subprocess.run(cmd, shell=True, text=True, capture_output=True,
                          timeout=timeout)


def classify(ref, alt):
    """Uniform variant typing from a REF/ALT allele pair."""
    if len(ref) == 1 and len(alt) == 1:
        return 'SNV', 0
    d = len(alt) - len(ref)
    return ('INS' if d > 0 else 'DEL'), abs(d)


# ---------------------------------------------------------------- VCF -> records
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
        pos, ref, alt, info = int(f[1]), f[3].upper(), f[4].upper(), (f[7] if len(f) > 7 else '')
        if alt in ('.', '') or ',' in alt:
            continue
        m = re.search(r'SVTYPE=([A-Z_]+)', info)
        if m and m.group(1) not in ('SNV',):          # symbolic SV record (svim-asm)
            svt = m.group(1)
            ml = re.search(r'SVLEN=(-?\d+)', info)
            svlen = abs(int(ml.group(1))) if ml else 0
            vt = {'DEL': 'DEL', 'INS': 'INS', 'DUP': 'INS', 'DUP_TANDEM': 'INS',
                  'DUP_INT': 'INS', 'DUP:TANDEM': 'INS'}.get(svt, 'OTHER')
            if vt == 'OTHER' and svlen == 0:
                me = re.search(r'END=(\d+)', info)
                svlen = abs(int(me.group(1)) - pos) if me else 0
            recs.append((caller, vt, pos, svlen, svt))
        else:
            vt, svlen = classify(ref, alt)
            recs.append((caller, vt, pos, svlen, vt))
    return recs


# --------------------------------------------------------- show-snps -> records
def parse_snps(path, caller='show-snps'):
    """MUMmer show-snps -HTlr rows -> SNV records plus merged indel runs."""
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
        vt = 'DEL' if s2 == '.' else 'INS'     # '.' in query => deleted from query
        # merge consecutive rows of the same type into one indel event.
        # DEL advances the reference position by 1 per row; INS repeats it.
        if run and run[1] == vt and (
                (vt == 'DEL' and p1 == run[2] + run[3]) or (vt == 'INS' and p1 == run[2])):
            run = (caller, vt, run[2], run[3] + 1, vt)
        else:
            if run:
                recs.append(run)
            run = (caller, vt, p1, 1, vt)
    if run:
        recs.append(run)
    return recs


def parse_diff(path, caller='show-diff'):
    """MUMmer show-diff -qH breakpoint rows -> coarse SV records (ref coords)."""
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


# ----------------------------------------------------------------- per-locus run
def run_locus(locus):
    ref, qry = f'{REF_DIR}/{locus}.fa', f'{QRY_DIR}/{locus}.fa'
    wd = tempfile.mkdtemp(prefix=f'sw_{locus}_', dir=OUT)
    calls, times = [], []

    def rec_time(setting, stage, sec, ok, note=''):
        times.append(dict(locus=locus, setting=setting, stage=stage,
                          seconds=sec, ok=ok, note=note))

    if not os.path.exists(ref + '.fai'):
        sh(f'samtools faidx {ref}')

    for name, flags in MM2.items():
        paf = f'{wd}/{name}.paf'
        t = time.time()
        r = sh(f'minimap2 -c {flags} --cs -t 1 {ref} {qry} 2>/dev/null '
               f'| sort -k6,6 -k8,8n > {paf}')
        rec_time(name, 'align_paf', time.time() - t, r.returncode == 0)
        nblk = sum(1 for _ in open(paf)) if os.path.exists(paf) else 0
        rec_time(name, 'n_blocks', 0, True, str(nblk))

        vcf = f'{wd}/{name}.pt.vcf'
        t = time.time()
        r = sh(f'paftools.js call {PT_FIXED} -f {ref} -s asm {paf} > {vcf} 2>/dev/null')
        rec_time(name, 'call_paftools', time.time() - t, r.returncode == 0)
        for c in parse_vcf(vcf, 'paftools'):
            calls.append((locus, name, 'minimap2') + c)

        # same aligner, independent SV caller -> separates aligner from caller variance
        bam = f'{wd}/{name}.bam'
        t = time.time()
        r = sh(f'minimap2 -a {flags} -t 1 {ref} {qry} 2>/dev/null '
               f'| samtools sort -o {bam} - 2>/dev/null && samtools index {bam}')
        rec_time(name, 'align_bam', time.time() - t, r.returncode == 0)
        if r.returncode == 0:
            t = time.time()
            r2 = sh(f'svim-asm haploid --sample asm {wd}/sv_{name} {bam} {ref} '
                    f'> /dev/null 2>&1')
            rec_time(name, 'call_svimasm', time.time() - t, r2.returncode == 0)
            for c in parse_vcf(f'{wd}/sv_{name}/variants.vcf', 'svim-asm'):
                calls.append((locus, name, 'minimap2') + c)

    for name, (nf, ff) in NUC.items():
        pre = f'{wd}/{name}'
        t = time.time()
        r = sh(f'nucmer {nf} -t 1 -p {pre} {ref} {qry} 2>/dev/null')
        rec_time(name, 'align_delta', time.time() - t, r.returncode == 0)
        d = pre + '.delta'
        if not os.path.exists(d):
            continue
        if ff:
            t = time.time()
            sh(f'delta-filter {ff} {d} > {pre}.f.delta 2>/dev/null')
            rec_time(name, 'delta_filter', time.time() - t, True)
            d = pre + '.f.delta'
        t = time.time()
        sh(f'show-snps -HTlr {d} > {pre}.snps 2>/dev/null')
        sh(f'show-diff -qH {d} > {pre}.diff 2>/dev/null')
        rec_time(name, 'call_showsnps', time.time() - t, True)
        for c in parse_snps(f'{pre}.snps'):
            calls.append((locus, name, 'nucmer') + c)
        for c in parse_diff(f'{pre}.diff'):
            calls.append((locus, name, 'nucmer') + c)

    shutil.rmtree(wd, ignore_errors=True)
    cdf = pd.DataFrame(calls, columns=['locus', 'setting', 'tool', 'caller',
                                       'vtype', 'pos', 'svlen', 'raw_type'])
    return cdf, pd.DataFrame(times)


def main():
    os.makedirs(OUT, exist_ok=True)
    loci = sorted(os.path.basename(p)[:-3] for p in glob.glob(f'{REF_DIR}/*.fa'))
    if len(sys.argv) > 1:
        loci = loci[:int(sys.argv[1])]
    C, T = [], []
    nw = int(os.environ.get('NW', '8'))
    with ThreadPoolExecutor(max_workers=nw) as ex:
        futs = {ex.submit(run_locus, l): l for l in loci}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                c, t = f.result()
                C.append(c); T.append(t)
            except Exception as e:
                print(f'FAIL {futs[f]}: {e}', flush=True)
            if i % 10 == 0:
                print(f'{i}/{len(loci)} loci', flush=True)
    calls = pd.concat(C, ignore_index=True)
    rt = pd.concat(T, ignore_index=True)
    calls.to_parquet('sweep_calls.parquet', index=False)
    rt.to_parquet('sweep_runtime.parquet', index=False)
    print('calls', calls.shape, 'runtime rows', rt.shape)
    print(calls.groupby(['tool', 'caller']).size().to_dict())


if __name__ == '__main__':
    main()
