"""Phase / register-drift measurement engine.

Coordinate conventions used throughout, stated explicitly:
  * cenSat BED files are 0-based, half-open  [start, end)
  * samtools faidx regions are 1-based, INCLUSIVE
  * conversion: BED [s, e)  ->  samtools "chr:{s+1}-{e}"
All probe coordinates recorded in output tables are given as samtools-style
1-based inclusive region strings, so they can be pasted straight into
`samtools faidx`.

Sequence extraction here is LENGTH-PRESERVING (N and other non-ACGT characters
are retained, so len(result) == region span).

NOTE on the user's dot_plot.extract_sequence(): its DOCSTRING says it returns
sequence "with all non-ACGT characters removed", but the CODE does not do that
-- it only joins the FASTA lines and upper-cases, so it is in fact
length-preserving too (verified directly on a synthetic FASTA containing N:
both extractors returned the identical 23-character string with all 7 Ns kept).
We use our own extractor so that the length guarantee is explicit and checked
rather than resting on a docstring that contradicts its implementation.
CHM13v2.0 is gapless across the intervals analysed here (N-fraction 0.000 for
every window), so the distinction does not affect any reported number.
"""

import subprocess
import numpy as np
from scipy.signal import fftconvolve

HS1 = "data/seq/hs1.fa.bgz"

# ── length-preserving extraction ────────────────────────────────────────────

_VALID = b"ACGT"


def faidx(fasta, region):
    """Return upper-cased sequence for a samtools 1-based inclusive region.

    Length preserving: non-ACGT characters are retained (as-is, upper-cased),
    so len(result) == region span.  Raises on samtools failure.
    """
    p = subprocess.run(["samtools", "faidx", fasta, region],
                       capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"samtools faidx {region}: {p.stderr.strip()}")
    lines = p.stdout.split("\n")
    return "".join(l.strip() for l in lines if not l.startswith(">")).upper()


def bed_to_region(chrom, start0, end):
    """BED 0-based half-open -> samtools 1-based inclusive region string."""
    return f"{chrom}:{start0 + 1}-{end}"


# ── one-hot encoding ────────────────────────────────────────────────────────

def onehot(seq):
    """(4, n) float64 one-hot over ACGT.  Non-ACGT rows are all-zero, so they
    contribute 0 matches and are excluded from the numerator; the denominator
    is handled separately via the valid-base mask."""
    a = np.frombuffer(seq.encode("latin-1"), dtype=np.uint8)
    oh = np.zeros((4, len(a)), dtype=np.float64)
    for i, c in enumerate(_VALID):
        oh[i] = (a == c)
    return oh


def valid_mask(seq):
    a = np.frombuffer(seq.encode("latin-1"), dtype=np.uint8)
    m = np.zeros(len(a), dtype=np.float64)
    for c in _VALID:
        m += (a == c)
    return m


def n_fraction(seq):
    if not seq:
        return 1.0
    return 1.0 - float(valid_mask(seq).sum()) / len(seq)


# ── shift-identity between two sequences, all shifts at once ────────────────

def shift_identity(a, b, smax, min_overlap_frac=0.5):
    """Base identity between `a` and `b` for every integer shift in [-smax, smax].

    Definition: for shift s, compare a[i] with b[i + s] over all i where both
    positions exist AND both bases are valid ACGT.  identity(s) = matches /
    comparable_positions.  Shifts whose comparable-position count falls below
    min_overlap_frac * min(len(a), len(b)) are returned as NaN, so a shift can
    never win by being evaluated on a tiny, noisy overlap.

    Implemented as an FFT cross-correlation of one-hot encodings: O(n log n)
    for ALL shifts, rather than O(n * smax) for a shift loop.

    Returns (shifts, identity, comparable) where shifts is the integer array
    [-smax..smax], identity is the per-shift base identity (NaN where the
    overlap floor is not met) and comparable is the per-shift count of
    positions where both bases were valid ACGT.
    """
    A, B = onehot(a), onehot(b)
    mA, mB = valid_mask(a), valid_mask(b)
    na, nb = len(a), len(b)

    # cross-correlation: corr[lag] = sum_i A[i] * B[i + lag]
    # fftconvolve(A, B[::-1]) gives correlation; index lag=0 at nb-1
    match = np.zeros(na + nb - 1, dtype=np.float64)
    for c in range(4):
        match += fftconvolve(A[c], B[c][::-1], mode="full")
    denom = fftconvolve(mA, mB[::-1], mode="full")

    # conv(A, reversed(B))[nb-1-s] == sum_j A[j] * B[j+s], i.e. lag index
    # DECREASES with s.  Getting this backwards silently flips the sign of every
    # reported shift (caught by the naive cross-check, which is why it is run).
    zero = nb - 1
    shifts = np.arange(-smax, smax + 1)
    idx = zero - shifts
    ok = (idx >= 0) & (idx < len(match))
    num = np.full(len(shifts), np.nan)
    den = np.full(len(shifts), np.nan)
    num[ok] = match[idx[ok]]
    den[ok] = denom[idx[ok]]

    floor = min_overlap_frac * min(na, nb)
    ident = np.where(den >= floor, num / np.maximum(den, 1.0), np.nan)
    return shifts, ident, den


def self_shift_profile(seq, pmax, min_overlap_frac=0.5):
    """Identity between seq and itself at shift p, for p = 0..pmax.
    This is the period-detection / modelled-array screen statistic:
    fraction of bases with s[i] == s[i+p]."""
    shifts, ident, den = shift_identity(seq, seq, pmax, min_overlap_frac)
    keep = shifts >= 0
    return shifts[keep], ident[keep], den[keep]


def best_shift(a, b, smax, exclude_zero=False, min_overlap_frac=0.5):
    """Return dict with I_exact (shift 0), best shift and its identity."""
    shifts, ident, den = shift_identity(a, b, smax, min_overlap_frac)
    z = np.where(shifts == 0)[0][0]
    I0 = ident[z]
    cand = ident.copy()
    if exclude_zero:
        cand[z] = np.nan
    if np.all(np.isnan(cand)):
        return dict(I_exact=I0, shift=np.nan, I_best=np.nan,
                    n_shifts=0, overlap=np.nan)
    j = int(np.nanargmax(cand))
    return dict(I_exact=float(I0), shift=int(shifts[j]), I_best=float(cand[j]),
                n_shifts=int(np.sum(~np.isnan(cand))), overlap=float(den[j]),
                shifts=shifts, ident=ident)


# ── matched null: destroy order, keep composition, SAME search width ────────

def pair_measure(seq, posA, posB, W, smax, rng=None, n_null=3):
    """Measure phase rescue for two probes drawn from `seq` (interval-local
    0-based offsets), with a FULL-OVERLAP search.

    The pilot design compared two equal-length W=2000 probes over shifts up to
    +/-2034.  At |shift| ~ 1949 that leaves only ~51 comparable bases, so a
    "rescued identity" can be an artefact of a vanishing denominator.  Here
    probe A has length W and probe B is extracted with smax bp of flank on each
    side (length W + 2*smax), so EVERY shift in [-smax, +smax] is scored on the
    full W bases.  Reported shift is the phase offset of B relative to A
    (positive = B must be read further right to match A).

    Returns None if either probe is unavailable or exceeds the N-fraction cap.
    """
    a = seq[posA:posA + W]
    lo, hi = posB - smax, posB + W + smax
    if lo < 0 or hi > len(seq) or len(a) < W:
        return None
    b = seq[lo:hi]
    fa, fb = n_fraction(a), n_fraction(b)
    if fa > 0.05 or fb > 0.05:
        return None
    shifts, ident, den = shift_identity(a, b, smax + W, min_overlap_frac=0.0)
    # b[j] = seq[posB - smax + j]; a[i] = seq[posA + i]; a[i] vs b[i+s] aligns
    # sequence positions posA+i and posB-smax+i+s, so phase = s - smax.
    phase = shifts - smax
    keep = (np.abs(phase) <= smax) & (den >= 0.9 * W)
    if not keep.any():
        return None
    ph, idt = phase[keep], ident[keep]
    z = np.where(ph == 0)[0]
    I_exact = float(idt[z[0]]) if len(z) else np.nan
    j = int(np.nanargmax(idt))
    out = dict(I_exact=I_exact, shift=int(ph[j]), I_best=float(idt[j]),
               n_shift_candidates=int(np.sum(np.isfinite(idt))),
               n_fraction_A=fa, n_fraction_B=fb,
               min_comparable_bases=float(np.nanmin(den[keep])))
    if rng is not None and n_null > 0:
        nulls = []
        aa = np.frombuffer(a.encode("latin-1"), dtype=np.uint8).copy()
        bb = np.frombuffer(b.encode("latin-1"), dtype=np.uint8).copy()
        for _ in range(n_null):
            rng.shuffle(aa)
            rng.shuffle(bb)
            s2, i2, d2 = shift_identity(aa.tobytes().decode("latin-1"),
                                        bb.tobytes().decode("latin-1"),
                                        smax + W, min_overlap_frac=0.0)
            p2 = s2 - smax
            k2 = (np.abs(p2) <= smax) & (d2 >= 0.9 * W)
            nulls.append(float(np.nanmax(i2[k2])))
        out["null_I_best"] = float(np.mean(nulls))
        out["null_I_best_sd"] = float(np.std(nulls))
        out["n_null"] = n_null
        out["excess"] = out["I_best"] - out["null_I_best"]
    return out, (ph, idt)


def offset_identity_profile(seq, posA, W, dmax):
    """J(d) = base identity between anchor A = seq[posA:posA+W] and the window
    seq[posA+d : posA+d+W], for every integer d in [0, dmax].

    KEY IDENTITY that makes the phase surface cheap and honest: comparing A[i]
    against B[i+s] where B starts at posA+sep aligns sequence positions posA+i
    and posA+sep+s+i.  So identity depends ONLY on the total offset (sep + s):

        identity(separation, shift) = J(separation + shift)

    The nominal 2-D phase surface is therefore exactly constant along
    anti-diagonals, and the entire surface for all separations and all shifts
    follows from ONE 1-D profile, computed here with a single FFT
    cross-correlation instead of a nested loop.  This is a structural fact
    about the statistic, not an approximation.

    Returns (d, J, comparable) with NaN where comparable bases < 0.9*W.
    """
    A = onehot(seq[posA:posA + W])
    mA = valid_mask(seq[posA:posA + W])
    end = min(len(seq), posA + dmax + W)
    L = seq[posA:end]
    B = onehot(L)
    mB = valid_mask(L)
    num = np.zeros(len(L) - W + 1)
    for c in range(4):
        num += fftconvolve(B[c], A[c][::-1], mode="valid")
    den = fftconvolve(mB, mA[::-1], mode="valid")
    d = np.arange(len(num))
    J = np.where(den >= 0.9 * W, num / np.maximum(den, 1.0), np.nan)
    keep = d <= dmax
    return d[keep], J[keep], den[keep]


def phase_surface(seq, posA, W, period, sep_multiples, dmax=None):
    """Identity as a function of (separation snapped to k*period, phase shift).

    Rows = phase shift in [-period, +period]; cols = separation k*period.
    Values are J(sep + shift) from offset_identity_profile, so the surface is
    exact rather than sampled.  Returns a 5-tuple
    (shifts, separations, surface, ridge, ridge_val): ridge[k] is the argmax
    shift at separation k -- the quantity that distinguishes a coherent tilted
    ridge (cumulative drift) from a scattered ridge (arbitrary per-copy
    register) -- and ridge_val[k] is the identity attained there.
    """
    seps = np.asarray([int(m) * period for m in sep_multiples], dtype=int)
    if dmax is None:
        dmax = int(seps.max()) + period + 1
    d, J, den = offset_identity_profile(seq, posA, W, dmax)
    shifts = np.arange(-period, period + 1)
    surf = np.full((len(shifts), len(seps)), np.nan)
    for j, sp in enumerate(seps):
        idx = sp + shifts
        ok = (idx >= 0) & (idx < len(J))
        surf[ok, j] = J[idx[ok]]
    ridge = np.full(len(seps), np.nan)
    ridge_val = np.full(len(seps), np.nan)
    for j in range(len(seps)):
        col = surf[:, j]
        if np.all(np.isnan(col)):
            continue
        i = int(np.nanargmax(col))
        ridge[j] = shifts[i]
        ridge_val[j] = col[i]
    return shifts, seps, surf, ridge, ridge_val


def shuffled_null(a, b, smax, rng, min_overlap_frac=0.5):
    """Best-of-N shift identity for order-destroyed sequence of identical
    composition.  Both probes are independently permuted within their own
    window, so mononucleotide composition (and therefore the chance identity
    floor) is preserved exactly while all periodic order is destroyed.  The
    SAME +/- smax search is applied, so the best-of-N search bonus is matched."""
    aa = np.frombuffer(a.encode("latin-1"), dtype=np.uint8).copy()
    bb = np.frombuffer(b.encode("latin-1"), dtype=np.uint8).copy()
    rng.shuffle(aa)
    rng.shuffle(bb)
    return best_shift(aa.tobytes().decode("latin-1"),
                      bb.tobytes().decode("latin-1"),
                      smax, min_overlap_frac=min_overlap_frac)


# ── intervals ───────────────────────────────────────────────────────────────

import re

_PAREN = re.compile(r"\([^)]*\)")
_TRAIL = re.compile(r"_\d+.*$")


def parse_family(name):
    """cenSat col4 -> family.  Strip '(...)' then a trailing '_<digits>...'."""
    s = _PAREN.sub("", name)
    s = _TRAIL.sub("", s)
    return s.strip("_")


def load_censat(path="data/censat/chm13v2.0_censat_v2.1.bed"):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            rows.append(dict(chrom=f[0], start=int(f[1]), end=int(f[2]),
                             name=f[3], family=parse_family(f[3]),
                             length=int(f[2]) - int(f[1])))
    return rows


# ── Wilson interval for proportions ─────────────────────────────────────────

def wilson(k, n, z=1.959963985):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def boot_ci(x, nboot=10000, seed=0, stat=np.mean):
    """Percentile bootstrap CI.  Returns (point, lo, hi, n)."""
    x = np.asarray([v for v in x if np.isfinite(v)], dtype=float)
    n = len(x)
    if n == 0:
        return (np.nan, np.nan, np.nan, 0)
    if n == 1:
        return (float(stat(x)), np.nan, np.nan, 1)
    rng = np.random.default_rng(seed)
    bs = stat(x[rng.integers(0, n, size=(nboot, n))], axis=1)
    return (float(stat(x)), float(np.percentile(bs, 2.5)),
            float(np.percentile(bs, 97.5)), n)
