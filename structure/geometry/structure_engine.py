"""Size-independent structural descriptors of tandem-repeat architecture.

Central statistic: the FORWARD k-mer period spectrum

    A(d) = P[ kmer(i) == kmer(i+d) ]   over valid positions i

computed EXACTLY for all lags d = 1..D. It is a probability, not a count,
so it is invariant to the length of the region analysed (up to sampling
noise) -- which is required here because the raw tile-Jaccard-vs-tile-size
relation was shown to be driven by k-mer set cardinality.

Exact algorithm: group positions by k-mer code, then within each group
count pairs separated by <= D using vectorised offset passes over the
(code, position)-sorted array. Number of passes is bounded by the maximum
multiplicity of any code inside a D-window, so cost is O(passes * n).
"""
import numpy as np
import subprocess

_MAP = str.maketrans("ACGTacgt", "\x00\x01\x02\x03\x00\x01\x02\x03")


def seq_to_codes(seq, k=21, canonical=False):
    """Return (codes, valid) for every window start; codes are int64.

    Memory O(n), k passes. Windows containing a non-ACGT base are marked
    invalid (their code value is meaningless and must not be used).
    """
    a = np.frombuffer(seq.translate(_MAP).encode("latin-1"), dtype=np.uint8)
    ok = (a < 4)
    n = len(a) - k + 1
    if n <= 0:
        return np.empty(0, np.int64), np.empty(0, bool)
    ai = np.where(ok, a, 0).astype(np.int64)
    fwd = np.zeros(n, np.int64)
    for j in range(k):                      # fwd = sum a[i+j] * 4**(k-1-j)
        fwd = fwd * 4 + ai[j:j + n]
    # valid = all k bases OK; rolling sum of ok
    cs = np.concatenate(([0], np.cumsum(ok.astype(np.int64))))
    valid = (cs[k:] - cs[:n]) == k
    if not canonical:
        return fwd, valid
    rev = np.zeros(n, np.int64)
    pw = 1
    for j in range(k):                      # rc code = sum (3-a[i+j]) * 4**j
        rev = rev + (3 - ai[j:j + n]) * pw
        pw *= 4
    return np.minimum(fwd, rev), valid


def period_spectrum(seq, k=21, D=20000, max_passes=4000):
    """EXACT forward k-mer match probability at every lag d in 1..D.

    Returns dict with:
      lags    : int array 1..D
      A       : float64, A[d-1] = matches at lag d / n_valid_pairs(d)
      counts  : raw match counts per lag (for reporting n)
      denom   : number of valid (i, i+d) position pairs per lag
      n_valid : number of valid windows
      saturated : True if max_passes was hit (spectrum then a LOWER BOUND)
    """
    codes, valid = seq_to_codes(seq, k=k, canonical=False)
    n = len(codes)
    if n <= D + 1:
        raise ValueError(f"region too short: n={n} windows, need > D={D}")
    pos = np.nonzero(valid)[0]
    n_valid = len(pos)
    c = codes[pos]
    order = np.argsort(c, kind="stable")
    cs, ps = c[order], pos[order]
    # counts per lag
    counts = np.zeros(D + 1, np.int64)
    saturated = False
    for t in range(1, max_passes + 1):
        if t >= len(ps):
            break
        same = cs[t:] == cs[:-t]
        if not same.any():
            break
        d = ps[t:] - ps[:-t]
        m = same & (d > 0) & (d <= D)
        if m.any():
            np.add.at(counts, d[m], 1)
        else:
            # positions ascend within each code group, so d is
            # non-decreasing in t for a fixed start index: once no
            # same-code pair is within D, none can be at larger t.
            break
        if t == max_passes:
            saturated = True
    # denominator: number of position pairs (i, i+d) both valid
    v = valid.astype(np.int64)
    fv = np.fft.rfft(v, n=1 << (int(np.ceil(np.log2(2 * n)))))
    ac = np.fft.irfft(fv * np.conj(fv))[:D + 1]
    denom = np.rint(ac).astype(np.int64)
    with np.errstate(invalid="ignore", divide="ignore"):
        A = np.where(denom[1:] > 0, counts[1:] / np.maximum(denom[1:], 1), np.nan)
    return dict(lags=np.arange(1, D + 1), A=A.astype(np.float64),
                counts=counts[1:], denom=denom[1:], n_valid=int(n_valid),
                n_windows=int(n), k=k, D=D, saturated=saturated)


def A_at_lags(seq, lags, k=21, codes=None, valid=None):
    """EXACT match probability at an arbitrary set of lags. O(n) per lag.

    Returns dict with lags, A, counts, denom, n_valid. Same estimator as
    period_spectrum (a probability over valid position pairs), so values
    are directly comparable between the two and across region lengths.
    Pass precomputed codes/valid to amortise encoding over many calls.
    """
    if codes is None or valid is None:
        codes, valid = seq_to_codes(seq, k=k, canonical=False)
    n = len(codes)
    lags = np.asarray(lags, dtype=np.int64)
    A = np.full(len(lags), np.nan)
    counts = np.zeros(len(lags), np.int64)
    denom = np.zeros(len(lags), np.int64)
    for i, d in enumerate(lags):
        if d <= 0 or d >= n:
            continue
        m = valid[:-d] & valid[d:]
        den = int(m.sum())
        denom[i] = den
        if den == 0:
            continue
        counts[i] = int(np.count_nonzero((codes[:-d] == codes[d:]) & m))
        A[i] = counts[i] / den
    return dict(lags=lags, A=A, counts=counts, denom=denom,
                n_valid=int(valid.sum()), n_windows=int(n), k=int(k))


def extract(fasta, region):
    """samtools faidx (1-based inclusive). Returns UPPERCASE seq, N kept."""
    p = subprocess.run(["samtools", "faidx", fasta, region],
                       capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"faidx failed {region}: {p.stderr.strip()[:200]}")
    return "".join(l.strip() for l in p.stdout.split("\n")
                   if not l.startswith(">")).upper()


def n_fraction(seq):
    if not seq:
        return 1.0
    a = np.frombuffer(seq.translate(_MAP).encode("latin-1"), dtype=np.uint8)
    return float((a >= 4).mean())
