"""Apply the pre-registered trichotomy (TRICHOTOMY_SPEC.md) to per-window evidence.

All thresholds are DESCRIPTIVE (chosen a priori from the meaning of the quantity) and are
declared here as module constants so a reader can see every cut in one place.
"""
import numpy as np
import pandas as pd

WIN = 10_000

# ---- pre-registered cuts (DESCRIPTIVE; see TRICHOTOMY_SPEC.md) ----
COV_CONFIDENT   = 0.90   # C1
COV_FAILED      = 0.10   # F1
S2S1_CONFIDENT  = 0.50   # C2  (2x score margin over best competitor)
STABLE_FRAC     = 0.90   # C4  modal placement present in >=90% of settings
CONTRADICT_MB   = 1_000_000   # F2  competing query loci separated by >1 Mb
CONTRADICT_FRAC = 0.20        # F2  each covering >=20% of the window
SHATTER_NBLK    = 5           # F3
SHATTER_MEDLEN  = 2_000       # F3
PRESENCE_DISAGREE = 0.25      # F4


def classify(ev):
    """ev: DataFrame indexed by wid with columns
       aligned_frac, s2s1_locus, colinear, stable_frac, contradictory,
       n_blocks, median_blocklen, presence_disagree_frac
    Returns Series of {'CONFIDENT','UNCLEAR','FAILED'} plus the reason columns.
    FAILED is evaluated first (precedence rule in the spec).
    """
    f1 = ev.aligned_frac < COV_FAILED
    f2 = ev.contradictory.fillna(False)
    f3 = (ev.n_blocks >= SHATTER_NBLK) & (ev.median_blocklen < SHATTER_MEDLEN)
    f4 = ev.presence_disagree_frac.fillna(0.0) >= PRESENCE_DISAGREE
    failed = f1 | f2 | f3 | f4

    c1 = ev.aligned_frac >= COV_CONFIDENT
    c2 = ev.s2s1_locus.fillna(0.0) <= S2S1_CONFIDENT
    c3 = ev.colinear.fillna(False)
    c4 = ev.stable_frac.fillna(0.0) >= STABLE_FRAC
    confident = c1 & c2 & c3 & c4 & ~failed

    cls = pd.Series('UNCLEAR', index=ev.index, dtype=object)
    cls[confident] = 'CONFIDENT'
    cls[failed] = 'FAILED'

    reasons = pd.DataFrame({
        'F1_no_placement': f1, 'F2_contradictory': f2, 'F3_shattered': f3,
        'F4_presence_unstable': f4,
        'C1_coverage': c1, 'C2_unambiguous': c2, 'C3_colinear': c3, 'C4_stable': c4,
    }, index=ev.index)
    return cls, reasons


def wilson(k, n, z=1.959963984540054):
    """Wilson score interval for a binomial proportion. Returns (lo, hi).
    NOT Clopper-Pearson - do not relabel."""
    k = np.asarray(k, dtype=float)
    n = np.asarray(n, dtype=float)
    with np.errstate(invalid='ignore', divide='ignore'):
        p = k / n
        d = 1 + z * z / n
        c = (p + z * z / (2 * n)) / d
        h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def cause_partition(cls, cac_cov, wm_cov, cov_thresh=0.10, in_scope=None):
    """Split FAILED/UNCLEAR windows by whether external arbiters placed the sequence.

    BIOLOGICAL_ABSENCE : neither cactus nor winnowmap covers it  -> sequence likely not there
    METHOD_FAILURE     : at least one external arbiter covers it -> someone else placed it
    AMBIGUOUS_CAUSE    : arbiter evidence unavailable/out of scope (never redistributed)
    """
    cac = cac_cov >= cov_thresh
    wm = wm_cov >= cov_thresh
    out = pd.Series('AMBIGUOUS_CAUSE', index=cls.index, dtype=object)
    known = pd.Series(True, index=cls.index) if in_scope is None else in_scope
    out[known & ~cac & ~wm] = 'BIOLOGICAL_ABSENCE'
    out[known & (cac | wm)] = 'METHOD_FAILURE'
    out[cls == 'CONFIDENT'] = 'N/A_confident'
    return out
