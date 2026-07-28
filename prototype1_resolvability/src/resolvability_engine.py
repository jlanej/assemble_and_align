#!/usr/bin/env python
"""
STEP B — per-locus resolvability under a matrix of sequencing designs.

Builds on resolvability.py (ReadLengthModel / p_span / p_assign / PLATFORMS) and adds:

1. AN EXPLICIT CHOICE OF THE AMBIGUOUS ELEMENT PER LOCUS.
   `repeat_len` in the analytic model is "the length of sequence a read must cross
   before it re-enters unique anchoring sequence". Two distinct structures can play
   that role, and they must not be conflated:
     - a segmental duplication: the ambiguous element is the duplicated BLOCK, and
       the identity that matters is fracMatch to the most similar partner arm;
     - a tandem-repeat array: the ambiguous element is the ARRAY, and the identity
       that matters is TRF perMatch between adjacent units.
   We evaluate BOTH branches independently and take the branch with the LOWER
   P(resolve) as the locus-level answer, recording which branch bound it
   (`limiting_element`). Taking the max of the two lengths and pairing it with the
   max of the two identities would be wrong: it can pair a segdup's 200 kb span with
   a VNTR's 0.99 unit identity, a structure that exists at neither locus.

2. K-MER-INFORMED ANCHOR LENGTH.
   The analytic model takes a fixed unique-anchor requirement A. In reality the anchor
   must contain enough UNIQUE sequence, so at a locus whose flanks are themselves
   repetitive the effective anchor requirement inflates. We set
        A_eff = A_base / max(uniq_frac_flank, floor)
   using the measured k=51 unique fraction of the window, capped, so a locus with 50%
   unique flanking sequence needs ~2x the nominal anchor.

3. A CALIBRATED PROBABILITY.
   The analytic P(resolve) is a mechanistic quantity, not a calibrated probability of
   the empirical event "this locus is hard". We map it to one by fitting a single
   monotone link (logistic in logit space, 2 parameters) from the mechanistic risk to
   the empirical label, with cross-validation, and report reliability / Brier / ECE.
   Two free parameters cannot manufacture discrimination — AUC is invariant to any
   monotone map — so the comparison against a full logistic regression on the raw
   features is a fair test of how much the mechanism actually explains.

Designs evaluated (platform, coverage): see DESIGNS. `hifi30_ul30` is a combined
design motivated by the observed asymmetry: HiFi supplies the per-base accuracy that
drives paralog ASSIGNMENT, ONT-UL supplies the length that drives SPANNING. It is
modelled as independent success of either arm at the term each arm is good at:
   P(span)  = 1 - (1-P_span[ul,30])  (1-P_span[hifi,30])      # either can span
   P(assign)= max over arms                                    # best assigner wins
which is optimistic-but-bounded and is labelled as such everywhere.
"""
import numpy as np
import pandas as pd
from scipy import stats
from resolvability import (ReadLengthModel, PLATFORMS, platform_model, p_span, p_assign)
from assign_model import assign_snr, assign_snr_fast, markerfree_identity
from span_fast import lam_span
# Read-length distributions re-derived from published (mean, read-N50) pairs; see
# platforms_calibrated.py for why the inherited (median, sigma) values are not used.
from platforms_calibrated import platform_model_calibrated

DESIGNS = [
    ("illumina_2x150", 30),
    ("hifi_revio",    20),
    ("hifi_revio",    30),
    ("ont_r1041_std", 30),
    ("ont_ul",        30),
    ("ont_ul",        40),
    ("ont_ul",        60),
    ("ont_ul_best",   40),
]
COMBINED = ("hifi30_ul30", ("hifi_revio", 30), ("ont_ul", 30))

ANCHOR_BASE = 5_000
ANCHOR_MAX_INFLATE = 6.0
K_MIN = 3          # spanning reads needed for a confident traversal
D_MIN = 2          # informative differences needed to assign a read to a copy


def effective_anchor(uniq_frac, base=ANCHOR_BASE, max_inflate=ANCHOR_MAX_INFLATE):
    """Anchor requirement inflated by the non-uniqueness of the flanking sequence."""
    u = np.asarray(uniq_frac, dtype=float)
    u = np.where(np.isfinite(u), u, 1.0)
    infl = np.clip(1.0 / np.clip(u, 1.0 / max_inflate, 1.0), 1.0, max_inflate)
    return base * infl


def build_locus_terms(df):
    """Derive the two candidate ambiguous elements per locus from annotation.

    Segdup branch:
      len = par_maxrec_len (longest overlapping segdup record on the GRCh38 side)
            falling back to segdup_max_len; this is the block a read must cross.
      id  = par_max_identity (identity to the most similar partner arm)
      cn  = par_cn_estimate  (1 + distinct partner loci)
    Tandem branch:
      len = str_top_len (longest overlapping TRF array); arrays < 300 bp are treated
            as non-limiting for long reads and get len = 0.
      id  = str_top_perMatch / 100 (TRF adjacent-unit match percentage)
      cn  = str_top_copyNum  (unit copy number, capped for numerical sanity)
    """
    out = pd.DataFrame(index=df.index)
    sd_len = df.get("par_maxrec_len", pd.Series(0.0, index=df.index)).fillna(0.0)
    sd_len = np.where(sd_len > 0, sd_len,
                      df.get("segdup_max_len", pd.Series(0.0, index=df.index)).fillna(0.0))
    out["sd_len"] = sd_len
    out["sd_id"] = df.get("par_max_identity", pd.Series(np.nan, index=df.index))
    out["sd_cn"] = df.get("par_cn_estimate", pd.Series(1, index=df.index)).fillna(1).clip(lower=1)
    out.loc[out.sd_len <= 0, ["sd_id"]] = np.nan
    out.loc[out.sd_len <= 0, ["sd_cn"]] = 1.0

    st_len = df.get("str_top_len", pd.Series(0.0, index=df.index)).fillna(0.0)
    st_len = np.where(st_len >= 300, st_len, 0.0)
    out["st_len"] = st_len
    out["st_id"] = df.get("str_top_perMatch", pd.Series(np.nan, index=df.index)) / 100.0
    out["st_cn"] = df.get("str_top_copyNum", pd.Series(1, index=df.index)).fillna(1).clip(1, 50)
    out.loc[out.st_len <= 0, ["st_id"]] = np.nan
    out.loc[out.st_len <= 0, ["st_cn"]] = 1.0

    # Marker-free branch: length and identity both MEASURED from the k=51 genome-wide
    # multiplicity index rather than taken from an annotation interval.
    mf_len = df.get("kmer51_longest_nonuniq_run",
                    pd.Series(0.0, index=df.index)).fillna(0.0)
    mf_len = np.where(mf_len >= 300, mf_len, 0.0)
    out["mf_len"] = mf_len
    uq = df.get("kmer51_uniq_frac", pd.Series(np.nan, index=df.index))
    out["mf_id"] = markerfree_identity(uq.values, k=51)
    # competing copies implied by the measured multiplicity of the window
    out["mf_cn"] = df.get("kmer51_mult_median",
                          pd.Series(1.0, index=df.index)).fillna(1.0).clip(1, 50)
    out.loc[out.mf_len <= 0, ["mf_id"]] = np.nan
    out.loc[out.mf_len <= 0, ["mf_cn"]] = 1.0
    return out


def _branch(rl, cov, length, ident, cn, anchor, accuracy):
    """One ambiguous-element branch.

    Two DIFFERENT kinds of read resolve an ambiguous element, and they need different
    things:

    (i)  A read that SPANS the element from unique anchor to unique anchor resolves it
         outright. It does not need any marker-based assignment: its two ends pin it
         to one genomic location, and it reads through the element reporting its true
         length and content. This is why a 400 bp tandem array whose units are 100%
         identical is trivial for a long read even though no marker inside it can
         distinguish one unit from another.

    (ii) A read that lies INSIDE the element, or crosses only one boundary, cannot be
         placed by its anchors and must be assigned by the markers it carries — which
         requires enough true divergence from the competing copy AND enough per-base
         accuracy to call those markers correctly.

    The element is resolved if EITHER route succeeds:
        P(resolve) = 1 - [1 - P(span route)] * [1 - P(tile route)]

        P(span route) = P(Poisson(lam_span) >= K_MIN)

        P(tile route) = P(assign) ** n_steps,
            n_steps = max(1, element_length / E[read length])

    The tiling exponent is the essential part. Assigning ONE internal read to the
    correct copy does not resolve a 200 kb duplication: the assembler must walk the
    whole element, and a single window where a read is placed on the wrong copy breaks
    the walk. The element decomposes into roughly n_steps read-length windows, each of
    which is traversed correctly with probability P(assign) — the read-level
    assignability IS the window-level success probability, because the assembler must
    place every read it uses, not merely find three placeable ones. Adding coverage
    does NOT rescue this: a locus where 23% of reads are misassignable does not become
    resolvable by sequencing more reads that are misassignable at the same rate. This
    is the formal reason the model predicts that coverage buys little at paralogous
    loci while read length buys a lot, and it is what distinguishes a 400 bp
    perfectly-identical tandem array (n_steps = 1, and simply spannable) from a 200 kb
    duplication at 99.87% identity (n_steps ~ 7 windows that must all succeed).

    Two earlier formulations were wrong in opposite directions and are recorded here
    because the difference is instructive. Requiring reads to be BOTH spanning AND
    assignable makes short perfectly-repetitive arrays look maximally hard when one
    read crosses them end to end. Adding the spanning and assignable-internal RATES
    before the Poisson tail makes everything look resolvable, because at 40x the
    internal-read rate clears K_MIN = 3 even when P(assign) is ~1e-3.
    """
    n = len(length)
    L = np.asarray(length, float)
    lam_sp = np.zeros(n); pa = np.ones(n)
    nz = L > 0
    if nz.any():
        lam_sp[nz] = lam_span(rl, cov, L[nz], np.asarray(anchor)[nz])
    lam_sp[~nz] = np.inf                   # no ambiguous element: nothing to span
    hi = nz & np.isfinite(ident)
    if hi.any():
        pa[hi] = assign_snr_fast(np.asarray(ident)[hi], rl, accuracy, d_min=D_MIN)
        # a read must be distinguished from EVERY other competing copy
        pa[hi] = pa[hi] ** np.clip(np.asarray(cn)[hi] - 1.0, 0.0, None)
    # reads overlapping the element at all, at this coverage: (L + E[read]) / E[read]
    # start positions per element, times coverage/E[read] density
    sf = lambda r: stats.poisson.sf(K_MIN - 1, np.maximum(r, 1e-12))
    ps = np.where(np.isfinite(lam_sp), sf(np.where(np.isfinite(lam_sp), lam_sp, 0.0)),
                  1.0)
    # tile route: n_steps read-length windows, each needing K_MIN assignable reads
    n_steps = np.where(nz, np.maximum(1.0, L / rl.mean_length), 1.0)
    p_tile = np.where(nz, np.clip(pa, 0.0, 1.0) ** n_steps, 0.0)
    p_res = np.where(np.isfinite(lam_sp), 1.0 - (1.0 - ps) * (1.0 - p_tile), 1.0)
    return ps, pa, np.where(np.isfinite(lam_sp), lam_sp, np.nan), p_res


BRANCHES = ["segdup", "tandem", "markerfree"]


def evaluate_design(terms, anchor, platform, coverage):
    """Evaluate all three ambiguous-element branches and return the LIMITING one.

    The three branches are alternative descriptions of what makes the locus
    ambiguous, each with its own (length, identity, copy number) triple measured from
    a different source. They are NOT combined multiplicatively — that would treat one
    physical ambiguity described three ways as three independent hazards. We take the
    branch with the lowest P(resolve) as the locus answer and record which one it was.
    """
    rl = platform_model_calibrated(platform)
    acc = rl.accuracy
    res = {}
    for name, (Lc, Ic, Cc) in {
            "segdup":     ("sd_len", "sd_id", "sd_cn"),
            "tandem":     ("st_len", "st_id", "st_cn"),
            "markerfree": ("mf_len", "mf_id", "mf_cn")}.items():
        res[name] = _branch(rl, coverage, terms[Lc].values, terms[Ic].values,
                            terms[Cc].values, anchor, acc)
    pr = np.vstack([res[b][3] for b in BRANCHES])
    which = np.argmin(pr, axis=0)
    rows = np.arange(pr.shape[1])
    pick = lambda j: np.vstack([res[b][j] for b in BRANCHES])[which, rows]
    return pd.DataFrame({
        "p_span": pick(0),
        "p_assign": pick(1),
        "expected_spanning_reads": pick(2),
        "p_resolve": pr.min(axis=0),
        "limiting_element": np.array(BRANCHES)[which],
    }, index=terms.index)


def evaluate_combined(terms, anchor, armA, armB):
    """A design that pools two libraries, e.g. HiFi 30x + ONT-UL 30x.

    Pooling is done at the level of READ RATES, not of probabilities, which is the
    only way to guarantee the pooled design is at least as good as either component:

      span route: reads from both libraries can span, and Poisson rates ADD, so
          lam_span = lam_span(A) + lam_span(B)
      tile route: each library tiles the element in its own read-length units, and
          the assembler may use whichever library tiles it better, so
          P(tile) = max over arms of P(assign|arm) ** n_steps(arm)
          — a max, because the two arms are alternative ways to traverse the same
          element, not independent trials; taking 1-(1-a)(1-b) here would credit the
          pooled design with a traversal neither library can actually complete.
      combine: P(resolve) = 1 - (1 - P(span)) * (1 - P(tile)), as for a single arm.

    HiFi supplies the per-base accuracy that drives assignment, ONT-UL the length that
    drives spanning, so the pooled design is where each arm contributes the term it is
    good at. The `max` on the tile route makes this a conservative pooling: it does not
    assume the two libraries' markers can be jointly phased.
    """
    (pA, cA), (pB, cB) = armA, armB
    rlA, rlB = platform_model_calibrated(pA), platform_model_calibrated(pB)
    prs = {}
    for name, (Lc, Ic, Cc) in {"segdup": ("sd_len", "sd_id", "sd_cn"),
                               "tandem": ("st_len", "st_id", "st_cn"),
                               "markerfree": ("mf_len", "mf_id", "mf_cn")}.items():
        L = terms[Lc].values.astype(float)
        I = terms[Ic].values; CN = terms[Cc].values
        n = len(L); nz = L > 0
        lam = np.zeros(n)          # spanning rates add across libraries
        pt = np.zeros(n)           # best tile-route probability over the two arms
        pa_best = np.zeros(n)      # per-read assignability of the better arm
        for rl, cov in ((rlA, cA), (rlB, cB)):
            if nz.any():
                lam[nz] += lam_span(rl, cov, L[nz], np.asarray(anchor)[nz])
            pa = np.ones(n)
            hi = nz & np.isfinite(I)
            if hi.any():
                pa[hi] = assign_snr_fast(I[hi], rl, rl.accuracy, d_min=D_MIN)
                pa[hi] = pa[hi] ** np.clip(CN[hi] - 1.0, 0.0, None)
            nst = np.where(nz, np.maximum(1.0, L / rl.mean_length), 1.0)
            pt = np.maximum(pt, np.where(nz, np.clip(pa, 0.0, 1.0) ** nst, 0.0))
            pa_best = np.maximum(pa_best, pa)
        pa_best = np.where(nz, pa_best, 1.0)
        ps = np.where(nz, stats.poisson.sf(K_MIN - 1, np.maximum(lam, 1e-12)), 1.0)
        prs[name] = (ps, pa_best, np.where(nz, lam, np.nan),
                     np.where(nz, 1.0 - (1.0 - ps) * (1.0 - pt), 1.0))
    pr = np.vstack([prs[b][3] for b in BRANCHES])
    w = np.argmin(pr, axis=0); rows = np.arange(pr.shape[1])
    pick = lambda j: np.vstack([prs[b][j] for b in BRANCHES])[w, rows]
    return pd.DataFrame({"p_span": pick(0), "p_assign": pick(1),
                         "expected_spanning_reads": pick(2),
                         "p_resolve": pr.min(axis=0),
                         "limiting_element": np.array(BRANCHES)[w]},
                        index=terms.index)


def dominant_term(p_span_v, p_assign_v):
    """Which factor loses more probability mass — span or assign."""
    a = 1.0 - np.asarray(p_span_v)
    b = 1.0 - np.asarray(p_assign_v)
    out = np.where(a > b, "span", "assign")
    out[(a < 1e-9) & (b < 1e-9)] = "none"
    return out


def run_matrix(df, uniq_col="kmer51_uniq_frac"):
    terms = build_locus_terms(df)
    anchor = effective_anchor(df[uniq_col].values if uniq_col in df else np.ones(len(df)))
    res = df[["gene"]].copy()
    res["anchor_eff"] = anchor
    for c in terms.columns:
        res[c] = terms[c].values
    store = {}
    for plat, cov in DESIGNS:
        tag = f"{plat}_{cov}x"
        r = evaluate_design(terms, anchor, plat, cov)
        store[tag] = r
        res[f"p_resolve__{tag}"] = r.p_resolve.values
        res[f"p_span__{tag}"] = r.p_span.values
        res[f"p_assign__{tag}"] = r.p_assign.values
        res[f"limiting__{tag}"] = r.limiting_element.values
        res[f"dominant__{tag}"] = dominant_term(r.p_span.values, r.p_assign.values)
        print(f"  {tag}: mean P(resolve)={r.p_resolve.mean():.4f} "
              f"frac<0.5={(r.p_resolve < 0.5).mean():.4f}", flush=True)
    name, armA, armB = COMBINED
    r = evaluate_combined(terms, anchor, armA, armB)
    res[f"p_resolve__{name}"] = r.p_resolve.values
    res[f"p_span__{name}"] = r.p_span.values
    res[f"p_assign__{name}"] = r.p_assign.values
    res[f"limiting__{name}"] = r.limiting_element.values
    res[f"dominant__{name}"] = dominant_term(r.p_span.values, r.p_assign.values)
    # A pooled dataset cannot be worse than either component library: verify.
    for arm in (f"{armA[0]}_{armA[1]}x", f"{armB[0]}_{armB[1]}x"):
        d = res[f"p_resolve__{name}"] - store[arm].p_resolve.values
        assert d.min() > -1e-9, (f"combined design worse than component {arm} "
                                 f"at {int((d < -1e-9).sum())} loci (min {d.min():.3g})")
    print(f"  {name} (pooled HiFi+UL): mean P(resolve)="
          f"{res[f'p_resolve__{name}'].mean():.4f}", flush=True)
    return res


DESIGN_TAGS = [f"{p}_{c}x" for p, c in DESIGNS] + [COMBINED[0]]

if __name__ == "__main__":
    print(DESIGN_TAGS)
