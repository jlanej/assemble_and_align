"""Parse a PAF into the pre-registered per-haplotype placement outcome.

PAF columns (0-based index):
  0 qname 1 qlen 2 qstart 3 qend 4 strand 5 tname 6 tlen 7 tstart 8 tend
  9 nmatch 10 alnlen 11 mapq  then SAM-style tags.
qstart/qend and tstart/tend are 0-based half-open (PAF spec).
Tags used: tp:A: (P primary / S secondary / I inversion), s1:i: chaining score
of the best chain, s2:i: chaining score of the best SECONDARY chain, de:f:
gap-compressed per-base divergence, NM:i:.
"""
import gzip
from collections import defaultdict


def _tags(fields):
    d = {}
    for f in fields[12:]:
        p = f.split(":", 2)
        if len(p) == 3:
            d[p[0]] = p[2]
    return d


def parse_paf(path):
    """Yield dicts, one per PAF record."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            t = _tags(f)
            yield dict(qname=f[0], qlen=int(f[1]), qstart=int(f[2]), qend=int(f[3]),
                       strand=f[4], tname=f[5], tlen=int(f[6]), tstart=int(f[7]),
                       tend=int(f[8]), nmatch=int(f[9]), alnlen=int(f[10]),
                       mapq=int(f[11]), tp=t.get("tp", "P"),
                       s1=int(t["s1"]) if "s1" in t else None,
                       s2=int(t["s2"]) if "s2" in t else None,
                       de=float(t["de"]) if "de" in t else None)


AMBIG_RATIO = 0.50      # s2/s1 threshold, identical to Prototype 1's xr_hard rule
MIN_COV = 0.90          # primary-alignment query coverage
SPLIT_FRAC = 0.10       # fraction of aligned bases off the primary contig


def summarise_query(recs):
    """Collapse all PAF records for one query window into the outcome dict.

    Follows PREREGISTRATION.md §3. Primary alignment = the tp:A:P record with
    the largest number of matching bases (minimap2 can emit several primaries
    for one query when the query splits across targets).
    """
    out = dict(n_records=len(recs), placed=False, mapq=None, s1=None, s2=None,
               chain_ratio=None, cov_primary=0.0, de=None, tname=None,
               tstart=None, tend=None, strand=None, n_contigs=0,
               frac_offprimary=0.0, n_secondary=0, aln_bp=0,
               unplaced=True, mapq0=False, ambiguous=False, low_cov=False,
               split=False, hap_hard=True, reason="")
    if not recs:
        out["reason"] = "unplaced"
        return out
    qlen = recs[0]["qlen"]
    prim = [r for r in recs if r["tp"] == "P"]
    if not prim:
        prim = recs
    top = max(prim, key=lambda r: r["nmatch"])
    out["placed"] = True
    out["unplaced"] = False
    out["mapq"] = top["mapq"]
    out["s1"], out["s2"] = top["s1"], top["s2"]
    out["de"] = top["de"]
    out["tname"], out["tstart"], out["tend"] = top["tname"], top["tstart"], top["tend"]
    out["strand"] = top["strand"]
    out["n_secondary"] = sum(1 for r in recs if r["tp"] == "S")

    # coverage: union of query intervals from PRIMARY records on the top contig
    iv = sorted((r["qstart"], r["qend"]) for r in prim if r["tname"] == top["tname"])
    merged, cov = [], 0
    for s, e in iv:
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    cov = sum(e - s for s, e in merged)
    out["cov_primary"] = cov / qlen if qlen else 0.0

    bycontig = defaultdict(int)
    for r in prim:
        bycontig[r["tname"]] += r["nmatch"]
    out["n_contigs"] = len(bycontig)
    tot = sum(bycontig.values())
    out["aln_bp"] = tot
    out["frac_offprimary"] = (tot - bycontig[top["tname"]]) / tot if tot else 0.0

    if out["s1"]:
        out["chain_ratio"] = (out["s2"] or 0) / out["s1"]

    out["mapq0"] = out["mapq"] == 0
    out["ambiguous"] = out["chain_ratio"] is not None and out["chain_ratio"] >= AMBIG_RATIO
    out["low_cov"] = out["cov_primary"] < MIN_COV
    out["split"] = out["n_contigs"] > 1 and out["frac_offprimary"] >= SPLIT_FRAC
    flags = [k for k in ("unplaced", "mapq0", "ambiguous", "low_cov", "split") if out[k]]
    out["hap_hard"] = bool(flags)
    out["reason"] = ",".join(flags)
    return out


def load_outcomes(path):
    """PAF path -> {qname: outcome dict}."""
    by_q = defaultdict(list)
    for r in parse_paf(path):
        by_q[r["qname"]].append(r)
    return {q: summarise_query(v) for q, v in by_q.items()}
