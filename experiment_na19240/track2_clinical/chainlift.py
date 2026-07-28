"""Explicit chain-file interval lifter.

Why not UCSC liftOver: liftOver reports success/failure as a binary and writes
unmapped reasons to a side file in a summarised form. This track needs the
FAILURE MODES counted and characterised (split across chains, split across
target chromosomes, partial coverage, strand inversion), because loci that fail
to lift are themselves a result and are expected to be enriched for hard cases.

Coordinate conventions (verified against the chain spec and asserted in tests):
  chain header: chain score tName tSize tStrand tStart tEnd qName qSize qStrand
                qStart qEnd id
  tStart/tEnd/qStart/qEnd are 0-based half-open.
  Block lines: size [dt dq]; the final block line has only `size`.
  tStrand is always '+' in UCSC over.chain files; qStrand may be '-', in which
  case qStart/qEnd and all q block coordinates are on the REVERSE strand
  (i.e. measured from the end of the q sequence).
"""
import gzip
from collections import defaultdict


class Chain:
    __slots__ = ("score", "tName", "tSize", "tStart", "tEnd", "qName", "qSize",
                 "qStrand", "qStart", "qEnd", "cid", "blocks")

    def __init__(self, hdr):
        f = hdr.split()
        self.score = float(f[1])
        self.tName, self.tSize, self.tStart, self.tEnd = f[2], int(f[3]), int(f[5]), int(f[6])
        self.qName, self.qSize, self.qStrand = f[7], int(f[8]), f[9]
        self.qStart, self.qEnd, self.cid = int(f[10]), int(f[11]), f[12] if len(f) > 12 else "NA"
        self.blocks = []  # (tStart, tEnd, qStart) all 0-based, q in chain-strand space


def load_chains(path):
    """Return {tName: [Chain, ...]} sorted by descending score."""
    op = gzip.open if str(path).endswith(".gz") else open
    by_t = defaultdict(list)
    cur = None
    tp = qp = 0
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                cur = None
                continue
            if line.startswith("chain"):
                cur = Chain(line)
                by_t[cur.tName].append(cur)
                tp, qp = cur.tStart, cur.qStart
                continue
            if cur is None:
                continue
            f = line.split()
            size = int(f[0])
            cur.blocks.append((tp, tp + size, qp))
            if len(f) == 3:
                tp += size + int(f[1])
                qp += size + int(f[2])
            else:
                tp += size
                qp += size
    for v in by_t.values():
        v.sort(key=lambda c: -c.score)
    return dict(by_t)


def _q_to_fwd(c, qpos_chain, length):
    """Convert a chain-strand q coordinate span to forward-strand 0-based half-open."""
    if c.qStrand == "+":
        return qpos_chain, qpos_chain + length
    return c.qSize - (qpos_chain + length), c.qSize - qpos_chain


def lift_interval(chains_by_t, chrom, start, end, min_block=1):
    """Lift a 0-based half-open interval. Returns list of mapped segments.

    Each segment: dict(tchrom, tstart, tend, qchrom, qstart, qend, strand,
                       chain_id, chain_score, bp)
    bp = query bases covered by this segment (i.e. aligned bases, not span).
    """
    out = []
    for c in chains_by_t.get(chrom, ()):
        if c.tEnd <= start or c.tStart >= end:
            continue
        for (bt0, bt1, bq0) in c.blocks:
            o0, o1 = max(bt0, start), min(bt1, end)
            if o1 - o0 < min_block:
                continue
            qoff = o0 - bt0
            qs, qe = _q_to_fwd(c, bq0 + qoff, o1 - o0)
            out.append(dict(tchrom=chrom, tstart=o0, tend=o1, qchrom=c.qName,
                            qstart=qs, qend=qe, strand=c.qStrand,
                            chain_id=c.cid, chain_score=c.score, bp=o1 - o0))
    return out


def summarise_lift(segs, start, end, max_span_ratio=5.0):
    """Collapse segments into one target region + explicit failure-mode fields."""
    n = end - start
    res = dict(n_segments=len(segs), query_bp=n, mapped_bp=0, frac_mapped=0.0,
               n_target_chroms=0, n_chains=0, status="unmapped", qchrom=None,
               qstart=None, qend=None, strand=None, span_ratio=None,
               frac_mapped_primary=0.0, secondary_chroms="", n_blocks_primary=0,
               top_chain_id=None, top_chain_score=None)
    if not segs:
        return res
    res["mapped_bp"] = sum(s["bp"] for s in segs)
    res["frac_mapped"] = res["mapped_bp"] / n
    bychrom = defaultdict(int)
    for s in segs:
        bychrom[s["qchrom"]] += s["bp"]
    res["n_target_chroms"] = len(bychrom)
    res["n_chains"] = len({(s["qchrom"], s["chain_id"]) for s in segs})
    prim = max(bychrom, key=lambda k: bychrom[k])
    res["secondary_chroms"] = ",".join(sorted(k for k in bychrom if k != prim))
    ps = [s for s in segs if s["qchrom"] == prim]
    # dominant chain within the primary chromosome
    bychain = defaultdict(int)
    for s in ps:
        bychain[s["chain_id"]] += s["bp"]
    topc = max(bychain, key=lambda k: bychain[k])
    ps = [s for s in ps if s["chain_id"] == topc]
    res["top_chain_id"] = topc
    res["top_chain_score"] = max(s["chain_score"] for s in ps)
    res["n_blocks_primary"] = len(ps)
    res["qchrom"] = prim
    res["qstart"] = min(s["qstart"] for s in ps)
    res["qend"] = max(s["qend"] for s in ps)
    res["strand"] = ps[0]["strand"]
    res["frac_mapped_primary"] = sum(s["bp"] for s in ps) / n
    res["span_ratio"] = (res["qend"] - res["qstart"]) / max(n, 1)

    if res["frac_mapped_primary"] < 0.50:
        res["status"] = "partial_low"
    elif res["span_ratio"] > max_span_ratio:
        res["status"] = "span_blowout"
    elif res["n_target_chroms"] > 1 and (bychrom[prim] / res["mapped_bp"]) < 0.90:
        res["status"] = "multi_chrom"
    elif res["frac_mapped_primary"] < 0.95:
        res["status"] = "partial"
    else:
        res["status"] = "ok"
    return res
