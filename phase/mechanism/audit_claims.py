"""Re-verify every numeric claim in the deliverables against the source tables.

Written after a reviewer found a hardcoded Rayleigh bound ("p<1e-300") that was
carried over from a superseded run and contradicted the companion table.  The
lesson generalises: any number typed into a note or document string, rather than
formatted from the table at write time, is unverified.  This script recomputes
each such claim from the CSVs on disk and reports agreement.
"""
import numpy as np, pandas as pd, re, sys

OUT = "out/"


def load():
    return dict(
        L=pd.read_csv(OUT + "increment_lattice.csv"),
        D=pd.read_csv(OUT + "detrended_msd.csv"),
        A=pd.read_csv(OUT + "accumulation.csv"),
        F=pd.read_csv(OUT + "family_rescue.csv"),
        S=pd.read_csv(OUT + "alias_scaled.csv"),
        M=pd.read_csv(OUT + "mechanism_tests.csv"),
        N=pd.read_csv(OUT + "novelty_assessment_phase.csv"),
        J=pd.read_csv(OUT + "jump_rate.csv"),
        V=pd.read_csv(OUT + "shift_structure.csv"),
    )


def check(label, claimed, actual, tol=5e-4):
    ok = (claimed is not None and actual is not None
          and abs(float(claimed) - float(actual)) <= tol)
    return dict(claim=label, claimed=claimed, actual=actual, ok=bool(ok))


def run():
    d = load()
    inf = d["L"][d["L"].informative == True]
    rows = []

    # M1 lattice claims
    rows.append(check("increments on monomer lattice (median)", 1.0, inf.mon_on.median()))
    rows.append(check("monomer-lattice matched null", 0.1859, inf.mon_null.median()))
    rows.append(check("increments on HOR-period lattice (median)", 0.5742, inf.P_on.median()))
    rows.append(check("n informative intervals", 8, len(inf), tol=0))
    rows.append(check("n non-zero increments tested", 388, inf.n_incr_nonzero.sum(), tol=0))
    rows.append(check("|R| median", 0.9975, inf.mon_R.median()))
    # the claim that replaced the bad one
    rows.append(check("Rayleigh p max (weakest)", 4.97e-07, inf.mon_ray.max(), tol=1e-9))
    rows.append(check("Rayleigh p min (strongest)", 4.64e-81, inf.mon_ray.min(), tol=1e-83))
    rows.append(dict(claim="all informative Rayleigh p < 0.05",
                     claimed=True, actual=bool((inf.mon_ray < 0.05).all()),
                     ok=bool((inf.mon_ray < 0.05).all())))

    # MSD claims
    hor = d["D"][d["D"].family == "hor"].iloc[0]
    rows.append(check("hor detrended alpha", 1.2124, hor.alpha))
    rows.append(check("hor alpha CI lo", 1.1127, hor.lo))
    rows.append(check("hor alpha CI hi", 1.2801, hor.hi))
    rows.append(check("hor n intervals", 11, hor.n, tol=0))
    rows.append(check("hor n CI excluding 2", 8, hor.excl2, tol=0))
    rows.append(check("hor n CI including 1", 2, hor.incl1, tol=0))
    hs = d["D"][d["D"].family == "hsat3"].iloc[0]
    rows.append(check("hsat3 detrended alpha", 1.7519, hs.alpha))
    rows.append(check("hsat3 alpha CI lo", 1.6269, hs.lo))
    rows.append(check("hsat3 alpha CI hi", 1.8730, hs.hi))
    nfam1 = int(((d["D"].lo <= 1) & (d["D"].hi >= 1)).sum())
    rows.append(check("n families whose CI contains alpha=1", 0, nfam1, tol=0))

    # rescue / alias claims
    fh = d["F"][d["F"].family == "hor"].iloc[0]
    rows.append(check("hor I at exact multiple", 0.264, fh.I_exact))
    rows.append(check("hor I after shift", 0.984, fh.I_best))
    rows.append(check("hor excess over null", 0.6875, fh.excess))
    sh = d["S"][d["S"].family == "hor"].iloc[0]
    rows.append(check("hor alias hit", 0.4582, sh.hit))
    rows.append(check("hor alias ratio", 11.32, sh.ratio, tol=5e-3))
    for f, v in [("hsat1A", 1.31), ("hsat3", 0.94), ("hsat1B", 20.00)]:
        r = d["S"][d["S"].family == f]
        rows.append(check(f"{f} alias ratio", v, r.ratio.iloc[0], tol=5e-3))

    # register change rate
    tot = int(d["J"].n_steps.sum()); big = int(d["J"].n_big_jumps.sum())
    p = big / tot
    rows.append(check("register change rate per unit", 0.05607, p))
    rows.append(check("n one-unit steps", 3585, tot, tol=0))

    # monomer pooled
    al = d["V"][d["V"].family.isin(["hor", "dhor", "mon"]) & d["V"].monomer.notna()]
    rows.append(check("pooled alpha-sat monomer", 170.68, al.monomer.mean(), tol=5e-3))
    rows.append(check("pooled monomer n intervals", 29, len(al), tol=0))

    df = pd.DataFrame(rows)
    return df


if __name__ == "__main__":
    df = run()
    bad = df[~df.ok]
    print(df.to_string(index=False))
    print(f"\n{len(df) - len(bad)}/{len(df)} claims verified")
    if len(bad):
        print("MISMATCHES:")
        print(bad.to_string(index=False))
        sys.exit(1)
