#!/usr/bin/env python
"""FIGURE 1 — the span-vs-assign phase diagram."""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import resolvability_engine as E
from platforms_calibrated import platform_model_calibrated
from assign_model import assign_snr_fast
from span_fast import lam_span
from scipy import stats
from figstyle import apply_figure_style, panel_letter, META_GREY

COV = 40
PLAT = "ont_ul"
ANCHOR = 5000.0
LABEL = {"hard_curated": "curated hard", "easy_control": "easy control",
         "segdup_extreme": "segdup extreme", "vntr_extreme": "VNTR extreme"}
COL = {"hard_curated": "#C44E52", "easy_control": "#4C72B0",
       "segdup_extreme": "#8172B2", "vntr_extreme": "#DD8452"}
NAMED = ["SMN1", "SMN2", "NCF1", "PMS2", "STRC", "CYP2D6", "IKBKG", "OPN1LW",
         "CFTR", "BRCA2", "HBA1", "RHD"]


def field(rl, R, P, coverage=COV, anchor=ANCHOR):
    """P(resolve) on a (repeat length, paralog identity) grid."""
    RR, PP = np.meshgrid(R, P)
    lam = lam_span(rl, coverage, RR.ravel(), np.full(RR.size, anchor))
    pa = assign_snr_fast(PP.ravel(), rl, rl.accuracy, d_min=E.D_MIN)
    p = stats.poisson.sf(E.K_MIN - 1, np.maximum(lam * pa, 1e-12))
    return p.reshape(RR.shape)


def main():
    apply_figure_style()
    G = pd.read_parquet("out/gene_risk_full.parquet")
    pan = G[G.panel_class.notna()].copy()
    rl = platform_model_calibrated(PLAT)

    R = np.logspace(2, 6.3, 320)
    P = 1 - np.logspace(-5.2, -0.7, 300)
    Z = field(rl, R, P)

    fig = plt.figure(figsize=(7.2, 8.1))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.75, 1.0, 0.95], width_ratios=[1, 1],
                          hspace=0.52, wspace=0.30)
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])
    axD = fig.add_subplot(gs[2, :])

    # ---- Panel A: the phase field -------------------------------------------
    div = 1 - P
    pm = axA.pcolormesh(R, div, Z, cmap="viridis", vmin=0, vmax=1,
                        shading="auto", rasterized=True)
    cs = axA.contour(R, div, Z, levels=[0.05, 0.5, 0.95], colors="white",
                     linewidths=[0.7, 1.4, 0.7], linestyles=["dotted", "solid", "dotted"])
    axA.clabel(cs, fmt={0.05: "0.05", 0.5: "0.50", 0.95: "0.95"}, fontsize=6,
               inline=True)
    axA.set_xscale("log"); axA.set_yscale("log")
    axA.invert_yaxis()
    axA.set_xlabel("Length of ambiguous element (bp)")
    axA.set_ylabel("Divergence from nearest\nparalogous copy (1 − identity)")
    axA.set_title("Modelled resolvability of a locus at 40× ONT-UL, and where the "
                  "79-gene panel sits", loc="left")

    # plot the real loci in this space
    Ld = pan[[f"sd_len", "st_len", "mf_len"]].values
    Id = pan[[f"sd_id", "st_id", "mf_id"]].values
    lim = pan[f"limiting__{PLAT}_{COV}x"].values
    bi = {"segdup": 0, "tandem": 1, "markerfree": 2}
    xi = np.array([Ld[i, bi[l]] for i, l in enumerate(lim)], float)
    yi = np.array([Id[i, bi[l]] for i, l in enumerate(lim)], float)
    dv_raw = 1 - yi
    FLOOR = 1e-5
    clipped = np.isfinite(dv_raw) & (dv_raw < FLOOR)      # at/below the axis floor
    dv = np.clip(dv_raw, FLOOR, None)
    ok = np.isfinite(xi) & np.isfinite(dv) & (xi > 0)
    for cls in ["easy_control", "hard_curated", "vntr_extreme", "segdup_extreme"]:
        m = ok & (pan.panel_class.values == cls) & ~clipped
        axA.scatter(xi[m], dv[m], s=26, facecolor=COL[cls], edgecolor="white",
                    linewidth=0.6, label=f"{LABEL[cls]} (n={int(m.sum())})", zorder=4)
    # loci whose measured divergence is below the plotted floor are drawn open at the
    # floor rather than silently stacked on the top row as if they had that value
    for cls in ["easy_control", "hard_curated", "vntr_extreme", "segdup_extreme"]:
        m = ok & (pan.panel_class.values == cls) & clipped
        if m.any():
            axA.scatter(xi[m], dv[m], s=26, facecolor="none", edgecolor=COL[cls],
                        linewidth=0.9, marker="v", zorder=4)
    if clipped.any():
        axA.scatter([], [], s=26, facecolor="none", edgecolor=META_GREY, marker="v",
                    linewidth=0.9,
                    label=f"divergence < 10$^{{-5}}$ (n={int((ok & clipped).sum())})")
    leg = axA.legend(loc="lower left", frameon=False, fontsize=6, handletextpad=0.3,
                     borderpad=0.2, labelspacing=0.25)
    axA.set_xlim(R[0], R[-1]); axA.set_ylim(div.max(), div.min())

    # name the extremes with leader lines, keeping clear of the legend and colorbar
    lab = pan.gene.isin(NAMED).values & ok
    from adjust_leaders import place_labels
    place_labels(axA, xi[lab], dv[lab], pan.gene.values[lab], logx=True, logy=True,
                 avoid=[leg])

    # ---- Panel B: P(span) saturates ----------------------------------------
    Rs = np.logspace(2, 6.3, 400)
    for name, ls in [("hifi_revio", "--"), ("ont_r1041_std", ":"), ("ont_ul", "-")]:
        m = platform_model_calibrated(name)
        lam = lam_span(m, COV, Rs, np.full(Rs.size, ANCHOR))
        axB.plot(Rs, stats.poisson.sf(E.K_MIN - 1, np.maximum(lam, 1e-12)),
                 ls=ls, color="#333333", lw=1.3,
                 label=f"{name.replace('_',' ')}")
    axB.set_xscale("log"); axB.set_xlabel("Element length (bp)")
    axB.set_ylabel("P(span) at 40×")
    axB.set_title("Spanning term", loc="left")
    axB.legend(frameon=False, fontsize=6, loc="lower left", handlelength=1.6)
    axB.set_ylim(-0.04, 1.04)

    # ---- Panel C: P(assign) is platform-accuracy limited -------------------
    dvs = np.logspace(-5.2, -1.5, 400)
    for name, ls in [("hifi_revio", "--"), ("ont_r1041_std", ":"), ("ont_ul", "-")]:
        m = platform_model_calibrated(name)
        axC.plot(dvs, assign_snr_fast(1 - dvs, m, m.accuracy, d_min=E.D_MIN),
                 ls=ls, color="#333333", lw=1.3)
    axC.set_xscale("log"); axC.set_xlabel("Divergence (1 − identity)")
    axC.set_ylabel("P(assign)")
    axC.set_title("Assignment term", loc="left")
    axC.set_ylim(-0.04, 1.04)
    axC.axvline(1 - 0.998681, color=COL["hard_curated"], lw=0.9, ls="-.")
    axC.annotate("SMN1/SMN2", xy=(1 - 0.998681, 0.42), xytext=(3e-3, 0.30),
                 fontsize=6, color=COL["hard_curated"],
                 arrowprops=dict(arrowstyle="-", lw=0.6, color=COL["hard_curated"]))

    # ---- Panel D: which ROUTE carries each locus, across designs -----------
    # A perfect-term ablation is degenerate under the corrected model (making either
    # term perfect drives P(resolve) to 1, because the two routes are alternatives).
    # The informative decomposition is how many loci each route can carry.
    rt = pd.read_csv("out/route_decomposition.csv").set_index("design")
    keep = ["illumina_2x150_30x", "hifi_revio_20x", "hifi_revio_30x",
            "ont_r1041_std_30x", "ont_ul_30x", "ont_ul_40x", "ont_ul_60x",
            "ont_ul_best_40x"]
    rt = rt.loc[keep]
    xs = np.arange(len(keep))
    axD.plot(xs, rt.n_span_insufficient, "-o", ms=5.5, color="#333333", lw=1.4,
             label="reads cannot span the element")
    axD.plot(xs, np.maximum(rt.n_assign_rescued, 0.5), "--s", ms=5.0,
             color="#55A868", lw=1.4,
             label="of those, rescued by marker-based assignment")
    axD.plot(xs, np.maximum(rt.n_hard_p50, 0.5), ":^", ms=5.0,
             color=COL["hard_curated"], lw=1.4,
             label="residual: P(resolve) < 0.5 (neither route works)")
    axD.set_yscale("log"); axD.set_ylim(0.4, 40_000)
    axD.set_yticks([1, 10, 100, 1000, 10000])
    axD.set_yticklabels(["1", "10", "100", "1k", "10k"])
    axD.set_xticks(xs)
    axD.set_xticklabels([d.replace("_30x", " 30×").replace("_20x", " 20×")
                         .replace("_40x", " 40×").replace("_60x", " 60×")
                         .replace("illumina_2x150", "Illumina 2×150")
                         .replace("hifi_revio", "HiFi").replace("ont_ul_best", "ONT-UL best")
                         .replace("ont_ul", "ONT-UL").replace("ont_r1041_std", "ONT R10.4.1")
                         for d in keep], rotation=22, ha="right", fontsize=6)
    axD.set_ylabel("Genes (of 19,369)")
    axD.set_title("Read length, not assignment, is what removes loci from the "
                  "at-risk set", loc="left", pad=16)
    axD.legend(frameon=False, fontsize=6, loc="lower left", numpoints=1,
               handlelength=2.0)
    j = keep.index("ont_ul_40x")
    axD.annotate(f"at 40× ONT-UL only {int(rt.n_span_insufficient.iloc[j])} loci still\n"
                 f"need assignment, and {int(rt.n_hard_p50.iloc[j])} resist both routes",
                 xy=(xs[j], rt.n_span_insufficient.iloc[j]), xytext=(-30, 30),
                 textcoords="offset points", fontsize=6, color="#333333", ha="right",
                 arrowprops=dict(arrowstyle="-", lw=0.6, color="#333333"))
    axD.set_xlim(-0.5, len(keep) - 0.5)
    axD.annotate("lower = better", xy=(-0.4, 14000), fontsize=6, ha="left",
                 color=META_GREY)

    cb = fig.colorbar(pm, ax=axA, pad=0.012, fraction=0.036)
    cb.set_label("P(resolve) — modelled", fontsize=7)
    for ax, L in [(axA, "a"), (axB, "b"), (axC, "c"), (axD, "d")]:
        panel_letter(ax, L)
    fig.savefig("out/fig1_phase_diagram.png", dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    main()
