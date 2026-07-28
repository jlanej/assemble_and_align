#!/usr/bin/env python
"""FIGURE 3 — what sequencing design can and cannot buy, per locus class."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from figstyle import apply_figure_style, panel_letter, META_GREY

ORDER = ["illumina_2x150_30x", "hifi_revio_20x", "hifi_revio_30x",
         "ont_r1041_std_30x", "ont_ul_30x", "hifi30_ul30", "ont_ul_40x",
         "ont_ul_60x", "ont_ul_best_40x"]
NICE = {"illumina_2x150_30x": "Illumina\n2×150, 30×",
        "hifi_revio_20x": "HiFi\n20×", "hifi_revio_30x": "HiFi\n30×",
        "ont_r1041_std_30x": "ONT R10.4.1\n30×", "ont_ul_30x": "ONT-UL\n30×",
        "ont_ul_40x": "ONT-UL\n40×", "ont_ul_60x": "ONT-UL\n60×",
        "ont_ul_best_40x": "ONT-UL best\n40×",
        "hifi30_ul30": "HiFi 30× +\nONT-UL 30×"}
CLS = ["easy_control", "hard_curated", "vntr_extreme", "segdup_extreme"]
LAB = {"easy_control": "easy control", "hard_curated": "curated hard",
       "vntr_extreme": "VNTR extreme", "segdup_extreme": "segdup extreme"}
COL = {"easy_control": "#4C72B0", "hard_curated": "#C44E52",
       "vntr_extreme": "#DD8452", "segdup_extreme": "#8172B2"}


def main():
    apply_figure_style()
    G = pd.read_parquet("out/gene_risk_full.parquet")
    rt = pd.read_csv("out/route_decomposition.csv").set_index("design")
    sw = pd.read_csv("out/sweep_n50.csv")
    pan = G[G.panel_class.notna()]

    fig = plt.figure(figsize=(7.2, 7.4))
    gs = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.32,
                          height_ratios=[1.15, 1.0, 1.0])
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])
    axD = fig.add_subplot(gs[2, :])

    # ---- A: median P(resolve) per class across designs ----------------------
    xs = np.arange(len(ORDER))
    for cls in CLS:
        sub = pan[pan.panel_class == cls]
        med = [float(sub[f"p_resolve__{d}"].median()) for d in ORDER]
        q1 = [float(sub[f"p_resolve__{d}"].quantile(0.25)) for d in ORDER]
        q3 = [float(sub[f"p_resolve__{d}"].quantile(0.75)) for d in ORDER]
        axA.fill_between(xs, q1, q3, color=COL[cls], alpha=0.16, lw=0)
        axA.plot(xs, med, "-o", ms=4.5, color=COL[cls], lw=1.5,
                 label=f"{LAB[cls]} (n={len(sub)})")
    axA.set_xticks(xs); axA.set_xticklabels([NICE[d] for d in ORDER], fontsize=6)
    axA.set_ylabel("P(resolve)\nmedian and IQR")
    axA.set_title("Read LENGTH buys resolvability at hard loci; coverage on the same "
                  "library buys almost nothing", loc="left")
    axA.legend(frameon=False, fontsize=6, loc="center right", labelspacing=0.3,
               bbox_to_anchor=(1.0, 0.55))
    axA.set_ylim(-0.06, 1.26); axA.set_xlim(-0.35, len(ORDER) - 0.65)
    axA.annotate("higher = better", xy=(-0.25, -0.045), fontsize=6, ha="left",
                 color=META_GREY)
    # mark the two contrasts the argument rests on
    i30, i60 = ORDER.index("ont_ul_30x"), ORDER.index("ont_ul_60x")
    axA.annotate("", xy=(i60, 1.12), xytext=(i30, 1.12),
                 arrowprops=dict(arrowstyle="<->", lw=0.8, color=META_GREY))
    axA.annotate(f"2× coverage: {int(rt.loc['ont_ul_30x'].n_hard_p50)} → "
                 f"{int(rt.loc['ont_ul_60x'].n_hard_p50)} hard genes",
                 xy=((i30 + i60) / 2, 1.14), fontsize=5.8, ha="center", va="bottom",
                 color=META_GREY)
    ih, iu = ORDER.index("hifi_revio_30x"), ORDER.index("ont_ul_30x")
    axA.annotate("", xy=(iu, 0.30), xytext=(ih, 0.30),
                 arrowprops=dict(arrowstyle="<->", lw=0.8, color="#333333"))
    axA.annotate(f"5× longer reads: {int(rt.loc['hifi_revio_30x'].n_hard_p50)} → "
                 f"{int(rt.loc['ont_ul_30x'].n_hard_p50)} hard genes",
                 xy=((ih + iu) / 2, 0.33), fontsize=5.8, ha="center", va="bottom",
                 color="#333333")

    # ---- B: genome-wide hard-gene count per design -------------------------
    n_hard = [int((G[f"p_resolve__{d}"] < 0.5).sum()) for d in ORDER]
    axB.plot(xs, np.maximum(n_hard, 0.5), "o", ms=5.5, color="#333333")
    axB.vlines(xs, 0.5, np.maximum(n_hard, 0.5), color=META_GREY, lw=0.8)
    axB.set_yscale("log"); axB.set_ylim(0.4, 5000)
    axB.set_yticks([1, 10, 100, 1000])
    axB.set_yticklabels(["1", "10", "100", "1k"])
    axB.set_yticks([], minor=True)
    axB.set_xticks(xs)
    axB.set_xticklabels([NICE[d].replace("\n", " ") for d in ORDER], rotation=38,
                        ha="right", fontsize=5.6)
    axB.set_ylabel("Genes with P(resolve) < 0.5\n(of 19,369)")
    axB.set_title("Genome-wide residual", loc="left")
    for i, v in zip(xs, n_hard):
        axB.annotate(f"{v:,}" if v else "0", xy=(i, max(v, 0.5)), xytext=(0, 5),
                     textcoords="offset points", ha="center", fontsize=5.6)
    axB.annotate("lower = better", xy=(len(ORDER) - 0.6, 2200), fontsize=6,
                 ha="right", color=META_GREY)

    # ---- C: read-N50 sweep -------------------------------------------------
    axC.plot(sw.n50_kb, np.maximum(sw.n_lt50, 0.5), "-o", ms=4.5, color="#333333",
             label="P(resolve) < 0.5")
    axC.plot(sw.n50_kb, np.maximum(sw.n_lt90, 0.5), "--s", ms=4.0, color=META_GREY,
             label="P(resolve) < 0.9")
    axC.set_xscale("log"); axC.set_yscale("log")
    axC.set_xticks([20, 50, 100, 200, 500])
    axC.set_xticklabels(["20k", "50k", "100k", "200k", "500k"])
    axC.set_xticks([], minor=True)
    axC.set_yticks([], minor=True)
    axC.set_ylim(0.4, 3000); axC.set_yticks([1, 10, 100, 1000])
    axC.set_yticklabels(["1", "10", "100", "1k"])
    axC.set_xlabel("Read N50 (bp), mean held at 0.3 × N50, 40×")
    axC.set_ylabel("Genes below threshold")
    axC.set_title("Length sweep at fixed coverage", loc="left")
    axC.legend(frameon=False, fontsize=6, loc="upper right")

    # ---- D: per-class regime composition -----------------------------------
    from sensitivity import route_decomposition
    import resolvability_engine as E
    terms = E.build_locus_terms(G)
    anchor = E.effective_anchor(G.kmer51_uniq_frac.values)
    REG = ["spanned", "assign_rescued", "both_marginal", "unresolvable"]
    RCOL = {"spanned": "#4C72B0", "assign_rescued": "#55A868",
            "both_marginal": "#DD8452", "unresolvable": "#C44E52"}
    RLAB = {"spanned": "reads span the element",
            "assign_rescued": "markers tile it (no span)",
            "both_marginal": "neither route sufficient alone",
            "unresolvable": "no route works"}
    designs_d = ["hifi_revio_30x", "ont_r1041_std_30x", "ont_ul_30x", "ont_ul_60x"]
    width = 0.19
    for k, d in enumerate(designs_d):
        plat, cov = d.rsplit("_", 1)
        dd = route_decomposition(terms, anchor, plat, int(cov.rstrip("x")))
        reg = pd.Series(dd["regime"], index=G.index)
        for j, cls in enumerate(CLS):
            m = G.panel_class == cls
            counts = reg[m].value_counts()
            bottom = 0.0
            n = int(m.sum())
            for rg in REG:
                v = counts.get(rg, 0) / n
                if v > 0:
                    axD.bar(j + (k - 1.5) * width, v, width * 0.92, bottom=bottom,
                            color=RCOL[rg], lw=0)
                    bottom += v

    axD.set_xticks(range(len(CLS)))
    axD.set_xticklabels([f"{LAB[c]} (n={int((G.panel_class == c).sum())})"
                         for c in CLS])
    axD.set_ylabel("Fraction of stratum")
    axD.set_ylim(0, 1.42)
    axD.set_title("Which route resolves the locus; bars per stratum are, left to "
                  "right, HiFi 30×, R10.4.1 30×, ONT-UL 30×, ONT-UL 60×", loc="left")
    hs = [plt.Rectangle((0, 0), 1, 1, color=RCOL[r]) for r in REG]
    axD.legend(hs, [RLAB[r] for r in REG], frameon=False, fontsize=5.8, ncol=4,
               loc="upper left", bbox_to_anchor=(-0.005, 1.03), handlelength=1.0,
               columnspacing=1.0, handletextpad=0.4)

    for ax, L in [(axA, "a"), (axB, "b"), (axC, "c"), (axD, "d")]:
        panel_letter(ax, L)
    fig.savefig("out/fig3_design_comparison.png", dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    main()
