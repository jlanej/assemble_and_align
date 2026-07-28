#!/usr/bin/env python
"""FIGURE 2 — risk by locus stratum, discrimination, and calibration."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve
from figstyle import apply_figure_style, panel_letter, META_GREY

DESIGN = "ont_ul_40x"
CLS = ["easy_control", "hard_curated", "vntr_extreme", "segdup_extreme"]
LAB = {"easy_control": "easy control", "hard_curated": "curated hard",
       "vntr_extreme": "VNTR extreme", "segdup_extreme": "segdup extreme"}
COL = {"easy_control": "#4C72B0", "hard_curated": "#C44E52",
       "vntr_extreme": "#DD8452", "segdup_extreme": "#8172B2"}
FOCAL = "#C44E52"


def main():
    apply_figure_style()
    G = pd.read_parquet("out/gene_risk_full.parquet")
    rep = pd.read_csv("out/model_comparison.csv")
    rel = pd.read_csv("out/reliability_mechR_xref_hard.csv")
    relP = pd.read_csv("out/reliability_plattR_xref_hard.csv")
    y = G.xr_hard.fillna(False).astype(int).values

    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.34,
                          height_ratios=[1.15, 1.0])
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])

    # ---- A: risk distribution per stratum, CMRG marked ---------------------
    rng = np.random.default_rng(0)
    pan = G[G.panel_class.notna()]
    # logit-like x scale so the low-risk mass is separable rather than a single column
    def fx(v):
        return np.log10(np.clip(v, 1e-3, 1) / np.clip(1 - v, 1e-3, 1))
    for i, cls in enumerate(CLS):
        sub = pan[pan.panel_class == cls]
        v = sub.risk_calibrated.values
        jit = rng.uniform(-0.17, 0.17, len(v))
        cm = sub.is_cmrg.values
        axA.scatter(fx(v[~cm]), i + jit[~cm], s=22, facecolor=COL[cls],
                    edgecolor="white", linewidth=0.5, zorder=3)
        axA.scatter(fx(v[cm]), i + jit[cm], s=44, facecolor="none", edgecolor="black",
                    linewidth=1.0, zorder=4)
        med = float(np.median(v))
        axA.plot([fx(med)] * 2, [i - 0.32, i + 0.32], color="black", lw=1.8, zorder=5)
        axA.annotate(f"median {med:.2f}", xy=(fx(med), i + 0.36), fontsize=6,
                     ha="center", va="bottom", color=META_GREY, zorder=6)
    gw = float(np.median(G.risk_calibrated.values))
    axA.axvline(fx(gw), color=META_GREY, lw=0.9, ls="--", zorder=1)
    axA.annotate(f"all {len(G):,} genes, median {gw:.3f}", xy=(fx(gw), -0.52),
                 xytext=(5, 0), textcoords="offset points", fontsize=6,
                 color=META_GREY, va="center", ha="left")
    axA.scatter([], [], s=44, facecolor="none", edgecolor="black", linewidth=1.0,
                label="GIAB CMRG member")
    axA.legend(frameon=False, fontsize=6, loc="upper left",
               bbox_to_anchor=(0.005, 1.005))
    axA.set_yticks(range(len(CLS)))
    axA.set_yticklabels([f"{LAB[c]}\n(n={int((pan.panel_class == c).sum())})"
                         for c in CLS])
    ticks = [0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999]
    axA.set_xticks([fx(t) for t in ticks])
    axA.set_xticklabels(["≤0.001", "0.01", "0.1", "0.5", "0.9", "0.99", "≥0.999"])
    axA.set_xlabel("Calibrated a-priori risk  1 − P(resolve)  at 40× ONT-UL "
                   "(logit-spaced axis)")
    axA.set_title("Risk separates the stratified panel; GIAB CMRG membership does not "
                  "track it", loc="left")
    axA.set_xlim(fx(0.0007), fx(0.9995)); axA.set_ylim(-0.75, 3.9)
    axA.annotate("higher = less trustworthy", xy=(fx(0.999), -0.68), fontsize=6,
                 ha="right", color=META_GREY)

    # ---- B: ROC against both labels ---------------------------------------
    curves = [
        ("mechanistic risk vs measured\nCHM13 placement ambiguity",
         G.risk_mech.values, y, FOCAL, "-"),
        ("mechanistic risk vs GIAB CMRG\n(clinical genes only)",
         G.risk_mech.values[G.is_clinical.values],
         G.is_cmrg.astype(int).values[G.is_clinical.values], "#333333", "-"),
        ("segdup coverage vs CHM13\nambiguity (baseline)",
         G.segdup_cov.values, y, META_GREY, "--"),
    ]
    for name, s, yy, c, ls in curves:
        ok = np.isfinite(s)
        fpr, tpr, _ = roc_curve(yy[ok], s[ok])
        a = rep[rep.model.str.startswith("mech_calibrated[xref_hard]")].auc.iloc[0] \
            if "measured" in name else None
        axB.plot(fpr, tpr, color=c, ls=ls, lw=1.4, label=name)
    axB.plot([0, 1], [0, 1], color=META_GREY, lw=0.7, ls=":")
    r = lambda m: rep[rep.model == m].iloc[0]
    m1, m2, m3 = (r("mech_calibrated[xref_hard]"),
                  r("mech_calibrated[cmrg_clinical]"), r("segdup_cov[xref_hard]"))
    axB.set_xlabel("False positive rate"); axB.set_ylabel("True positive rate")
    axB.set_title("Discrimination", loc="left")
    axB.legend(frameon=False, fontsize=5.4, loc="lower right", handlelength=1.7,
               labelspacing=0.5, borderpad=0.1)
    axB.annotate(f"AUC {m1.auc:.3f} [{m1.auc_lo:.3f}–{m1.auc_hi:.3f}]",
                 xy=(0.16, 0.995), fontsize=6, color=FOCAL, ha="left", va="bottom")
    axB.annotate(f"AUC {m3.auc:.3f}", xy=(0.34, 0.925), fontsize=6, color=META_GREY)
    axB.annotate(f"AUC {m2.auc:.3f}", xy=(0.62, 0.56), fontsize=6, color="#333333")
    axB.margins(0.02)

    # ---- C: reliability ----------------------------------------------------
    axC.plot([0, 1], [0, 1], color=META_GREY, lw=0.8, ls=":")
    axC.errorbar(relP.pred_mean, relP.obs_rate,
                 yerr=[relP.obs_rate - relP.obs_lo, relP.obs_hi - relP.obs_rate],
                 fmt="s", ms=3.6, color=META_GREY, lw=0.9, capsize=1.5, zorder=2,
                 label="2-parameter logit link")
    axC.errorbar(rel.pred_mean, rel.obs_rate,
                 yerr=[rel.obs_rate - rel.obs_lo, rel.obs_hi - rel.obs_rate],
                 fmt="o", ms=4.5, color=FOCAL, lw=1.1, capsize=1.8, zorder=3,
                 label="isotonic link (shipped)")
    ri = r("mech_calibrated[xref_hard]"); rp = r("mech_platt[xref_hard]")
    n_r = int(ri.n_risk_gt_1e6)
    axC.set_xlabel("Predicted P(hard) — out-of-fold")
    axC.set_ylabel("Observed fraction hard", labelpad=2)
    axC.set_title(f"Calibration on the {n_r} loci with non-zero risk", loc="left")
    axC.annotate(f"ECE {float(ri.ece_risk_gt_1e6):.3f} isotonic\n"
                 f"ECE {float(rp.ece_risk_gt_1e6):.3f} logit link\n"
                 f"Brier {float(ri.brier):.4f} vs {float(ri.brier_ref_prevalence):.4f}\n"
                 f"for a prevalence-only model",
                 xy=(0.98, 0.30), fontsize=5.8, color="#333333", va="top", ha="right")
    axC.legend(frameon=False, fontsize=5.8, loc="upper left", numpoints=1,
               handletextpad=0.4, borderpad=0.1)
    axC.set_xlim(-0.05, 1.05); axC.set_ylim(-0.08, 1.08)

    for ax, L in [(axA, "a"), (axB, "b"), (axC, "c")]:
        panel_letter(ax, L)
    fig.savefig("out/fig2_risk_validation.png", dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    main()
