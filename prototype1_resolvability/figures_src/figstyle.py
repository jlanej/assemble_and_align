#!/usr/bin/env python
"""Import shim for the figure-style skill's kernel helpers.

The helpers are loaded into the interactive kernel by the skill rather than being
installed as a package, so a standalone script imports them from the skill's
kernel.py by path. Falls back to a minimal local implementation if the skill is
not present, so the figure scripts remain runnable outside this environment.
"""
import glob
import importlib.util
import os

_CANDIDATES = sorted(glob.glob(os.path.expanduser(
    "~/.claude-science/runtime/*/skills/figure-style/kernel.py")), reverse=True)

apply_figure_style = panel_letter = panel_crops = None
META_GREY = "#666666"

if _CANDIDATES:
    _spec = importlib.util.spec_from_file_location("figure_style_kernel", _CANDIDATES[0])
    _m = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_m)
    apply_figure_style = _m.apply_figure_style
    panel_letter = _m.panel_letter
    panel_crops = getattr(_m, "panel_crops", None)
    META_GREY = getattr(_m, "META_GREY", META_GREY)
    SKILL_PATH = _CANDIDATES[0]
else:
    SKILL_PATH = None

    def apply_figure_style(sizes=(8, 7, 6), **kw):
        import matplotlib as mpl
        b, m, s = sizes
        mpl.rcParams.update({
            "font.size": b, "axes.titlesize": b, "axes.labelsize": b,
            "legend.fontsize": m, "xtick.labelsize": s, "ytick.labelsize": s,
            "axes.spines.top": False, "axes.spines.right": False,
            "figure.dpi": 120, "savefig.dpi": 300,
        })

    def panel_letter(ax, letter, case="lower"):
        t = letter.upper() if case == "upper" else letter.lower()
        ax.text(-0.02, 1.06, t, transform=ax.transAxes, fontweight="bold",
                fontsize=10, va="bottom", ha="right")
