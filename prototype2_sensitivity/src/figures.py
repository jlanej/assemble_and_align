#!/usr/bin/env python
"""
PROTOTYPE 2 -- deliverable figures.

fig1_instability_by_class.png   headline: instability by locus class, per stratum
fig2_spread_and_concordance.png breakpoint spread + setting-clustering heatmap
fig3_ensemble_score.png         ROC / PR / reliability for the agreement score
"""
import json
import numpy as np, pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
# figstyle.py is a verbatim copy of the figure-style skill's kernel plugin, vendored
# so this script reproduces the figures standalone.
from figstyle import (apply_figure_style, panel_letter, goodness_arrow,
                      focal_palette, panel_crops)

CLASS_ORDER = ['easy_control', 'hard_curated', 'vntr_extreme', 'segdup_extreme',
               'known_collapsed', 'known_falsedup']
CLASS_LABEL = {'easy_control': 'Easy\ncontrol', 'hard_curated': 'Hard\ncurated',
               'vntr_extreme': 'VNTR\nextreme', 'segdup_extreme': 'Segdup\nextreme',
               'known_collapsed': 'Known\ncollapsed',
               'known_falsedup': 'Known\nfalse-dup'}
# ordinal difficulty ramp: single hue, light -> dark (§4.4 ordinal rank)
CLASS_COLOR = dict(zip(CLASS_ORDER, plt.get_cmap('YlGnBu')(np.linspace(.22, .95, 6))))
STRATA = ['SNV', 'INDEL', 'SV']
STRAT_LABEL = {'SNV': 'SNVs', 'INDEL': 'Small indels (<50 bp)', 'SV': 'SVs (>=50 bp)'}


def load():
    cv = pd.read_parquet('instability_per_variant.parquet')
    pl = pd.read_csv('instability_per_locus.csv')
    cs = pd.read_csv('instability_by_class.csv')
    ev = json.load(open('ensemble_eval.json'))
    return cv, pl, cs, ev


# --------------------------------------------------------------------- figure 1
TIERS = ['unanimous (100%)', 'near-unanimous (75-99%)', 'mixed (50-75%)',
         'low (25-50%)', 'minority (<=25%)']
TIER_LABEL = {'unanimous (100%)': 'All 24 settings',
              'near-unanimous (75-99%)': '75-99% of settings',
              'mixed (50-75%)': '50-75%', 'low (25-50%)': '25-50%',
              'minority (<=25%)': 'Under 25%'}


def fig1b(cv):
    """Stacked agreement-tier composition per class -- the graded view."""
    apply_figure_style(sizes=(8, 7, 6))
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 4.0))
    cols = plt.get_cmap('RdYlBu_r')(np.linspace(.06, .93, len(TIERS)))
    for ax, strat in zip(axes, STRATA):
        d = cv[(cv.caller == 'paftools') & (cv.stratum == strat)]
        x = np.arange(len(CLASS_ORDER))
        bottom = np.zeros(len(CLASS_ORDER))
        ns = []
        for t, c in zip(TIERS, cols):
            vals = []
            for pc in CLASS_ORDER:
                g = d[d.panel_class == pc]
                vals.append(100 * (g.tier == t).mean() if len(g) else np.nan)
            ax.bar(x, vals, bottom=bottom, color=c, edgecolor='white',
                   linewidth=.4, width=.74,
                   label=TIER_LABEL[t] if ax is axes[0] else None)
            bottom += np.nan_to_num(vals)
        for pc in CLASS_ORDER:
            ns.append(len(d[d.panel_class == pc]))
        # per-class n is stated in fig1 and in the caption; repeating it here
        # collided with the panel titles and added no information.
        ax.set_xticks(x)
        ax.set_xticklabels([CLASS_LABEL[c] for c in CLASS_ORDER], fontsize=6)
        ax.set_ylim(0, 100); ax.margins(x=.03)
        ax.set_yticks([0, 20, 40, 60, 80, 100])
        ax.spines['top'].set_visible(False)
        ax.set_title(STRAT_LABEL[strat], loc='left', pad=13)
        if ax is axes[0]:
            ax.set_ylabel('Consensus variants (%)')
    handles = [Patch(facecolor=c, edgecolor='white', label=TIER_LABEL[t])
               for t, c in zip(TIERS, cols)]
    fig.legend(handles=handles, frameon=False, fontsize=6, loc='lower center',
               ncol=5, columnspacing=1.4, handlelength=1.2,
               bbox_to_anchor=(.5, -.005),
               title='Consensus variant called by', title_fontsize=6.4)
    fig.suptitle('Agreement is graded, not binary: repeat-rich classes lose the '
                 'unanimous majority', x=.008, ha='left', fontsize=8.6)
    fig.tight_layout(rect=[0, .085, 1, .94])
    return fig


def fig1(cv, pl, cs):
    apply_figure_style(sizes=(8, 7, 6))
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.9))
    d = cs[cs.caller == 'paftools']
    for ax, strat in zip(axes, STRATA):
        sub = d[d.stratum == strat].set_index('panel_class').reindex(CLASS_ORDER)
        x = np.arange(len(CLASS_ORDER))
        y = sub.frac_unstable.values * 100
        lo = (sub.frac_unstable - sub.ci_lo).values * 100
        hi = (sub.ci_hi - sub.frac_unstable).values * 100
        cols = [CLASS_COLOR[c] for c in CLASS_ORDER]
        ax.bar(x, y, color=cols, edgecolor='0.25', linewidth=.6, width=.72)
        ax.errorbar(x, y, yerr=[np.nan_to_num(lo), np.nan_to_num(hi)], fmt='none',
                    ecolor='0.25', elinewidth=.9, capsize=2.2)
        # zero-valued bars get a visible stub (§6.1)
        for xi, yi in zip(x, y):
            if np.isfinite(yi) and yi < 0.45:
                ax.plot([xi], [0], marker='o', ms=2.6, color='0.25', zorder=5)
        top = max(4, np.nanmax(d.frac_unstable) * 100 * 1.22)
        for xi, (nv, nl, yv, hv) in enumerate(
                zip(sub.n_consensus_variants, sub.n_loci, y, hi)):
            if np.isfinite(nv):
                ax.annotate(f'{int(nv):,} calls\n{int(nl)} loci',
                            (xi, yv + np.nan_to_num(hv)), xytext=(0, 3),
                            textcoords='offset points', ha='center', va='bottom',
                            fontsize=5.2, color='0.35')
        ax.set_xticks(x)
        ax.set_xticklabels([CLASS_LABEL[c] for c in CLASS_ORDER], fontsize=6)
        ax.set_title(STRAT_LABEL[strat], loc='left')
        ax.margins(x=.045)
        ax.set_ylim(0, top)
        if ax is axes[0]:
            ax.set_ylabel('Calls not reproduced by all\n24 minimap2 settings (%)')
    goodness_arrow(axes[0], 'lower = more stable', loc='upper left')
    fig.suptitle('Callset instability rises with repeat and paralog content, '
                 'at identical sequence', x=.008, ha='left', fontsize=8.6)
    fig.tight_layout(rect=[0, 0, 1, .94])
    return fig


# --------------------------------------------------------------------- figure 2
def fig2(cv, Mx):
    apply_figure_style(sizes=(8, 7, 6))
    fig = plt.figure(figsize=(11.8, 4.6), layout='constrained')
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.42])
    # panels a,b: breakpoint spread by class, indels and SVs
    # Most consensus variants agree on position exactly, so a box plot collapses
    # onto zero and hides the result.  The clinically relevant quantity is the
    # TAIL -- how often, and by how much, settings disagree -- so plot the
    # survival function of the spread on a log-x axis.
    for i, strat in enumerate(['INDEL', 'SV']):
        ax = fig.add_subplot(gs[0, i])
        d = cv[(cv.caller == 'paftools') & (cv.stratum == strat)
               & (cv.n_settings > 1)]
        for c in CLASS_ORDER:
            v = np.sort(d[d.panel_class == c].pos_spread.values)
            if len(v) < 5:
                continue
            frac_gt = 100 * (1 - np.arange(len(v)) / len(v))
            xs = np.maximum(v, 0.5)          # 0 bp plotted at the axis floor
            ax.step(xs, frac_gt, where='post', color=CLASS_COLOR[c], lw=1.35,
                    label=CLASS_LABEL[c].replace(chr(10), ' '))
        ax.set_xscale('log')
        ax.set_xlim(0.5, 2000)
        ax.set_xticks([0.5, 1, 10, 100, 1000])
        ax.set_xticklabels(['0', '1', '10', '100', '1k'])
        ax.set_ylim(0, 100)
        ax.set_xlabel('Breakpoint spread across settings (bp)')
        ax.set_title(f'{STRAT_LABEL[strat]}', loc='left')
        if i == 0:
            ax.set_ylabel('Consensus variants exceeding\nthat spread (%)')
        if i == 1:
            ax.legend(frameon=False, fontsize=5.3, loc='upper right',
                      handlelength=1.1, labelspacing=.26)
        panel_letter(ax, 'ab'[i])
    # panel c: setting-vs-setting concordance
    axc = fig.add_subplot(gs[0, 2])
    order = [s for s in Mx.index if s.startswith('mm2')] + \
            [s for s in Mx.index if s.startswith('nuc')]
    M = Mx.loc[order, order].astype(float)
    im = axc.imshow(M.values, cmap='magma', vmin=0, vmax=1)
    axc.set_xticks(range(len(order))); axc.set_yticks(range(len(order)))
    axc.set_xticklabels(order, rotation=90, fontsize=4.2)
    axc.set_yticklabels(order, fontsize=4.2)
    nmm = sum(s.startswith('mm2') for s in order)
    for v in (nmm - .5,):
        axc.axhline(v, color='w', lw=1.2); axc.axvline(v, color='w', lw=1.2)
    axc.set_title('Pairwise callset agreement between settings', loc='left',
                  pad=16)
    cb = fig.colorbar(im, ax=axc, fraction=.046, pad=.02)
    cb.set_label('Jaccard index of call sets')
    panel_letter(axc, 'c')
    # name the two algorithm blocks inside the panel (§2.1 floor)
    axc.annotate('minimap2 (24 settings)', (nmm / 2 - .5, -.9), ha='center',
                 va='bottom', fontsize=5.6, color='0.2', annotation_clip=False)
    axc.annotate('MUMmer4 (8)', (nmm + (len(order) - nmm) / 2 - .5, -.9),
                 ha='center', va='bottom', fontsize=5.6, color='0.2',
                 annotation_clip=False)
    fig.suptitle('Breakpoints disagree by orders of magnitude in repeats; '
                 'the two aligners form separate blocks', x=.008, ha='left',
                 fontsize=8.6)
    return fig


# --------------------------------------------------------------------- figure 3
def fig3(ev):
    apply_figure_style(sizes=(8, 7, 6))
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.8), layout='constrained')
    keys = [k for k in ev if k.startswith('paftools|')]
    cmap = dict(zip(STRATA, plt.get_cmap('viridis')([.12, .5, .8])))
    ax = axes[0]
    for k in keys:
        s = k.split('|')[1]
        e = ev[k]
        ax.plot(e['fpr'], e['tpr'], color=cmap[s], lw=1.4,
                label=f"{STRAT_LABEL[s]} (AUC {e['auc']:.2f})")
    ax.plot([0, 1], [0, 1], ls=':', color='0.55', lw=.9)
    ax.annotate('chance', (.62, .58), rotation=38, fontsize=5.6, color='0.5')
    ax.set_xlabel('False-positive rate'); ax.set_ylabel('True-positive rate')
    ax.set_title('Predicting whether a held-out setting calls it', loc='left')
    ax.legend(frameon=False, loc='lower right', fontsize=6)
    panel_letter(ax, 'a')
    ax = axes[1]
    for k in keys:
        s = k.split('|')[1]; e = ev[k]
        ax.plot(e['recall'], e['precision'], color=cmap[s], lw=1.4,
                label=f"{STRAT_LABEL[s]} (AP {e['ap']:.2f})")
        ax.axhline(e['prevalence'], color=cmap[s], ls=':', lw=.8)
    ax.set_xlabel('Recall'); ax.set_ylabel('Precision')
    ax.set_xlim(-.03, 1.03)
    lo = min(ev[k]['prevalence'] for k in keys)
    ax.set_ylim(lo - .04, 1.02)
    ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_title('Precision-recall (dotted = base rate)', loc='left')
    ax.legend(frameon=False, loc='lower left', fontsize=6)
    panel_letter(ax, 'b')
    ax = axes[2]
    for k in keys:
        s = k.split('|')[1]; e = ev[k]
        cal = pd.DataFrame(e['calibration'])
        if len(cal):
            ax.plot(cal.mean_score, cal.observed, 'o-', color=cmap[s], lw=1.2,
                    ms=3.4, label=STRAT_LABEL[s])
    ax.plot([0, 1], [0, 1], ls=':', color='0.55', lw=.9)
    ax.annotate('perfect calibration', (.55, .52), rotation=38, fontsize=5.4,
                color='0.5')
    ax.set_xlabel('Agreement among the other 23 settings')
    ax.set_ylabel('Observed held-out call rate')
    ax.set_title('Reliability of the agreement score', loc='left')
    ax.legend(frameon=False, loc='upper left', fontsize=6)
    panel_letter(ax, 'c')
    # pin ticks to the data range: matplotlib otherwise keeps tick text objects
    # at -0.2 / 1.2 that render outside the axes box
    T = [0, .2, .4, .6, .8, 1.0]
    for a in (axes[0], axes[2]):
        a.set_xlim(-.03, 1.03); a.set_ylim(-.03, 1.03)
        a.set_xticks(T); a.set_yticks(T)
    axes[1].set_xticks(T)
    fig.suptitle('Held-out agreement predicts whether another setting reports the '
                 'call, and is well calibrated', x=.008, ha='left', fontsize=8.6)
    return fig


def verify(fig, name):
    """Section 9.1 bbox check, scoped PER AXES.

    Two texts in different panels can have overlapping window extents without
    being a visual defect, so comparing every text against every other text
    across the whole figure produces false findings.  Overlaps are therefore
    only reported within the same axes (plus figure-level texts).
    """
    r = fig.canvas.get_renderer()
    fig.canvas.draw()

    def owner(t):
        a = getattr(t, 'axes', None)
        return a if a is not None else 'figure'

    texts = [(t, t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text)
             if t.get_text().strip() and t.get_visible()]
    spines = [(s, s.get_window_extent(r)) for ax in fig.axes
              for s in ax.spines.values() if s.get_visible()]
    tl = {ax: set(ax.get_xticklabels(which='both') + ax.get_yticklabels(which='both'))
          for ax in fig.axes}
    ov = [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(texts)
          for b, bb in texts[i + 1:]
          if ba.overlaps(bb) and owner(a) is owner(b)]
    ov += [(t.get_text(), 'SPINE') for t, bt in texts for s, bs in spines
           if bt.overlaps(bs) and t not in tl.get(s.axes, set())]
    out = [(t.get_text()[:26]) for t, b in texts
           if not (b.x1 <= fig.bbox.x1 + 1 and b.x0 >= -1
                   and b.y1 <= fig.bbox.y1 + 1 and b.y0 >= -1)]
    print(f'{name}: {len(ov)} overlaps, {len(out)} out-of-bounds')
    if ov:
        print('  ', ov[:8])
    if out:
        print('  oob', out[:8])


def main():
    cv, pl, cs, ev = load()
    Mx = pd.read_csv('concordance_matrix.csv', index_col=0)
    for f, nm in [(fig1(cv, pl, cs), 'fig1_instability_by_class'),
                  (fig1b(cv), 'fig1b_agreement_tiers'),
                  (fig2(cv, Mx), 'fig2_spread_and_concordance'),
                  (fig3(ev), 'fig3_ensemble_score')]:
        f.savefig(f'{nm}.png', dpi=300)
        verify(f, nm)


if __name__ == '__main__':
    main()
