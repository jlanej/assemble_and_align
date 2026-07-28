#!/usr/bin/env python
"""Direct-label scattered points with short leader lines that do not collide.

Places each label in display coordinates on a ring around its point, choosing the
candidate offset that (a) stays inside the axes, (b) does not overlap a label already
placed, and (c) minimises leader length. Guarantees the leader terminates at the point
it names (figure-style §6.9 / §8).
"""
import numpy as np


def place_labels(ax, xs, ys, names, logx=False, logy=False, fontsize=6,
                 radii=(16, 24, 34, 46), n_ang=16, color="#111111",
                 avoid=()):
    """`avoid`: iterable of matplotlib artists whose display bboxes labels must not
    enter (e.g. the legend), so direct labels never land on top of a key."""
    fig = ax.figure
    fig.canvas.draw()
    inv = ax.transData.inverted()
    placed = []
    r_ = fig.canvas.get_renderer()
    for art in avoid:
        try:
            bb = art.get_window_extent(r_)
            placed.append((bb.x0 - 2, bb.y0 - 2, bb.x1 + 2, bb.y1 + 2))
        except Exception:
            pass
    order = np.argsort(-np.asarray(ys, float)) if len(ys) else []
    for i in order:
        px, py = ax.transData.transform((xs[i], ys[i]))
        best = None
        for r in radii:
            for a in np.linspace(0, 2 * np.pi, n_ang, endpoint=False):
                dx, dy = r * np.cos(a), r * np.sin(a)
                tx, ty = px + dx, py + dy
                w = 6.2 * len(str(names[i])); h = fontsize * 1.5
                ha = "left" if dx >= 0 else "right"
                x0 = tx if ha == "left" else tx - w
                box = (x0 - 1, ty - h / 2 - 1, x0 + w + 1, ty + h / 2 + 1)
                bb = ax.get_window_extent()
                if not (bb.x0 < box[0] and box[2] < bb.x1 and
                        bb.y0 < box[1] and box[3] < bb.y1):
                    continue
                clash = any(not (box[2] < o[0] or o[2] < box[0] or
                                 box[3] < o[1] or o[3] < box[1]) for o in placed)
                if clash:
                    continue
                best = (box, tx, ty, ha, r)
                break
            if best:
                break
        if best is None:
            continue
        box, tx, ty, ha, r = best
        placed.append(box)
        dxy = inv.transform((tx, ty))
        ax.annotate(names[i], xy=(xs[i], ys[i]), xytext=dxy,
                    textcoords="data", fontsize=fontsize, color=color,
                    ha=ha, va="center", zorder=6,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=color,
                                    shrinkA=0.5, shrinkB=2.2))
    return len(placed)
