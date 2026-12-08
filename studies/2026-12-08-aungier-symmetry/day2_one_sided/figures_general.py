"""Figures of the general-operator PDF: the control volume of the LE / TE periodic transition class on the
very_coarse cambered Aungier grid, built with the operator's own rule (centroids, edge midpoints, closure face)."""
import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

OUT = sys.argv[1]
rows = list(csv.DictReader(open(f"{OUT}/grid_very_coarse.csv", encoding="utf-8")))
f, l, P = int(rows[0]["first_i"]), int(rows[0]["last_i"]), float(rows[0]["pitch"])
X, Y = {}, {}
for r in rows:
    X[int(r["i"]), int(r["j"])] = float(r["x"])
    Y[int(r["i"]), int(r["j"])] = float(r["y"])
J = max(j for _, j in X)
nm = max(i for i, _ in X) + 1


def node(i, j, shift=0.0):
    return X[i, j], Y[i, j] + shift


def quarter(i, j, di, dj, shift):
    p = node(i, j, shift)
    a = node(i + di, j, shift)
    b = node(i, j + dj, shift)
    d = node(i + di, j + dj, shift)
    c = ((p[0] + a[0] + b[0] + d[0]) / 4, (p[1] + a[1] + b[1] + d[1]) / 4)
    ma = ((p[0] + a[0]) / 2, (p[1] + a[1]) / 2)
    mb = ((p[0] + b[0]) / 2, (p[1] + b[1]) / 2)
    return [p, ma, c, mb], c, ma


def panel(ax, i, title, gap_east):
    # grid lines near the station, in the frame of the upper image (lower image shifted up one pitch)
    lo, hi = max(i - 3, 0), min(i + 4, nm - 1)
    for shift, js in ((0.0, range(J - 3, J + 1)), (P, range(0, 4))):
        for j in js:
            ax.plot([X[k, j] for k in range(lo, hi + 1)], [Y[k, j] + shift for k in range(lo, hi + 1)], color="#b8c2cc", lw=0.6)
        for k in range(lo, hi + 1):
            ax.plot([X[k, j] for j in js], [Y[k, j] + shift for j in js], color="#b8c2cc", lw=0.6)
    # the blade walls: j = J (upper image's wall) and j = 0 shifted (the next blade's other surface)
    bl = range(f, l + 1)
    ax.plot([X[k, J] for k in bl], [Y[k, J] for k in bl], color="#17324d", lw=2.2)
    ax.plot([X[k, 0] for k in bl], [Y[k, 0] + P for k in bl], color="#17324d", lw=2.2)
    # the control volume: quarters of the incident cells of both members
    cents = {}
    for shift, j, dj, tag in ((0.0, J, -1, "upper member (i, J)"), (P, 0, 1, "lower member (i, 0), +pitch")):
        col = "#f4a582" if shift == 0.0 else "#92c5de"
        for di in (-1, 1):
            poly, c, ma = quarter(i, j, di, dj, shift)
            ax.add_patch(Polygon(poly, closed=True, fc=col, ec="#555555", lw=0.6, alpha=0.75,
                                 label=tag if di == -1 else None))
            cents[shift, di] = (c, ma)
    # the closure face across the wall gap: from one member's east centroid to the other's, toward the
    # mean of the two wall nodes
    e = 1 if gap_east else -1
    c1, m1 = cents[0.0, e]
    c2, m2 = cents[P, e]
    k = i + e
    q1, q2 = node(k, J), node(k, 0, P)
    qs = ((q1[0] + q2[0]) / 2, (q1[1] + q2[1]) / 2)
    ax.add_patch(Polygon([node(i, J), m1, c1, c2, m2], closed=True, fc="#fddc84", ec="none", alpha=0.8,
                         label="closed by the closure face"))
    ax.plot([c1[0], c2[0]], [c1[1], c2[1]], color="#d6604d", lw=2.0, label="closure face C1 to C2")
    ax.plot(*qs, marker="D", color="#d6604d", ms=6, ls="none", label="Q* = mean of the two wall nodes")
    ax.plot(*node(i, J), marker="o", color="black", ms=6, ls="none", label="the transition point")
    ax.plot([q1[0], q2[0]], [q1[1], q2[1]], marker="s", color="#17324d", ms=5, ls="none", label="wall nodes (k, J), (k, 0)+P")
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("m / c")
    ax.set_ylabel("y / c")
    x0, y0 = node(i, J)
    w = 3.3 * (X[1, 0] - X[0, 0])
    ax.set_xlim(x0 - w, x0 + w)
    ax.set_ylim(y0 - 0.75 * w * 1.2, y0 + 0.75 * w * 1.2)


fig, axs = plt.subplots(1, 2, figsize=(11.0, 5.0))
panel(axs[0], f - 1, f"LE transition class, station f-1 = {f - 1}", True)
panel(axs[1], l + 1, f"TE transition class, station l+1 = {l + 1}", False)
h, lab = axs[0].get_legend_handles_labels()
fig.legend(h, lab, loc="lower center", ncol=4, fontsize=8, frameon=False)
fig.suptitle("General operator: one control volume per periodic class (cambered NACA 65-(12A10)10, very_coarse)", fontsize=11)
fig.tight_layout(rect=(0, 0.1, 1, 0.95))
fig.savefig(f"{OUT}/fig_cv.png", dpi=170)
print("fig_cv.png")
