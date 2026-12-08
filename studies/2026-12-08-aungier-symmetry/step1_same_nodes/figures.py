"""Figures of the same-nodes study (reads out/same_nodes.csv and out/mirror_<level>.csv)."""
import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1]
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 150})
LEVELS = ["very_coarse", "coarse", "medium", "fine", "very_fine"]
CA, CG = "#c0392b", "#1f5fa8"


def read(name):
    with open(f"{OUT}/{name}", encoding="utf-8") as f:
        return list(csv.DictReader(f))


rows = {r["level"]: r for r in read("same_nodes.csv")}
lv = [l for l in LEVELS if l in rows]
x = list(range(len(lv)))
lab = [f"{l}\n{rows[l]['n_m']}×{rows[l]['n_eta']}" for l in lv]
F = lambda l, k: float(rows[l][k])

# Figure 1: beta_out and the TE wall-speed imbalance at the fixed symmetric angle, both solvers, same nodes
fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.8))
a.plot(x, [F(l, "A_K_beta") for l in lv], "o-", color=CA, label="Aungier operator (Kutta loop)")
a.plot(x, [F(l, "G_K0_beta") for l in lv], "s-", color=CG, label="general operator, start 0°")
a.plot(x, [F(l, "G_Kp1_beta") for l in lv], "^:", color=CG, mfc="none", label="general operator, start +1°")
a.plot(x, [F(l, "G_Km1_beta") for l in lv], "v:", color=CG, mfc="none", label="general operator, start −1°")
a.axhline(0, color="k", lw=0.8)
a.set_xticks(x, lab, fontsize=7.5)
a.set_ylabel("β_out [deg]  (exact: 0)")
a.set_title("(a) discharge angle on the same Aungier nodes", fontsize=9)
a.legend(fontsize=7.5, loc="lower left", bbox_to_anchor=(0.0, 0.07))
for l, xi in zip(lv, x):
    a.annotate(f"{F(l, 'A_K_beta'):.3f}", (xi, F(l, "A_K_beta")), textcoords="offset points", xytext=(0, 6), ha="center",
               fontsize=7, color=CA)
imb_a = [100 * (F(l, "A_F_Wss") - F(l, "A_F_Wps")) / (0.5 * (F(l, "A_F_Wss") + F(l, "A_F_Wps"))) for l in lv]
imb_g = [100 * (F(l, "G_F_Wss") - F(l, "G_F_Wps")) / (0.5 * (F(l, "G_F_Wss") + F(l, "G_F_Wps"))) for l in lv]
b.bar([xi - 0.18 for xi in x], imb_a, 0.36, color=CA, label="Aungier operator")
b.bar([xi + 0.18 for xi in x], imb_g, 0.36, color=CG, label="general operator")
for xi, v in zip(x, imb_a):
    b.annotate(f"{v:.1f} %", (xi - 0.18, v), textcoords="offset points", xytext=(0, 3), ha="center", fontsize=7, color=CA)
for xi, v in zip(x, imb_g):
    b.annotate("0" if v == 0 else f"{v:.0e} %", (xi + 0.18, 0), textcoords="offset points", xytext=(0, 3), ha="center",
               fontsize=7, color=CG)
b.set_xticks(x, lab, fontsize=7.5)
b.set_ylabel("(W_SS − W_PS) / W̄ at the TE nodes [%]")
b.set_title("(b) fixed symmetric discharge angle 0°: TE wall-speed imbalance", fontsize=9)
b.legend(fontsize=7.5, loc="upper left")
b.set_ylim(0, max(imb_a) * 1.18)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_beta.png")

# Figure 2: where the mirror defect sits, per station, fixed angle 0
fig, ax = plt.subplots(figsize=(9.6, 4.0))
cols = plt.cm.Reds([0.45, 0.58, 0.7, 0.82, 0.95])
for l, c in zip(lv, cols):
    m = read(f"mirror_{l}.csv")
    r = rows[l]
    fi, li = int(r["first_i"]), int(r["last_i"])
    mle = float(m[fi]["m"]) - 0.5 * float(r["dm"])  # not exact LE: midway of the transition cell, for the axis only
    xs = [float(q["m"]) for q in m]
    ax.semilogy(xs, [max(float(q["A_F"]), 1e-17) for q in m], "-", color=c, lw=1.1, label=f"Aungier {l}")
    ax.semilogy([float(m[li + 1]["m"])], [float(m[li + 1]["A_F"])], "o", color=c, ms=4)
    ax.semilogy([float(m[fi - 1]["m"])], [float(m[fi - 1]["A_F"])], "s", color=c, ms=3.5, mfc="none")
m = read("mirror_medium.csv")
ax.semilogy([float(q["m"]) for q in m], [max(float(q["G_F"]), 1e-17) for q in m], "-", color=CG, lw=1.2,
            label="general, medium (all levels ≤ 1.4e-13)")
ax.axvspan(0.0, 1.0, color="#999999", alpha=0.10, lw=0)
ax.text(0.5, 3e-1, "blade (m/c 0 … 1)", ha="center", fontsize=8, color="#555555")
ax.set_xlabel("m / c  (0: LE, 1: TE)")
ax.set_ylabel("max_j |ψ(i,j) + ψ(i,J−j) − ψ(i,0) − ψ(i,J)| / Δψ")
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(1e-16, 1)
ax.set_title("Mirror defect of ψ per station, fixed angle 0° (dot: first exit station after the TE, square: last inlet station before the LE)",
             fontsize=8.5)
ax.legend(fontsize=7, ncol=3, loc="center", bbox_to_anchor=(0.5, 0.56))
fig.tight_layout()
fig.savefig(f"{OUT}/fig_mirror.png")
print("ok")
