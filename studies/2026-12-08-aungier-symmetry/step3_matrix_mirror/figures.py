"""Figures of the matrix-mirror study (reads out/residuals.csv, out/defect_<level>.csv, out/d_experiment.csv)."""
import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1]
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 150})
CA, CG = "#c0392b", "#1f5fa8"
FLOOR = 1e-17


def read(name):
    with open(f"{OUT}/{name}", encoding="utf-8") as f:
        return list(csv.DictReader(f))


summ = {r["level"]: r for r in read("summary.csv")}

# Figure 1: |r(M psi)| of every row, very_coarse and very_fine, against the row's station
res = read("residuals.csv")
fig, axs = plt.subplots(1, 2, figsize=(9.8, 3.7), sharey=True)
KIND = {"interior": ("#7f8c8d", "o", 2), "lower wall": ("#16a085", "s", 3), "upper wall": ("#16a085", "s", 3),
        "periodic": ("#8e44ad", "^", 3), "periodic standard": (CG, "D", 3),
        "periodic LE transition": (CA, "*", 11), "periodic TE transition": ("#e67e22", "*", 11)}
for ax, lvl in zip(axs, ["very_coarse", "very_fine"]):
    rr = [r for r in res if r["level"] == lvl]
    for kind, (c, mk, ms) in KIND.items():
        q = [r for r in rr if r["kind"] == kind]
        if not q:
            continue
        lab = {"periodic": "periodic jump (i, 0)", "periodic standard": "periodic PDE (i, J)"}.get(kind, kind)
        ax.semilogy([int(r["i"]) for r in q], [max(float(r["abs_r"]), FLOOR) for r in q], mk, color=c, ms=ms, ls="none",
                    label=f"{lab} ({len(q)})", alpha=0.9 if "transition" in kind else 0.45)
    s = summ[lvl]
    f, l = int(s["f"]), int(s["l"])
    ax.axvspan(f, l, color="#999999", alpha=0.10, lw=0)
    ax.set_title(f"{lvl} ({s['n_m']}×{s['n_eta']}, {s['unknowns']} rows)", fontsize=9)
    ax.set_xlabel("station i (shaded: blade stations f … l)")
    ax.set_ylim(1e-17, 1e-1)
axs[0].set_ylabel("|row residual of the mirrored solution|")
axs[0].legend(fontsize=6.8, loc="center left", bbox_to_anchor=(0.0, 0.42))
fig.suptitle("Mirror test r = F(Mψ) − Q, uniform density: every row is satisfied by the mirrored solution except two",
             fontsize=9)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_rows.png")

# Figure 2: the D experiment, psi mirror defect per station (very_coarse and very_fine)
fig, axs = plt.subplots(1, 2, figsize=(9.8, 3.8), sharey=True)
STY = [("upper", "D from the upper image (as built)", CA, "-", 1.6), ("lower", "D from the lower image", "#f1948a", "--", 1.2),
       ("le_only", "image mean at the LE row only", "#e67e22", "-.", 1.1), ("te_only", "image mean at the TE row only", "#8e44ad", ":", 1.5),
       ("mean", "image mean at both rows", CG, "-", 1.4)]
for ax, lvl in zip(axs, ["very_coarse", "very_fine"]):
    d = read(f"defect_{lvl}.csv")
    m = [float(r["m"]) for r in d]
    for key, lab, c, ls, lw in STY:
        ax.semilogy(m, [max(float(r[key]), FLOOR) for r in d], ls, color=c, lw=lw, label=lab)
    ax.axvspan(0, 1, color="#999999", alpha=0.10, lw=0)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(1e-16, 1)
    ax.set_xlabel("m / c")
    ax.set_title(lvl, fontsize=9)
axs[0].set_ylabel("max_j |ψ(i,j) − (1 − ψ(i,J−j))|")
axs[0].legend(fontsize=7, loc="center left", bbox_to_anchor=(0.0, 0.45))
fig.suptitle("The same system with only D at the two transition points changed", fontsize=9)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_d.png")
print("ok")
