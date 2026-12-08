"""Figures of the Day 2 PDF: beta_out against the grid level for the five D/E variants and the general operator,
and the medium-level wall Mach numbers near the LE and the TE (cambered case)."""
import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1]
LEVELS = ["very_coarse", "coarse", "medium", "fine", "very_fine"]
NAMES = {0: "v0 current (own image)", 1: "v1 mean of images", 2: "v2 one-sided, periodic line",
         3: "v3 one-sided, whole station", 4: "v4 runs everywhere"}
COL = {0: "#b2182b", 1: "#ef8a62", 2: "#2166ac", 3: "#67a9cf", 4: "#999999"}
rows = [r for r in csv.DictReader(open(f"{OUT}/day2.csv", encoding="utf-8")) if r.get("beta_out") not in (None, "")]


def get(case, level, v):
    for r in rows:
        if r["case"] == case and r["level"] == level and int(r["variant"]) == v:
            return r
    return None


fig, axs = plt.subplots(1, 2, figsize=(11, 4.3))
for ax, case in zip(axs, ["symmetric", "cambered"]):
    for v in range(5):
        xs, ys = [], []
        for k, lev in enumerate(LEVELS):
            r = get(case, lev, v)
            if r and r["conv"] == "1":
                xs.append(k)
                ys.append(float(r["beta_out"]))
        if xs:
            ax.plot(xs, ys, marker="o", color=COL[v], label=NAMES[v], lw=1.6 if v in (0, 2) else 1.0)
    xs, ys = [], []
    for k, lev in enumerate(LEVELS):
        r = get(case, lev, 0)
        if r:
            xs.append(k)
            ys.append(float(r["G_beta"]))
    ax.plot(xs, ys, marker="s", color="black", ls="--", label="general operator (flux form)")
    ax.set_xticks(range(5))
    ax.set_xticklabels([s.replace("_", " ") for s in LEVELS], fontsize=8)
    ax.set_ylabel("beta_out [deg]")
    ax.set_title("symmetric NACA 65-010, beta1 0" if case == "symmetric" else "cambered NACA 65-(12A10)10, stagger 33, beta1 45",
                 fontsize=10)
    ax.grid(alpha=0.3)
axs[1].legend(fontsize=7.5, loc="best")
fig.tight_layout()
fig.savefig(f"{OUT}/fig_beta_levels.png", dpi=170)

# wall Mach, medium, cambered, near the LE and the TE
try:
    data = {}
    for v in (0, 1, 2, 3):
        data[v] = list(csv.DictReader(open(f"{OUT}/mach_cambered_v{v}.csv", encoding="utf-8")))
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.3))
    n = len(data[0])
    for ax, sl, title in ((axs[0], slice(0, 7), "near the LE (first 7 blade stations)"),
                          (axs[1], slice(n - 7, n), "near the TE (last 7 blade stations)")):
        g = data[0][sl]
        m = [float(r["m"]) for r in g]
        ax.plot(m, [float(r["G_ss"]) for r in g], color="black", ls="--", marker="s", ms=3, label="general, SS (j = 0)")
        ax.plot(m, [float(r["G_ps"]) for r in g], color="black", ls=":", marker="s", ms=3, label="general, PS (j = J)")
        for v in (0, 1, 2, 3):
            d = data[v][sl]
            ax.plot(m, [float(r["M_ss"]) for r in d], color=COL[v], marker="o", ms=3, lw=1.2, label=f"{NAMES[v]}, SS")
            ax.plot(m, [float(r["M_ps"]) for r in d], color=COL[v], marker="^", ms=3, lw=0.8, ls="-.")
        ax.set_xlabel("m / c")
        ax.set_ylabel("wall Mach number")
        ax.set_title(f"medium, cambered: {title}", fontsize=10)
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_mach.png", dpi=170)
except FileNotFoundError as e:
    print("no Mach figure:", e)
print("figures done")
