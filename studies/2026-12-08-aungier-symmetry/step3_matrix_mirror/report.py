"""The matrix-mirror study PDF (reportlab).  Reads out/*.csv and the two figures."""
import csv
import sys

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

OUT, PDF = sys.argv[1], sys.argv[2]
rd = lambda n: list(csv.DictReader(open(f"{OUT}/{n}", encoding="utf-8")))
LEVELS = ["very_coarse", "coarse", "medium", "fine", "very_fine"]
summ = {r["level"]: r for r in rd("summary.csv")}
dexp = {r["level"]: r for r in rd("d_experiment.csv")}
rows = rd("rows.csv")
coef = rd("coefficients.csv")

ss = getSampleStyleSheet()
body = ParagraphStyle("b", parent=ss["BodyText"], fontName="Helvetica", fontSize=9.2, leading=12.6, alignment=TA_LEFT)
h1 = ParagraphStyle("h1", parent=ss["Title"], fontName="Helvetica-Bold", fontSize=15, leading=19, textColor=colors.HexColor("#17324d"))
h2 = ParagraphStyle("h2", parent=ss["Heading2"], fontName="Helvetica-Bold", fontSize=11.5, leading=14,
                    textColor=colors.HexColor("#17324d"), spaceBefore=8, spaceAfter=4, keepWithNext=1)
h3 = ParagraphStyle("h3", parent=body, fontName="Helvetica-Bold", fontSize=9.4, spaceBefore=6, spaceAfter=2, keepWithNext=1)
small = ParagraphStyle("s", parent=body, fontSize=8, leading=10.5, textColor=colors.HexColor("#333333"))
bullet = ParagraphStyle("bl", parent=body, leftIndent=12, bulletIndent=2)
box = ParagraphStyle("box", parent=body, backColor=colors.HexColor("#eef3f8"), borderColor=colors.HexColor("#17324d"),
                     borderWidth=0.6, borderPadding=6, spaceBefore=6, spaceAfter=8)
eq = ParagraphStyle("eq", parent=body, fontName="Courier", fontSize=8.6, leading=11.5, leftIndent=14, spaceBefore=2, spaceAfter=4)
th = ParagraphStyle("th", parent=body, fontName="Helvetica-Bold", fontSize=7.2, leading=8.6, textColor=colors.white)
P = Paragraph
B = lambda t: P(t, bullet, bulletText="•")


def table(data, widths, hl=None):
    data = [[P(c, th) for c in data[0]]] + data[1:]
    t = Table(data, colWidths=widths, repeatRows=1)
    st = [("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#17324d")),
          ("FONTNAME", (0, 1), (-1, -1), "Helvetica"), ("FONTSIZE", (0, 1), (-1, -1), 7.4),
          ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f0f4f8")]),
          ("LINEBELOW", (0, 0), (-1, -1), 0.3, colors.HexColor("#c6d0db")), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
          ("ALIGN", (1, 1), (-1, -1), "RIGHT")]
    for r in hl or []:
        st += [("BACKGROUND", (0, r), (-1, r), colors.HexColor("#fde2df")), ("FONTNAME", (0, r), (-1, r), "Helvetica-Bold")]
    t.setStyle(TableStyle(st))
    return t


def row_table(level, i, j):
    sel = [r for r in rows if r["level"] == level and int(r["i"]) == i and int(r["j"]) == j]
    sel.sort(key=lambda r: (int(r["di"]), int(r["dj"])))
    data = [["offset (di, dj)", "column node", "coefficient", "mirror partner", "defect"]]
    hl = []
    for r in sel:
        d = float(r["defect"])
        if abs(d) > 1e-9:
            hl.append(len(data))
        col = f"({r['col_i']}, {r['col_j']})" if int(r["col_j"]) >= 0 else "—"
        data.append([f"({int(r['di']):+d}, {int(r['dj']):+d})", col, f"{float(r['coef']):+.6f}", f"{float(r['mirror_coef']):+.6f}",
                     f"{d:+.2e}" if abs(d) > 1e-12 else "0"])
    return sel[0], table(data, [26 * mm, 24 * mm, 26 * mm, 26 * mm, 22 * mm], hl)


vc = summ["very_coarse"]
f, l, J = int(vc["f"]), int(vc["l"]), int(vc["n_eta"]) - 1

story = [P("TURBOlenza Day 1, step 3: which rows of the Aungier system break the symmetry", h1),
         P("Symmetric NACA 65-010 cascade · Aungier grid family very_coarse … very_fine · 2026-12-08 · "
           "study folder studies/2026-12-08-aungier-symmetry", small), Spacer(1, 6)]
story.append(P(
    "<b>Question.</b> Step 1 showed that on the same mirror-symmetric nodes the general operator gives the symmetric answer "
    "and the Aungier operator does not. The asymmetry peaked at the two transition stations. Which <i>rows</i> of the Aungier "
    "matrix are responsible, and which term in them?", body))
story.append(P(
    "<b>Answer.</b> Exactly two rows on every level, out of 1 125 (very_coarse) to 16 986 (very_fine): the periodic PDE row "
    "of the <b>LE transition</b> (f − 1, J) and that of the <b>TE transition</b> (l + 1, J). Every other row is mirror-consistent "
    "to ≤ 4.5e-14, and the coefficients A to E are mirror-symmetric. The defect sits in one term, the "
    "coefficient D = ∂A/∂η − ∂B/∂m (Aungier Eq. 5-25). Its central ∂B/∂m crosses the transition into the first or last blade "
    "station. A periodic point has two images, so it gets two D values: +D on the upper image, −D on the lower. The single "
    "PDE row stands for both images but uses the upper one only. With D taken as the mean of the two images (zero here), "
    "the linear system is symmetric to round-off (≤ 1e-12). With the lower image's D, the asymmetry flips sign exactly. "
    "The error in the row does not shrink with h, and the very_fine jump is the last blade station moving onto the rounded TE.",
    box))

story.append(P("Method", h2))
for t in [
    "Case and grids as in step 1 (NACA 65-(0A10)10, stagger 0, β<sub>1</sub> 0, exit angle 0, M<sub>1</sub> 0.3, the five standard "
    "Aungier levels, edge nodes inside). The system is assembled exactly as the solver does: build_metrics, "
    "build_coefficients, build_boundary_conditions, assemble_from_coefficients. It is assembled at a <b>uniform density</b>, so "
    "the coefficients carry only the grid's symmetry and not that of an already asymmetric density field.",
    "Mirror map M: node (i, j) → (i, J − j), ψ → 1 − ψ(i, J − j). The walls 0 and 1 swap and the periodic jump stays 1. "
    "A symmetric discrete problem has M ψ as a solution whenever ψ is one.",
    "<b>Test.</b> Solve F ψ = Q, then evaluate every row on the mirrored solution: r = F (M ψ) − Q. A row whose equation "
    "has a consistent mirror partner gives r = 0 to round-off, whatever ψ is. A row without one gives r ≠ 0. This finds the "
    "rows directly, without assuming where they are.",
    "<b>Row listing.</b> Each assembled row of the stations f − 2 … f + 1 and l − 1 … l + 2 is written as offsets (di, dj), "
    "with dj unwrapped across the periodic line: column (k, 1) seen from row (i, J) is dj = +1. Its mirror partner is row "
    "(i, J − j). A periodic PDE row is its own partner, because the periodic line maps onto itself. The row is consistent "
    "when coefficient(di, dj) = partner coefficient(di, −dj).",
    "<b>Image experiment.</b> D is changed at the two transition points only, at both images, and the system is solved again: "
    "D from the upper image (as built), D from the lower image, the mean of the two images at both rows, at the LE only, "
    "and at the TE only.",
    "Scratch driver matrix_mirror.cpp, linked against the release build of BladeGen main @ e06d17e. No repository "
    "source was changed: the experiment edits a copy of the coefficient fields in the driver.",
]:
    story.append(B(t))

story.append(P("Result 1: only two rows fail", h2))
data = [["level", "grid", "rows", "f, l", "max |r| other rows", "|r| LE row (f−1, J)", "|r| TE row (l+1, J)", "rows > 1e-10"]]
res = rd("residuals.csv")
for L in LEVELS:
    s = summ[L]
    fL, lL, JL = int(s["f"]), int(s["l"]), int(s["n_eta"]) - 1
    rle = next(float(r["abs_r"]) for r in res if r["level"] == L and int(r["i"]) == fL - 1 and int(r["j"]) == JL)
    rte = next(float(r["abs_r"]) for r in res if r["level"] == L and int(r["i"]) == lL + 1 and int(r["j"]) == JL)
    data.append([L, f"{s['n_m']}×{s['n_eta']}", s["unknowns"], f"{fL}, {lL}", f"{float(s['max_r_symmetric_rows']):.1e}",
                 f"{rle:.2e}", f"{rte:.2e}", s["n_rows_above_1e-10"]])
story.append(table(data, [19 * mm, 16 * mm, 13 * mm, 16 * mm, 24 * mm, 26 * mm, 26 * mm, 18 * mm]))
story.append(Spacer(1, 4))
story.append(KeepTogether([Image(f"{OUT}/fig_rows.png", width=180 * mm, height=180 * mm * 3.7 / 9.8),
                           P("Figure 1. The residual of every row on the mirrored solution, by station and row kind (very_coarse and "
                             "very_fine). The interior, wall, periodic-jump and standard periodic rows lie at round-off (10<super>−17</super> "
                             "… 10<super>−13</super>). The two stars are the transition rows.", small)]))

story.append(P(f"Result 2: the rows at the defect nodes (very_coarse, f = {f}, l = {l}, J = {J})", h2))
story.append(P("The assembled rows (after the far-station elimination), normalised as in the solver: the centre "
               "coefficient of Eq. 5-44 is 1, and the TE row's centre is 2A/Δη² − 2C/Δm² + 3E/(2Δm) over H. Highlighted: the "
               "entries that differ from their mirror partner. The standard periodic rows on either side are shown for comparison.",
               body))
for (i, j, title) in [(f - 2, J, f"Row ({f - 2}, {J}): station f − 2, standard periodic PDE row (inlet)"),
                      (f - 1, J, f"Row ({f - 1}, {J}): station f − 1, the LE transition row"),
                      (l + 1, J, f"Row ({l + 1}, {J}): station l + 1, the TE transition row"),
                      (l + 2, J, f"Row ({l + 2}, {J}): station l + 2, standard periodic PDE row (exit)")]:
    r0, t = row_table("very_coarse", i, j)
    story.append(KeepTogether([P(title + f" — kind '{r0['kind']}', rhs {float(r0['rhs']):.6f}", h3), t]))
story.append(Spacer(1, 4))
story.append(P(
    "In both transition rows <b>only the two η-neighbours (0, ±1) differ</b>. The m-direction entries, including the one-sided "
    "(−3, 4, −1) and (2, −5, 4, −1) differences of the TE row, are mirror-consistent. At the LE row the η weights are "
    "−0.1031 (south) and −0.1357 (north), against −0.1194 / −0.1194 on the standard row next to it. At the TE row they are "
    "−0.1148 / −0.1239. Station f's wall nodes and station l's wall nodes carry Dirichlet rows (ψ = 0 / 1), which are "
    "consistent.", body))

story.append(P("Result 3: the term — D at the two images of a periodic point", h2))
cd = lambda i, j: next(r for r in coef if r["level"] == "very_coarse" and int(r["i"]) == i and int(r["j"]) == j)
data = [["node", "station", "A", "B", "C", "D", "E", "tan β"]]
hl = []
for i in (f - 1, f, l, l + 1):
    for j in (0, 1, J - 1, J):
        r = cd(i, j)
        if i in (f - 1, l + 1) and j in (0, J):
            hl.append(len(data))
        data.append([f"({i}, {j})", r["station"], f"{float(r['A']):.3f}", f"{float(r['B']):+.3f}", f"{float(r['C']):.3f}",
                     f"{float(r['D']):+.2f}", f"{float(r['E']):+.3f}", f"{float(r['tan_beta']):+.4f}"])
story.append(table(data, [17 * mm, 32 * mm, 19 * mm, 19 * mm, 18 * mm, 21 * mm, 19 * mm, 19 * mm], hl))
story.append(P("Table. The coefficient fields at very_coarse (uniform density). A, C and E are even in j → J − j, and B and D are odd, "
               "as the mirror requires. The highlighted rows are the two images of each transition point: the same physical point, "
               "with D = ±453.33 (LE) and ±126.37 (TE). At the standard periodic stations B = D = 0.", small))
story.append(P("Where the value comes from (Coefficients.cpp:182, the header's note that the m stencil crosses the transitions):", body))
story.append(P("D(i,j) = ∂A/∂η − ∂B/∂m,   ∂B/∂m = (B(i+1,j) − B(i−1,j)) / (2Δm)   (central, over the whole range)<br/>"
               "periodic point: ∂A/∂η = (A(i,1) − A(i,J−1)) / (2Δη) = 0 (A even)<br/>"
               f"LE, image j = J:  D = −(B(f,J) − 0)/(2Δm) = −(−18.133)/(2·0.02 m) = +453.3<br/>"
               f"LE, image j = 0:  D = −(B(f,0) − 0)/(2Δm) = −(+18.133)/(0.04 m)   = −453.3<br/>"
               f"TE, image j = J:  D = −(0 − B(l,J))/(2Δm) = 5.0548/0.04 m          = +126.4", eq))
story.append(P(
    "B(f, J) is μ tan β at blade 1's pressure surface and B(f, 0) at blade 0's suction surface: mirror images, opposite slopes. "
    "So the transition point is periodic in its nodes but <b>not in D</b>. The PDE row of a periodic point is written "
    "once, at (i, J), and the (i, 0) row is the jump ψ(i, J) − ψ(i, 0) = 1. That one row therefore carries the upper image's "
    "D only. Through the ψ<sub>η</sub> term, D enters the η weights as ∓D/(2Δη H). This is the 'one image only' defect "
    "the audit suspected, now located in a single coefficient.", body))

story.append(P("Result 4: changing only that D", h2))
data = [["level", "max |ψ − Mψ| as built (upper)", "lower image", "|a_upper + a_lower|", "mean, LE row only", "mean, TE row only",
         "mean, both rows"]]
for L in LEVELS:
    d = dexp[L]
    data.append([L, f"{float(d['max_defect_upper']):.3e}", f"{float(d['max_defect_lower']):.3e}", f"{float(d['flip_residual']):.1e}",
                 f"{float(d['max_defect_le_mean_only']):.3e}", f"{float(d['max_defect_te_mean_only']):.3e}",
                 f"{float(d['max_defect_mean']):.1e}"])
story.append(table(data, [19 * mm, 30 * mm, 22 * mm, 25 * mm, 26 * mm, 26 * mm, 24 * mm]))
story.append(Spacer(1, 4))
story.append(KeepTogether([Image(f"{OUT}/fig_d.png", width=180 * mm, height=180 * mm * 3.8 / 9.8),
                           P("Figure 2. The mirror defect of ψ per station when only D at the two transition points is changed. With the "
                             "mean of the images at both rows (blue), the system is symmetric to round-off. With the lower image (dashed), "
                             "the defect is the same in size and opposite in sign (a_upper + a_lower ≤ 2.2e-12). Fixing only the TE row leaves "
                             "the LE's local defect (dotted). Fixing only the LE row leaves almost all of it, including the whole exit region "
                             "(dash-dot).", small)]))
for t in [
    "<b>Cause and effect.</b> Changing D at two nodes and nothing else turns the asymmetric system into an exactly symmetric "
    "one, and taking the other image flips it exactly. These two D values are the whole source of the asymmetry in the "
    "linear operator.",
    "<b>TE dominates.</b> The TE row's defect sets the asymmetry downstream of the TE, where β_out is measured (Fig. 2: with "
    "the TE row fixed, the exit-region defect falls from ~1e-2 to 1e-4 or less). The LE row's defect is mostly local to the "
    "nose. Exact symmetry needs both.",
]:
    story.append(B(t))

story.append(P("Result 5: why it does not converge with h, and the very_fine jump", h2))
story.append(P("The relative difference of the two η weights of a transition row is D Δη / (2A). With D ≈ |B<sub>wall</sub>|/(2Δm) and "
               "B/A = tan β S cos² β, this is approximately", body))
story.append(P("(north − south)/(north + south)  ≈  |tan β<sub>wall</sub>| · S · (Δη/Δm) / 4", eq))
data = [["level", "Δη/Δm", "x(f)/c", "tan β wall at f", "LE row: measured", "formula (approx.)", "x(l)/c", "tan β wall at l",
         "TE row: measured", "formula (approx.)"]]
for L in LEVELS:
    s = summ[L]
    fL, lL, JL = int(s["f"]), int(s["l"]), int(s["n_eta"]) - 1
    dd = rd(f"defect_{L}.csv")
    dm = float(dd[1]["m"]) - float(dd[0]["m"])
    de = 1.0 / JL
    vals = [L, f"{de / dm:.3f}"]
    for (i, iw) in ((fL - 1, fL), (lL + 1, lL)):
        rr = {(int(r["di"]), int(r["dj"])): float(r["coef"]) for r in rows if r["level"] == L and int(r["i"]) == i and int(r["j"]) == JL}
        meas = (rr[(0, 1)] - rr[(0, -1)]) / (rr[(0, 1)] + rr[(0, -1)])
        cw = next(r for r in coef if r["level"] == L and int(r["i"]) == iw and int(r["j"]) == 0)
        pred = abs(float(cw["tan_beta"])) * float(cw["S"]) * (de / dm) / 4
        vals += [f"{float(dd[iw]['m']):.4f}", f"{float(cw['tan_beta']):+.4f}", f"{meas:.4f}", f"{pred:.4f}"]
    data.append(vals)
story.append(table(data, [17 * mm, 13 * mm, 15 * mm, 18 * mm, 19 * mm, 15 * mm, 15 * mm, 18 * mm, 19 * mm, 15 * mm], [5]))
story.append(P("Measured = the assembled row's (0, +1) and (0, −1) weights. 'Formula' within 3 % (cos² β and the exact H are dropped). "
               "x/c = the station's m/c: the blade runs 0 … 1.", small))
for t in [
    "Δη/Δm is the same, ≈ 1.8, on every standard level (n_eta and n_m are refined together), so <b>the row error is O(1) in h</b>. "
    "It depends only on the wall slope at the first and last blade stations. This is why step 1 found a bias that does "
    "not shrink: 13–14 % TE speed imbalance on four levels.",
    "At the LE the first blade station moves toward the round nose as h falls, tan β<sub>wall</sub> grows (0.31 → 0.73), and the "
    "LE row's defect <b>grows</b> with refinement (0.137 → 0.327).",
    "At the TE the last blade station is on the straight flank up to medium (x/c 0.98 … 0.99, tan β = −0.085). On fine (x/c 0.993) it "
    "touches the start of the TE circle (−0.091), and on very_fine (x/c 0.995) it is on the circle (−0.341). The TE row's "
    "defect jumps from 0.04 to 0.15. This is the very_fine jump, β_out 0.88° → 2.11°, found in step 1. Step 4 of the plan "
    "(β_out against the transition stations' geometry) is answered by this table.",
]:
    story.append(B(t))

story.append(P("Consequence for the fix (Day 2)", h2))
for t in [
    "The defect is two coefficient values per grid, in Coefficients.cpp (D at the periodic transition points). It is not "
    "in the matrix assembly, the boundary relations or the stencil weights. The one-sided m differences of the TE row are "
    "mirror-consistent and are not the cause.",
    "A minimal, testable fix: at a periodic transition point, take D as the mean of its two images. That is zero for any "
    "mirror-symmetric passage, and it is the periodic value in general, because a periodic point must have one coefficient set. "
    "In the uniform-density linear system this restores symmetry to round-off on all five levels.",
    "Not yet shown: that the full solver (density loop + Kutta loop) then gives β_out = 0, and what the fix does to the "
    "reference case (NACA 65-(12A10)10, β<sub>1</sub> 45°). Both need the change in Coefficients.cpp on a local branch, "
    "plus a test: the symmetric case at β_out = 0 to ~1e-10, as the H-grid test already checks.",
    "Before choosing, ask whether Aungier defines D at the transition points (Ch. 5, Eqs. 5-25 and 5-40 … 5-50). "
    "If the book is silent, the mean is our choice and must be recorded as such. The aungier-reference agent can check this.",
]:
    story.append(B(t))

story.append(P("Not verified", h2))
for t in [
    "The test uses a uniform density. The converged solver's density field is itself asymmetric (it comes from the "
    "asymmetric ψ), so in the full solver the asymmetry is the D defect amplified by the density loop. Its size there was "
    "not measured.",
    "One symmetric case only (thickness 10 %, stagger 0, edge nodes inside). The 'touching' layout and non-zero stagger "
    "(where the mirror is no longer a symmetry) are not covered.",
    "The proposed mean-of-images fix was tested on the linear system only, by editing a copy of the coefficients in the "
    "driver. It is not a code change and was not run through the solver.",
    "Aungier's book was not consulted for this step: no claim is made about whether D at the transitions is the book's "
    "prescription or the port's.",
]:
    story.append(B(t))

doc = SimpleDocTemplate(PDF, pagesize=A4, leftMargin=15 * mm, rightMargin=15 * mm, topMargin=14 * mm, bottomMargin=14 * mm,
                        title="TURBOlenza Day 1 step 3: the rows that break the symmetry", author="")
doc.build(story)
print("written", PDF)
