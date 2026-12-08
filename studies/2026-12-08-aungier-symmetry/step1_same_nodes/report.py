"""The same-nodes study PDF (reportlab): reads out/same_nodes.csv and the two figures."""
import csv
import sys

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import Image, KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

OUT, PDF = sys.argv[1], sys.argv[2]
LEVELS = ["very_coarse", "coarse", "medium", "fine", "very_fine"]
rows = {r["level"]: r for r in csv.DictReader(open(f"{OUT}/same_nodes.csv", encoding="utf-8"))}
F = lambda l, k: float(rows[l][k])

ss = getSampleStyleSheet()
body = ParagraphStyle("b", parent=ss["BodyText"], fontName="Helvetica", fontSize=9.2, leading=12.6, alignment=TA_LEFT)
h1 = ParagraphStyle("h1", parent=ss["Title"], fontName="Helvetica-Bold", fontSize=15, leading=19, textColor=colors.HexColor("#17324d"))
h2 = ParagraphStyle("h2", parent=ss["Heading2"], fontName="Helvetica-Bold", fontSize=11.5, leading=14,
                    textColor=colors.HexColor("#17324d"), spaceBefore=8, spaceAfter=4, keepWithNext=1)
small = ParagraphStyle("s", parent=body, fontSize=8, leading=10.5, textColor=colors.HexColor("#333333"))
bullet = ParagraphStyle("bl", parent=body, leftIndent=12, bulletIndent=2)
box = ParagraphStyle("box", parent=body, backColor=colors.HexColor("#eef3f8"), borderColor=colors.HexColor("#17324d"),
                     borderWidth=0.6, borderPadding=6, spaceBefore=6, spaceAfter=8)
P = Paragraph


def B(t):
    return P(t, bullet, bulletText="•")


def table(data, widths):
    t = Table(data, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#17324d")), ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"), ("FONTNAME", (0, 1), (-1, -1), "Helvetica"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.4), ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f0f4f8")]),
        ("LINEBELOW", (0, 0), (-1, -1), 0.3, colors.HexColor("#c6d0db")), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT")]))
    return t


lv = [l for l in LEVELS if l in rows]
imb = lambda l, p: 100 * (F(l, p + "_Wss") - F(l, p + "_Wps")) / (0.5 * (F(l, p + "_Wss") + F(l, p + "_Wps")))
story = [P("TURBOlenza Day 1, step 1: the Aungier grid's nodes solved by both operators", h1),
         P("Symmetric NACA 65-010 cascade · Aungier grid family very_coarse … very_fine · 2026-12-08", small), Spacer(1, 6)]

story.append(P(
    "<b>Question.</b> The Aungier grid family gives a non-zero discharge angle on a symmetric section at zero incidence "
    "(the exact answer is β_out = 0). The error does not converge as the grid is refined: 1.51°, 1.31°, 0.98°, 0.88° and then "
    "2.11° on very_fine. The ENIGMAgrid H-grid, solved by the general operator, gives 0°. Is the fault in the Aungier "
    "<i>grid</i> or in the Aungier <i>discretization</i>? Step 1 separates the two by solving the Aungier grid's own nodes "
    "with both operators.", body))

story.append(P(
    "<b>Answer.</b> The fault is in the Aungier discretization. The grid is not at fault. On every level the Aungier grid is "
    "mirror-symmetric to round-off (≤ 1.7e-15). On exactly these nodes the general operator returns β_out = 0 to round-off "
    "(≤ 9e-12°) and converges back to 0 from +1° and −1° starts. On the same nodes the Aungier operator returns 0.88–2.11°. "
    "At a fixed symmetric angle of 0° it gives TE wall speeds 13–36 % apart. Its mirror defect is largest at the "
    "<b>first exit station after the TE</b> on all five levels, with a second peak at the last inlet station before the LE: "
    "the two transition stations, where a periodic line meets the blade.", box))

story.append(P("Set-up", h2))
for t in [
    "Section: NACA 65-(0A10)10, Kovach–Sandercock thickness (the designer's NACA 65 with C<sub>l0</sub> = 0), "
    "R<sub>LE</sub> 0.00687 c, R<sub>TE</sub> 0.008 c. Cascade: stagger 0°, solidity 1, chord 0.5 m. Flow: β<sub>1</sub> 0°, "
    "M<sub>1</sub> 0.3, inviscid. These are the settings of the user's designer runs.",
    "Grids: the standard Aungier levels from build_case (grid family Aungier, edge nodes inside), built at the "
    "symmetric exit angle 0°. Each operator is given the same Grid object. The general operator receives it through "
    "mesh_from_grid, where general node i + n<sub>m</sub>·j is Aungier node (i, j).",
    "Runs on each level, all on the same nodes:",
]:
    story.append(B(t))
for t in [
    "<b>A_case</b>: run_case with the designer settings (tolerance 1e-5). This reproduces the user's table to all four "
    "printed digits.",
    "<b>A_K</b>: the Aungier coupled Kutta loop (exit extension rebuilt at each β_out), tolerances 1e-9.",
    "<b>A_F</b>: the Aungier solver at the fixed angle 0° (no Kutta). Its TE wall-speed imbalance and the mirror "
    "defect of ψ.",
    "<b>G_F</b>: the general operator at the fixed angle 0°: the same quantities.",
    "<b>G_K</b>: the general operator with the Kutta loop and the exit rebuilt exactly as in Aungier's loop "
    "(exit_mesh = rebuild_exit), started from 0°, +1° and −1°. A fourth run starts from +1° on the fixed mesh.",
]:
    story.append(P(t, ParagraphStyle("b2", parent=bullet, leftIndent=26, bulletIndent=16), bulletText="–"))
story.append(B("Mirror checks (stagger 0, so the mirror is y → P − y about the passage mid line, j → J − j):<br/>"
               "grid: |m(i,j) − m(i,J−j)| and |y(i,j) + y(i,J−j) − 2y<sub>mid</sub>|;<br/>"
               "solution: max<sub>j</sub> |ψ(i,j) + ψ(i,J−j) − ψ(i,0) − ψ(i,J)| / |ψ(i,J) − ψ(i,0)| per station i."))
story.append(B("Driver: a scratch program linked against the release build of BladeGen main @ e06d17e "
               "(no repository file changed, nothing committed or pushed)."))

story.append(P("Results", h2))
hs = ParagraphStyle("th", parent=body, fontName="Helvetica-Bold", fontSize=7.2, leading=8.6, textColor=colors.white)
data = [[P(t, hs) for t in ["level", "grid", "grid mirror |dy|", "A_case β [°]", "A_K β [°]", "G_K β from 0 [°]",
         "G_K β from ±1 [°]", "A_F ΔW/W<sub>mean</sub>", "G_F ΔW/W<sub>mean</sub>", "worst A_F station"]]]
for l in lv:
    r = rows[l]
    data.append([l, f"{r['n_m']}×{r['n_eta']}", f"{F(l, 'grid_mirror_dy'):.1e}", f"{F(l, 'A_case_beta'):.4f}",
                 f"{F(l, 'A_K_beta'):.4f}", f"{F(l, 'G_K0_beta'):.1e}",
                 f"±{max(abs(F(l, 'G_Kp1_beta')), abs(F(l, 'G_Km1_beta'))):.1e}", f"{imb(l, 'A_F'):.1f} %",
                 f"{imb(l, 'G_F'):.0f} %", f"{r['A_F_psi_mirror_i']} (TE+1)" if int(r['A_F_psi_mirror_i']) == int(r['last_i']) + 1
                 else r['A_F_psi_mirror_i']])
story.append(table(data, [17 * mm, 14 * mm, 17 * mm, 17 * mm, 16 * mm, 19 * mm, 19 * mm, 16 * mm, 15 * mm, 22 * mm]))
story.append(P("Table 1. ΔW/W<sub>mean</sub> = (W_SS − W_PS) / mean, at the two TE nodes of the Kutta condition at the fixed angle 0°. "
               "'TE+1' is the first exit station, last_blade_i + 1. G_K from ±1° stops at the Kutta tolerance (1e-9). "
               "Its β is antisymmetric in the start, +1.19e-8° and −1.19e-8° on very_coarse.", small))

story.append(KeepTogether([Spacer(1, 6), Image(f"{OUT}/fig_beta.png", width=180 * mm, height=180 * mm * 3.8 / 9.6),
                           P("Figure 1. (a) β_out of the two operators on the same Aungier nodes. (b) The TE wall-speed imbalance "
                             "at the fixed symmetric angle 0°. Exactly zero for the general operator (W_SS = W_PS to all "
                             "printed digits), 13–14 % for the Aungier operator on four levels and 36 % on very_fine.",
                             small)]))
story.append(KeepTogether([Spacer(1, 6), Image(f"{OUT}/fig_mirror.png", width=180 * mm, height=180 * mm * 4.0 / 9.6),
                           P("Figure 2. Where the asymmetry sits: the mirror defect of ψ per station at the fixed angle 0°. "
                             "Aungier operator, five levels (red), against the general operator (blue, round-off). "
                             "The maximum is always the first exit station after the TE (filled dot). A second peak sits at "
                             "the last inlet station before the LE (open square). Between the two, the defect is spread across "
                             "the field.", small)]))

story.append(P("Observations", h2))
for t in [
    "<b>The grid is symmetric.</b> Every node mirrors onto its partner to ≤ 1.7e-15 (m exactly). The first and last "
    "blade stations, whose two wall nodes lie on different blades one pitch apart, mirror as well. Step 2 of the plan (the "
    "grid mirror check) is therefore answered with this run. The fault cannot come from node positions.",
    "<b>The general operator on these nodes is exactly symmetric.</b> The ψ mirror defect is ≤ 1.4e-13 and the TE wall "
    "speeds are equal to all printed digits. β_out stays at ≤ 9e-12° from a 0° start and returns to 0 from ±1° (antisymmetric "
    "to 1e-10 of the start). This holds with the exit rebuilt as in Aungier's loop and on the fixed mesh. "
    "The user's H-grid result therefore does not depend on the H-grid: the general operator is symmetric on the "
    "Aungier nodes too.",
    "<b>The Aungier operator breaks the symmetry already without the Kutta loop.</b> At a fixed angle of 0° its TE wall "
    "speeds differ by 13–14 % (very_fine 36 %). The Kutta loop then turns the exit until they match, which produces the "
    "spurious β_out. A_K matches A_case to 1e-4°, so the iterative error is not the cause either.",
    "<b>The error is O(1), not O(h).</b> The imbalance does not shrink from very_coarse to fine and jumps on "
    "very_fine. This points to a local inconsistency that does not converge with h: a stencil that is wrong by a "
    "finite amount at a few rows. A truncation error spread over the field would shrink with refinement.",
    "<b>Where:</b> the ψ mirror defect peaks at the first exit station after the TE on all five levels, with a "
    "secondary peak at the last inlet station before the LE. These are the two transition stations, where a "
    "periodic line meets the blade. The audit hypothesis (periodic rows at the transitions built from one image "
    "only) fits this picture, but step 1 does not prove it. Step 3 tests it.",
    "Side note, not a symmetry issue: the general operator's TE speed at the fixed angle grows with refinement "
    "(102.8 → 110.4 m/s). This is the resolution of the rounded TE, and it belongs to the Day 5 grid-convergence work.",
]:
    story.append(B(t))

story.append(P("Consequence and next step", h2))
for t in [
    "The defect is in the Aungier discretization (Discretization.cpp, BoundaryConditions.cpp, MatrixAssembly.cpp), "
    "localised at the transition stations. The general operator, used on either mesh, is clear of it.",
    "<b>Step 3 (next):</b> assemble the Aungier matrix of the symmetric case, apply the mirror permutation "
    "(i, j) → (i, J − j), and list the rows that do not map onto their mirror rows, by station and row type (interior, "
    "wall, periodic, transition, inlet, outlet). Expected: only the periodic and transition rows of the stations "
    "first_blade_i − 1 and last_blade_i + 1.",
    "For the paper: until the fix, results should be reported from the general operator only, on the H-grid or on "
    "the Aungier nodes. The Aungier operator then stays as the v1 reference with this defect stated.",
]:
    story.append(B(t))

story.append(P("Not verified", h2))
for t in [
    "Only one symmetric case was run (M1 0.3, one thickness, stagger 0). Compressibility at higher M1 and other "
    "thicknesses were not checked, nor was the edge-nodes 'touching' layout.",
    "The location is inferred from the ψ field, not from the matrix rows. It shows where the defect is largest, "
    "which is not necessarily where it is created. Step 3 is the direct test.",
    "Why very_fine jumps (36 %) is not explained. A guess: the thickness at its transition stations, which is step 4.",
]:
    story.append(B(t))

doc = SimpleDocTemplate(PDF, pagesize=A4, leftMargin=15 * mm, rightMargin=15 * mm, topMargin=14 * mm, bottomMargin=14 * mm,
                        title="TURBOlenza Day 1 step 1: same nodes, two operators", author="")
doc.build(story)
print("written", PDF)
