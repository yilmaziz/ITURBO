"""The Day 2 PDF (reportlab): the m-derivative of B and C at the periodic transition points."""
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
rows = list(csv.DictReader(open(f"{OUT}/day2.csv", encoding="utf-8")))


def get(case, level, v):
    for r in rows:
        if r["case"] == case and r["level"] == level and r["variant"] == str(v):
            return r
    return None


def ok(r):
    return r is not None and r.get("beta_out") not in (None, "") and not str(r.get("beta_out", "")).startswith("ERROR")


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
eq = ParagraphStyle("eq", parent=body, fontName="Courier", fontSize=8.4, leading=11.2, leftIndent=14, spaceBefore=2, spaceAfter=4)
th = ParagraphStyle("th", parent=body, fontName="Helvetica-Bold", fontSize=7.2, leading=8.6, textColor=colors.white)
td = ParagraphStyle("td", parent=body, fontSize=7.4, leading=9.0)
P = Paragraph
B = lambda t: P(t, bullet, bulletText="•")


def table(data, widths, hl=None, wrap=False):
    head = [[P(c, th) for c in data[0]]]
    rest = [[P(c, td) if wrap and isinstance(c, str) else c for c in r] for r in data[1:]]
    t = Table(head + rest, colWidths=widths, repeatRows=1)
    st = [("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#17324d")),
          ("FONTNAME", (0, 1), (-1, -1), "Helvetica"), ("FONTSIZE", (0, 1), (-1, -1), 7.4),
          ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f0f4f8")]),
          ("LINEBELOW", (0, 0), (-1, -1), 0.3, colors.HexColor("#c6d0db")), ("VALIGN", (0, 0), (-1, -1), "MIDDLE")]
    if not wrap:
        st.append(("ALIGN", (1, 1), (-1, -1), "RIGHT"))
    for r in hl or []:
        st += [("BACKGROUND", (0, r), (-1, r), colors.HexColor("#dcebf7")), ("FONTNAME", (0, r), (-1, r), "Helvetica-Bold")]
    t.setStyle(TableStyle(st))
    return t


def fmt_beta(r, digits=3):
    if not ok(r):
        return "sonic"
    return f"{float(r['beta_out']):+.{digits}f}"


def tiny(r):
    if not ok(r):
        return "sonic"
    x = float(r["beta_out"])
    return "< 1e-9" if abs(x) < 5e-10 else f"{x:+.1e}"


# ---------------------------------------------------------------- numbers used in the text
cvc = get("cambered", "very_coarse", 0)
dm_c = float(cvc["dm"])
Bfm2, Bfm1, Bf0, BfJ = (float(cvc[k]) for k in ("B_fm2_J", "B_fm1_J", "B_f_0", "B_f_J"))
Bext = 2 * Bfm1 - Bfm2
jump_ps = (BfJ - Bext) / (2 * dm_c)
jump_ss = (Bf0 - Bext) / (2 * dm_c)
jump_mean = (0.5 * (Bf0 + BfJ) - Bext) / (2 * dm_c)
Bl0, BlJ, Blp1, Blp2 = (float(cvc[k]) for k in ("B_l_0", "B_l_J", "B_lp1_J", "B_lp2_J"))
Bext_te = 2 * Blp1 - Blp2


def gap(case, level, v):
    r = get(case, level, v)
    return float(r["beta_out"]) - float(r["G_beta"]) if ok(r) else None


cam_levels = [lv for lv in LEVELS if ok(get("cambered", lv, 0))]
sym_levels = [lv for lv in LEVELS if ok(get("symmetric", lv, 0))]
max_sym_g = max(abs(float(get("symmetric", lv, 0)["G_beta"])) for lv in sym_levels)
max_sym_v2 = max(abs(float(get("symmetric", lv, 2)["beta_out"])) for lv in sym_levels)
gaps = {v: [gap("cambered", lv, v) for lv in cam_levels] for v in range(4)}


def rng(v):
    g = [x for x in gaps[v] if x is not None]
    return f"{min(g):+.2f} to {max(g):+.2f}°"


story = [P("TURBOlenza Day 2: the m-derivative of B and C at the periodic transition points", h1),
         P("One-sided differences against the mean of the two images, through the full solver, on a symmetric and a cambered "
           "staggered cascade · 2026-12-08 · study folder studies/2026-12-08-aungier-symmetry/day2_one_sided", small),
         Spacer(1, 6)]
story.append(P(
    "<b>Question.</b> Step 3 traced the asymmetry of the Aungier solver to the coefficient D = ∂A/∂η − ∂B/∂m at the two periodic "
    "transition points (f − 1 and l + 1). Its central ∂B/∂m reaches the first or last blade station, so the point gets "
    "two values, one per image, and the row uses one of them. The mean of the two images makes the symmetric case exact, but it "
    "need not be right for a cambered, staggered blade. Is a one-sided m-difference, inside the periodic run, the right "
    "repair? And how does the general curvilinear solver handle the same coefficients?", body))
story.append(P(
    f"<b>Answer.</b> Yes: the one-sided difference at the two periodic transition points (variant <b>v2</b>), applied to "
    f"∂B/∂m in D and ∂C/∂m in E, is the repair. "
    f"(1) On the symmetric NACA 65-010 it gives β<sub>out</sub> = 0 on all five levels (|β<sub>out</sub>| < 1e-9°, the resolution of the run's CSV; the general operator gives up to {max_sym_g:.1e}° at the same tolerance, "
    f"against 0.88 to 2.11° today), the Kutta loop converges in 32 passes instead of 174 to 383, and the wall Mach "
    f"numbers are those of the mean variant. "
    f"(2) On the cambered NACA 65-(12A10)10 at stagger 33°, β<sub>1</sub> = 45°, v2 is the variant closest to the general "
    f"operator on every level ({rng(2)} from it, against {rng(0)} today and {rng(1)} for the mean of images). "
    f"(3) The mean of images is exact only when the two wall slopes at the edge average to the periodic line's slope, which a "
    f"symmetric blade at zero incidence does and a cambered blade does not: your doubt is confirmed by the numbers. "
    f"(4) One-sided differences anywhere else (v3: the whole transition station; v4: Aungier's runs at every point) are "
    f"wrong. They drop the jump of B across the grid kink, which the non-conservative form needs to stay conservative. v3 "
    f"moves β<sub>out</sub> by +2 to +5° (more on finer grids, sonic on very_fine), and v4 drives a blade wall node sonic on every cambered level. "
    f"(5) The general solver forms no D or E at all: it differences the fluxes, and its transition control volume takes half a "
    f"cell from each image and closes the gap with a closure face. A separate PDF describes it.", box))

# ---------------------------------------------------------------- 1. the defect
story.append(P("1  The defect, and where the code is", h2))
story.append(P(
    "BladeGen <font face='Courier'>src/turbolenza/Coefficients.cpp</font>, <font face='Courier'>build_coefficients</font>, "
    "lines 182-183 (v1 <font face='Courier'>_d_dm</font>), evaluate at every node:", body))
story.append(P("D = d_deta_at(A) − d_dm_at(B),   E = d_dm_at(C) − d_deta_at(B)      (Aungier Eqs. 5-25, 5-26)", eq))
story.append(P(
    "<font face='Courier'>d_dm_at</font> is one stencil over the whole m range: central inside, one-sided only at i = 0 and "
    "i = N. <font face='Courier'>d_deta_at</font> is already careful: wrapped central on the periodic stations (both images get "
    "the same value), one-sided at the blade walls. The metrics (<font face='Courier'>Metrics.cpp</font>, "
    "<font face='Courier'>m_runs</font>, <font face='Courier'>d_dm_runs</font>) are careful too: tanβ of the side lines and "
    "walls is differenced in three runs, inlet periodic 0 … f−1, blade f … l, exit periodic l+1 … N, "
    "and <i>no stencil crosses a transition</i>. The coefficient derivatives are the one place that does not follow that "
    "rule, and along the η = 0 and η = J lines the transition is where the periodic line ends and a blade wall begins.", body))
story.append(P(
    "The PDE row of a periodic point is written once, at (i, J); the row at (i, 0) is the jump ψ(i, J) − ψ(i, 0) = 1. So the "
    "LE transition row uses D(f−1, J), whose ∂B/∂m takes B on the <i>pressure</i> wall node (f, J); its other image "
    "(f−1, 0) would take B on the <i>suction</i> wall node (f, 0). The same at the TE with (l, J) and (l, 0). "
    "In the compressible run E is two-valued as well: C = mdotS/ρ is single-valued in S but ρ(f, 0) ≠ ρ(f, J). Any fix "
    "must treat ∂C/∂m too.", body))

# ---------------------------------------------------------------- 2. analysis
story.append(P("2  Analysis of the one-sided coefficient difference", h2))
story.append(P("2.1  What the central difference computes at f − 1", h3))
story.append(P(
    "Along j = J the samples of B belong to two different curves: B<sub>per</sub>(m) on the inlet periodic line for i ≤ f − 1, "
    "and B<sub>PS</sub>(m) on the pressure wall for i ≥ f. Write B<sub>ext</sub>(m<sub>f</sub>) for the periodic line "
    "continued one step. Taylor expansion of the central difference gives", body))
story.append(P("[B(f,J) − B(f−2,J)] / 2Δm = B'<sub>per</sub>(m<sub>f−1</sub>) + [B<sub>PS</sub>(m<sub>f</sub>) − "
               "B<sub>ext</sub>(m<sub>f</sub>)] / 2Δm + O(Δm²)", eq))
story.append(P(
    "The second term is a jump, not a derivative: it is O(1) in the data and grows like 1/Δm, which is why the step 3 defect "
    "does not shrink with the grid. On the other image the jump is to the suction wall, B<sub>SS</sub>(m<sub>f</sub>). "
    f"Numbers, cambered very_coarse (Δm = {dm_c:.4f}): B(f−2, J) = {Bfm2:.2f}, B(f−1, J) = {Bfm1:.2f}, so "
    f"B<sub>ext</sub>(f) ≈ 2B(f−1) − B(f−2) = {Bext:.2f}; the walls have B(f, J) = {BfJ:.2f} (PS) and B(f, 0) = {Bf0:.2f} (SS). "
    f"The jump terms are {jump_ps:+.0f} (PS image) and {jump_ss:+.0f} (SS image). B'<sub>per</sub> itself is only a few tens.", body))
story.append(P("2.2  The mean of the two images", h3))
story.append(P(
    "Averaging the two images gives the jump [½(B<sub>SS</sub> + B<sub>PS</sub>)(m<sub>f</sub>) − B<sub>ext</sub>(m<sub>f</sub>)] / 2Δm. "
    "It vanishes when the mean of the two wall values at the first blade station equals the periodic line continued, "
    "that is when the mean wall slope at the edge matches the slope of the side line arriving there. A symmetric blade at "
    "β<sub>1</sub> = 0 does this exactly: B<sub>SS</sub> = −B<sub>PS</sub> and B<sub>per</sub> = 0, so the mean is zero to "
    f"round-off. A cambered blade at incidence does not: here the mean jump is {jump_mean:+.0f}, still O(1/Δm). "
    "The mean removes the asymmetry between the images but keeps an inconsistent term, of the size of the incidence "
    "and the camber at the edge. At the TE the same holds with the exit deviation "
    f"(B(l, 0) = {Bl0:.2f}, B(l, J) = {BlJ:.2f}, against the exit periodic line continued back, {Bext_te:.2f}). "
    "So the mean is not a fix for the later non-symmetric, staggered blades. The run confirms this: it moves the cambered "
    "β<sub>out</sub> furthest from the general operator (§3).", body))
story.append(P("2.3  The one-sided difference inside the periodic run", h3))
story.append(P(
    "At the LE transition the backward difference, and at the TE transition the forward one, use only periodic-line samples:", body))
story.append(P("∂F/∂m (f−1) = [3F(f−1) − 4F(f−2) + F(f−3)] / 2Δm = F'<sub>per</sub> − (Δm²/3) F'''<sub>per</sub> + …<br/>"
               "∂F/∂m (l+1) = [−3F(l+1) + 4F(l+2) − F(l+3)] / 2Δm = F'<sub>per</sub> − (Δm²/3) F'''<sub>per</sub> + …,"
               "   F = B, C", eq))
story.append(P(
    "It is second order, single-valued (B and C agree on the two images of a periodic station, because ρ does and the side "
    "lines are one pitch apart), and it is the same rule the metrics already apply to tanβ. It is also the rule the "
    "TE transition row already applies to ψ<sub>m</sub> and ψ<sub>mm</sub> (forward one-sided, Discretization.cpp), and "
    "both transition rows apply to the mixed term. So v2 makes the coefficients consistent with the rest of the row. "
    "Its error constant is twice that of a central difference on a smooth function. The periodic lines are smooth, "
    "so this is a small, ordinary truncation error, unlike the jump it replaces.", body))
story.append(P("2.4  Why only at the two periodic points, and not along the whole station", h3))
story.append(P(
    "The same kink exists on every η line. tanβ = (1 − η) tanβ<sub>0</sub> + η tanβ<sub>1</sub> (Eq. 5-3) jumps between f − 1 "
    "and f at every j, because both boundaries change from side line to wall there. At an interior point the jump has one "
    "value. It is part of the equation: the expanded form Aψ<sub>ηη</sub> − 2Bψ<sub>mη</sub> + Cψ<sub>mm</sub> + "
    "Dψ<sub>η</sub> + Eψ<sub>m</sub> = 0 is the flux form ∂<sub>m</sub>(Cψ<sub>m</sub> − Bψ<sub>η</sub>) + "
    "∂<sub>η</sub>(Aψ<sub>η</sub> − Bψ<sub>m</sub>) = 0 differentiated out. Across a kink, ∂B/∂m contains a jump, and its "
    "central difference spread over f − 1 and f is what keeps the m-flux continuous through the kink. Removing it there "
    "(v3 at the transition stations, v4 at f − 1, f, l, l + 1 everywhere) breaks the flux balance at the edge. The runs show this: "
    "v4 drives a suction wall node sonic (M 1.04 to 1.34, or T <= 0) on every cambered level and on the symmetric very_fine grid, and "
    "v3 shifts the cambered β<sub>out</sub> by +2 to +5° from the general operator, more on finer grids, raises the LE Mach error, and goes sonic on very_fine. "
    "Only at the two periodic points does the jump have two values that a single row cannot both carry. That is where the "
    "one-sided rule belongs. In a strict sense v2 also drops the kink term at those two points: the expanded form has no "
    "exact way to keep two different jumps in one row. The conservative way is the general operator's control volume "
    "(§4 and the separate PDF). v2 is the best expanded-form choice measured here, not a proven-exact one.", body))

# ---------------------------------------------------------------- 3. results
story.append(P("3  Results through the full solver (density and Kutta loops)", h2))
story.append(P(
    "Patched copy of Coefficients.cpp linked into a driver against the v1.0.6 release libraries (the repository is "
    "unchanged). Tolerances 10<super>−9</super> on density and Kutta, relaxation 0.5; the general operator on the same "
    "nodes, Kutta loop with the exit rebuilt like Aungier's. v0 reproduces step 1 to all printed digits (1.507916°).", small))
story.append(P("Variants: v0 today (own image) · v1 mean of the two images at the periodic transition points · v2 one-sided into "
               "the periodic run at those points · v3 one-sided at the transition stations f − 1, l + 1 for every j · v4 Aungier's "
               "runs at every point (one-sided at f − 1, f, l, l + 1).", small))
story.append(P("3.1  Symmetric NACA 65-010, stagger 0, β<sub>1</sub> = 0, M<sub>1</sub> = 0.3 (exact answer β<sub>out</sub> = 0)", h3))
data = [["level", "v0 today", "v1 mean", "v2 one-sided", "v3", "v4", "general", "passes v0 / v2"]]
for lv in sym_levels:
    rr = [get("symmetric", lv, v) for v in range(5)]
    data.append([lv.replace("_", " ")] + [fmt_beta(r, 4) if v == 0 else tiny(r) for v, r in enumerate(rr)]
                + [f"{float(rr[0]['G_beta']):+.1e}", f"{rr[0]['passes']} / {rr[2]['passes']}"])
story.append(table(data, [20 * mm, 18 * mm, 18 * mm, 20 * mm, 18 * mm, 20 * mm, 18 * mm, 24 * mm]))
story.append(Spacer(1, 4))
story.append(P("3.2  Cambered NACA 65-(12A10)10, stagger 33°, solidity 1, β<sub>1</sub> = 45°, M<sub>1</sub> = 0.5", h3))
data = [["level", "general", "v0 today", "v1 mean", "v2 one-sided", "v3", "v4", "v0 − G", "v1 − G", "v2 − G"]]
for lv in cam_levels:
    rr = [get("cambered", lv, v) for v in range(5)]
    data.append([lv.replace("_", " "), f"{float(rr[0]['G_beta']):.3f}"] + [fmt_beta(r) for r in rr]
                + [f"{gap('cambered', lv, v):+.3f}" for v in (0, 1, 2)])
story.append(table(data, [19 * mm, 14 * mm, 15 * mm, 15 * mm, 17 * mm, 15 * mm, 18 * mm, 13 * mm, 13 * mm, 13 * mm]))
story.append(P(
    "β<sub>out</sub> in degrees. G = general operator. On every level v2 is the closest of the expanded-form variants, and its "
    "sequence is monotone (v0 is not: very_fine rises again, the TE-circle station of step 3). Its distance to G does not shrink "
    "(−0.35 to −0.59°), so the two operators keep a separate difference elsewhere. Both "
    "operators still drift by about 0.5 to 0.8° per level: the cambered case is not converged in the grid by either. "
    "That drift is a separate question (the round LE is first order in both, see the general PDF) and is not caused by D.", small))
cam_m = [lv for lv in cam_levels]
data = [["level", "LE |ΔM| v0", "v1", "v2", "v3", "TE |ΔM| v0", "v1", "v2", "v3"]]
for lv in cam_m:
    rr = [get("cambered", lv, v) for v in range(4)]
    data.append([lv.replace("_", " ")] + [f"{float(r['dM_le']):.3f}" if ok(r) else "-" for r in rr]
                + [f"{float(r['dM_te']):.3f}" if ok(r) else "-" for r in rr])
story.append(Spacer(1, 3))
story.append(table(data, [20 * mm] + [17 * mm] * 8))
story.append(P(
    "Largest wall Mach difference to the general operator on the first three and the last three blade stations. The LE value "
    "sits at the first blade station's pressure wall node for every variant; D does not decide it. v3 doubles it.", small))
story.append(Image(f"{OUT}/fig_beta_levels.png", width=175 * mm, height=175 * mm * 4.3 / 11))
story.append(Image(f"{OUT}/fig_mach.png", width=175 * mm, height=175 * mm * 4.3 / 11))
story.append(P(
    "Medium level, cambered blade. Solid lines with circles: suction side; dash-dot with triangles: pressure side. v1 and v2 "
    "differ from v0 near the edges only; v3 moves the whole LE region.", small))

# ---------------------------------------------------------------- 4. difference to the general solver
story.append(P("4  The difference to the general curvilinear solver", h2))
story.append(P(
    "The general operator (GeneralOperator.cpp) solves the same equation in flux form on any structured multi-block mesh, "
    "and on Aungier's grid it reduces to the matrix [[C, −B], [−B, A]] of Eqs. 5-22 to 5-24 (its header derives this). "
    "It handles the coefficients differently in four ways:", body))
diff = [["", "Aungier operator (Discretization.cpp, Coefficients.cpp)", "General operator (GeneralOperator.cpp)"],
        ["form", "expanded: Aψ<sub>ηη</sub> − 2Bψ<sub>mη</sub> + Cψ<sub>mm</sub> + Dψ<sub>η</sub> + Eψ<sub>m</sub>",
         "flux: ∂<sub>ζ</sub>(K11ψ<sub>ζ</sub> + K12ψ<sub>η</sub>) + ∂<sub>η</sub>(K12ψ<sub>ζ</sub> + K22ψ<sub>η</sub>) = Jf"],
        ["coefficient derivatives", "D, E formed by finite differences of A, B, C at the nodes (the defect)",
         "none: the coefficient's change appears as the difference of face fluxes"],
        ["coefficient values", "nodal A, B, C from analytic wall slopes (tanβ, runs) and nodal ρ",
         "face values: κ<sub>f</sub> = mean of the two nodes, metrics from the face's own geometry (d = Q − P, t = C2 − C1)"],
        ["periodic transition point", "one row at (i, J); D, E of the J image only",
         "one control volume of both images: a half cell from each, joined by a closure face to the mean of the two wall nodes"],
        ["metric identities (GCL)", "not exact at the transitions (the coefficients come from different curves)",
         "exact to round-off at every class (closed polygon); uniform flow is an exact discrete solution"],
        ["differences of ψ, x, y for the boundary rows and velocities", "Aungier's runs (no stencil across a transition)",
         "the same rule: nodal differences never cross a wall / non-wall change along a face"]]
story.append(table(diff, [30 * mm, 68 * mm, 76 * mm], wrap=True))
story.append(Spacer(1, 3))
story.append(P(
    "In expanded-form terms the general operator keeps the kink of <i>both</i> images at the transition point. Each half "
    "cell balances its own m-flux with its own wall, and the closure face closes the gap. That is why it is exact on the "
    "symmetric case and needs no special rule. It is neither v0 (one image), nor v1 (mean of the coefficient with one "
    "ψ<sub>η</sub>), nor v2 (one-sided). v2 is the expanded form's closest equivalent: it stops the stencil at the "
    "transition, as the general operator's nodal differences do, and leaves the jump to the PDE rows of the interior "
    "and blade points, where it is single-valued.", body))

# ---------------------------------------------------------------- 5. the change
story.append(P("5  The proposed change (not applied to the repository)", h2))
story.append(P(
    "In <font face='Courier'>build_coefficients</font>, for the m-derivatives of B (in D) and C (in E) at the two periodic "
    "transition points only, both images:", body))
story.append(P(
    "if ((j == 0 || j == J) &amp;&amp; i == f − 1)  ∂F/∂m = (3F(i) − 4F(i−1) + F(i−2)) / 2Δm<br/>"
    "if ((j == 0 || j == J) &amp;&amp; i == l + 1)  ∂F/∂m = (−3F(i) + 4F(i+1) − F(i+2)) / 2Δm<br/>"
    "otherwise unchanged (d_dm_at)", eq))
story.append(B("It needs f ≥ 3 and three exit periodic stations. Both already hold: Discretization.cpp refuses fewer "
               "than three inlet and four exit stations."))
story.append(B("It departs from v1. <font face='Courier'>test_coefficients.cpp</font> pins D and E to v1 at 10<super>−15</super>, "
               "and the solver regressions (run summaries, ±references) will move. Like the other departures from v1 "
               "(edge_nodes, kutta_form, the stream sheet), it should be an option documented in PORT.md, with v1 kept for the "
               "bit-for-bit tests. Whether it should be the default is your decision."))
story.append(B("New tests that can fail. (1) The symmetric case: β<sub>out</sub> = 0 to about 10<super>−9</super>° and the step 3 "
               "mirror residual ≤ 10<super>−12</super> on every row. (2) D(f−1, 0) = D(f−1, J) and E likewise on a cambered "
               "grid. (3) A manufactured solution on Aungier's layout (the general operator's test has one), to measure the "
               "order of the transition rows with and without the change."))

story.append(P("6  Not verified", h2))
for t in [
    "Aungier's book was not consulted for D and E at the transition points. Whether the book defines them (and how v1 chose the "
    "central difference) is open; the aungier-reference agent can check before the change is adopted.",
    "No manufactured-solution order test of the Aungier transition rows with v2; the claim that it is the best expanded-form "
    "choice rests on the symmetric exactness and the distance to the general operator, which is itself only first order at "
    "a round LE.",
    "The cambered case is not grid-converged by either operator (0.5 to 0.8° per level), so 'closest to the general operator' "
    "is a comparison of two unconverged answers.",
    "Only inviscid, planar, stationary runs; the viscous coupling, stream sheets and rotation were not run with the change.",
    "The fix was compiled into a scratch driver (static-library symbol override), not built and tested in the repository."]:
    story.append(B(t))
story.append(P("Reproduce: day2_one_sided/build.cmd, run.cmd out; python figures_day2.py out; python report_day2.py out &lt;pdf&gt;. "
               "Sources: day2.cpp, Coefficients_patched.cpp (variants 0 to 4 in dm_variant), out/day2.csv.", small))


def footer(c, d):
    c.saveState()
    c.setFont("Helvetica", 7.5)
    c.setFillColor(colors.HexColor("#666666"))
    c.drawString(18 * mm, 10 * mm, "TURBOlenza Day 2 · one-sided transition differences · scratch study, repository unchanged")
    c.drawRightString(192 * mm, 10 * mm, f"page {d.page}")
    c.restoreState()


SimpleDocTemplate(PDF, pagesize=A4, leftMargin=17 * mm, rightMargin=17 * mm, topMargin=15 * mm, bottomMargin=16 * mm,
                  title="TURBOlenza Day 2: one-sided coefficient differences at the transitions").build(
    story, onFirstPage=footer, onLaterPages=footer)
print("wrote", PDF)
