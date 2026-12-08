"""The general curvilinear solver PDF (reportlab): how TURBOlenza's general operator is built, and how it handles the
coefficients that the Aungier operator differentiates."""
import csv
import sys

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import Image, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

OUT, PDF = sys.argv[1], sys.argv[2]
LEVELS = ["very_coarse", "coarse", "medium", "fine", "very_fine"]
rows = list(csv.DictReader(open(f"{OUT}/day2.csv", encoding="utf-8")))
cv = list(csv.DictReader(open(f"{OUT}/cv_very_coarse.csv", encoding="utf-8")))


def get(case, level, v):
    for r in rows:
        if r["case"] == case and r["level"] == level and r["variant"] == str(v):
            if r.get("beta_out") not in (None, "") and not r["beta_out"].startswith("ERROR"):
                return r
    return None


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
code = lambda t: f"<font face='Courier'>{t}</font>"


def table(data, widths, wrap=True, align_right=False):
    head = [[P(c, th) for c in data[0]]]
    rest = [[P(c, td) if wrap else c for c in r] for r in data[1:]]
    t = Table(head + rest, colWidths=widths, repeatRows=1)
    st = [("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#17324d")),
          ("FONTNAME", (0, 1), (-1, -1), "Helvetica"), ("FONTSIZE", (0, 1), (-1, -1), 7.4),
          ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f0f4f8")]),
          ("LINEBELOW", (0, 0), (-1, -1), 0.3, colors.HexColor("#c6d0db")), ("VALIGN", (0, 0), (-1, -1), "MIDDLE")]
    if align_right:
        st.append(("ALIGN", (1, 1), (-1, -1), "RIGHT"))
    t.setStyle(TableStyle(st))
    return t


story = [P("TURBOlenza's general curvilinear solver: how it is built", h1),
         P("GeneralMesh · GeneralOperator · GeneralSolver · GeneralAdapter (BladeGen src/turbolenza, v1.0.6, HEAD e06d17e) · "
           "with the coefficient treatment compared to the Aungier operator · 2026-12-08", small), Spacer(1, 6)]
story.append(P(
    "<b>In one paragraph.</b> The general solver solves the same stream-function equation as the Aungier solver: continuity "
    "on a stream sheet, zero absolute vorticity, density from the isentropic relations, the Kutta condition by wall speeds. "
    "It is written in <b>conservation (flux) form</b> on <b>any structured multi-block mesh</b>, in conformal coordinates. "
    "It is not a port of v1. Its residual at a node is the outward flux through a dual control volume around the node: "
    "from cell centroid to edge midpoint to the next centroid. Its coefficients are face values (κ = 1/(ρb) averaged over "
    "the two nodes of a face, metrics from the face's own geometry). It <b>never differentiates a coefficient</b>: "
    "Aungier's D = A<sub>η</sub> − B<sub>m</sub> and E = C<sub>m</sub> − B<sub>η</sub> do not exist in it. Periodic and "
    "interface nodes are merged into node classes with one unknown and one control volume that spans all images. At an "
    "H-grid transition a <b>closure face</b> closes the gap between the two images, so the discrete metric identities "
    "(GCL) hold to round-off everywhere. This is why it gives the exact symmetric answer on the nodes where the Aungier "
    "operator gives 0.9 to 2.1°.", box))

story.append(P("1  Files and entry points", h2))
files = [["file", "role"],
         [code("GeneralMesh.hpp/.cpp"), "the mesh: blocks, face segments (Blade, Inlet, Outlet, Periodic, Interface, Dirichlet), "
          "connections (periodic image ±1 or interface 0, index maps), LE/TE tags; validate_mesh (right-handed cells, every face "
          "node on a segment, connections consistent)"],
         [code("GeneralOperator.hpp/.cpp"), "node classes, nodal differences, metrics, control volumes and faces, assemble "
          "(sparse system), expand, residual, gradient (velocity), rotation_source, gcl_residual"],
         [code("GeneralSolver.hpp/.cpp"), "solve_general: density passes, Kutta correction, optional exit-mesh rebuild, stop tests "
          "(the Aungier solver's order, so the two compare pass by pass)"],
         [code("GeneralAdapter.cpp"), "mesh_from_grid: an Aungier grid as one block, 8 segments, 2 periodic connections, 4 tags"],
         [code("MeshFormat.cpp"), "the text mesh format (docs/turbolenza/mesh_format.md), for meshes from other generators"],
         [code("tests/turbolenza/test_general_*.cpp"), "nine-point table, metric identities, manufactured solutions on single, "
          "turned, O and H-grid blocks, refusals, cascade and solver tests"]]
story.append(table(files, [48 * mm, 126 * mm]))

story.append(P("2  The equation, from continuity to the flux form", h2))
story.append(P(
    "On a stream sheet of revolution, with meridional length m, radius r(m) and thickness b(m), use the conformal "
    "coordinates x = ∫dm/r and y = θ. Then ds² = r²(dx² + dy²), so angles in (x, y) are the physical flow angles. "
    "(Aungier 2003 §5.2, Eqs. 5-1, 5-2, 5-9; a planar cascade is r = c<sub>ref</sub>.)", body))
for t in ["continuity ∂<sub>m</sub>(rρbW<sub>m</sub>) + ∂<sub>θ</sub>(ρbW<sub>θ</sub>) = 0 is satisfied by Ψ with "
          "Ψ<sub>θ</sub> = rρbW<sub>m</sub>, Ψ<sub>m</sub> = −ρbW<sub>θ</sub>; Ψ = mdot′ψ, ψ = 0 on blade 0 and +1 per pitch (Eqs. 5-16, 5-17, 5-29);",
          "zero absolute vorticity normal to the sheet (Eq. 5-11) becomes, with κ = 1/(ρb):<br/>"
          "∂<sub>x</sub>(κΨ<sub>x</sub>) + ∂<sub>y</sub>(κΨ<sub>y</sub>) = ω d(r²)/dx,   W<sub>m</sub> = (κ/r)Ψ<sub>y</sub>, "
          "W<sub>θ</sub> = −(κ/r)Ψ<sub>x</sub>;",
          "on a block x(ζ, η), y(ζ, η) (computational coordinates = node indices) this is the divergence form<br/>"
          "∂<sub>ζ</sub>(K11Ψ<sub>ζ</sub> + K12Ψ<sub>η</sub>) + ∂<sub>η</sub>(K12Ψ<sub>ζ</sub> + K22Ψ<sub>η</sub>) = J f,<br/>"
          "J = x<sub>ζ</sub>y<sub>η</sub> − x<sub>η</sub>y<sub>ζ</sub>, K = (κ/J)[[x<sub>η</sub>² + y<sub>η</sub>², "
          "−(x<sub>ζ</sub>x<sub>η</sub> + y<sub>ζ</sub>y<sub>η</sub>)], [·, x<sub>ζ</sub>² + y<sub>ζ</sub>²]], f = ω d(r²)/dx."]:
    story.append(B(t))
story.append(P(
    "<b>Link to Aungier.</b> On Aungier's map, y = θ<sub>0</sub>(m) + ηΘ(m) with (m, η) computational, S = rΘ and "
    "T = tanβ, mdot′κJg<super>ab</super> = [[C, −B], [−B, A]] with A, B, C exactly Eqs. 5-22 to 5-24. The flux form is then", body))
story.append(P("∂<sub>m</sub>(Cψ<sub>m</sub> − Bψ<sub>η</sub>) + ∂<sub>η</sub>(Aψ<sub>η</sub> − Bψ<sub>m</sub>) = 2Sω sinφ   (Eq. 5-20)", eq))
story.append(P(
    "Differentiating the products out gives Aungier's expanded form Aψ<sub>ηη</sub> − 2Bψ<sub>mη</sub> + Cψ<sub>mm</sub> + "
    "(A<sub>η</sub> − B<sub>m</sub>)ψ<sub>η</sub> + (C<sub>m</sub> − B<sub>η</sub>)ψ<sub>m</sub>, i.e. D and E. The two "
    "forms are the same equation where A, B, C are smooth. They differ in the discrete form exactly where the coefficients "
    "are not smooth: at the grid kinks of the leading and trailing edges.", body))

story.append(P("3  Node classes: periodic and interface nodes as one unknown", h2))
story.append(P(
    "Each connection pairs node k of one segment with node k (or end − k) of another, with an image count (+1/−1 periodic, "
    "0 interface). A union-find with offsets merges all paired nodes into classes: ψ(node) = u(class) + images(node), "
    "θ(node) = θ(representative) + images·pitch. Each class gets one relation:", body))
for t in ["<b>Fixed</b>: a blade wall, ψ = blade index (Eqs. 5-27, 5-28), or a Dirichlet value (verification). A class that "
          "touches two walls of different ψ is refused;",
          "<b>FlowAngle</b>: an inlet or outlet node, (y<sub>η</sub> − T<sub>f</sub>x<sub>η</sub>)ψ<sub>ζ</sub> + "
          "(T<sub>f</sub>x<sub>ζ</sub> − y<sub>ζ</sub>)ψ<sub>η</sub> = 0 with T<sub>f</sub> = tanβ<sub>f</sub> "
          "(Ψ<sub>x</sub> + T<sub>f</sub>Ψ<sub>y</sub> = 0, times J). On Aungier's aligned grid it reduces to ψ<sub>m</sub> = 0, Eq. 5-33;",
          "<b>Pde</b>: every other class, the flux balance of its control volume (§4), source = the members' (Jf) weighted "
          "½ per block face they lie on."]:
    story.append(B(t))
story.append(P(
    "On Aungier's grid the two images (i, 0) and (i, J) of a periodic station form one class. The Aungier operator "
    "instead keeps both as unknowns, writes the PDE at (i, J) and the jump ψ(i, J) − ψ(i, 0) = 1 at (i, 0), and "
    "eliminates the ghost (i, J + 1) by periodicity.", body))

story.append(P("4  The discretization: dual control volumes and face fluxes", h2))
story.append(P(
    "The control volume of a class collects, for every member, the quarter of every cell incident to it (in that member's "
    "block, shifted into the representative's frame by the member's images). Its boundary runs counterclockwise from cell "
    "centroid to edge midpoint to the next centroid. The two half-edges on the edge toward one neighbour Q make one face, "
    "from centroid C1 to centroid C2, with d = Q − P and t = C2 − C1. The outward flux through it is", body))
story.append(P("F = κ<sub>f</sub> ( |t|² Δψ − (d·t) Δψ<sub>t</sub> ) / (d × t),   Δψ = ψ<sub>Q</sub> − ψ<sub>P</sub>,  "
               "Δψ<sub>t</sub> = ψ(C2) − ψ(C1),  κ<sub>f</sub> = (κ<sub>P</sub> + κ<sub>Q</sub>)/2", eq))
story.append(P(
    "ψ(C) is the mean of the cell's four corners. Σ F over the faces = (Jf)<sub>P</sub>. For a node with four neighbours in "
    "its own block this is the nine-point stencil P: −(p<sub>E</sub> + p<sub>W</sub> + p<sub>N</sub> + p<sub>S</sub>), E: "
    "p<sub>E</sub> + c<sub>N</sub> − c<sub>S</sub>, …, NE: c<sub>E</sub> + c<sub>N</sub>, … with p = K<sub>nn</sub> and "
    "c = K<sub>nt</sub>/4 of each face (the test 'the nine-point table of the flux form, derived again'). Every face is "
    "computed from the same nodes from both sides, so the fluxes telescope: the scheme is conservative across blocks and "
    "across the periodic cut. Each assembled row is divided by its own diagonal (the analogue of Aungier's division by −H), "
    "which changes the conditioning, not the solution.", body))

story.append(P("4.1  How the coefficients are handled (the Day 2 question)", h3))
coef = [["", "Aungier operator", "general operator"],
        ["what is stored", "nodal A, B, C (Eqs. 5-22..24) and their derivatives D, E (Eqs. 5-25, 26)",
         "nodal κ = mdot′/(ρb) only; the metric part of K is geometry"],
        ["metric terms", "tanβ, S from the analytic wall curves and the side lines, differenced in runs (Metrics.cpp)",
         "from the node coordinates: d and t of each face, so K<sub>nn</sub> = |t|²/(d×t), K<sub>nt</sub> = −(d·t)/(d×t)"],
        ["density / thickness", "inside A, B, C at the node; ∂(1/ρ)/∂m and ∂(1/ρ)/∂η enter through D, E",
         "κ<sub>f</sub> = mean of the face's two nodes: the change of ρ is a difference of face fluxes"],
        ["derivatives of coefficients", "finite differences of A, B, C: wrapped central in η on periodic stations, "
                                        "one-sided in η at walls, central in m everywhere (crosses the edges)",
         "none; the divergence theorem over the control volume replaces them"],
        ["periodic transition point", "one row at (i, J) with D, E of that image only: the defect of step 3",
         "one control volume of both images plus a closure face (§5); both walls enter, each in its own half"],
        ["mixed term ψ<sub>mη</sub>", "explicit −2Bψ<sub>mη</sub>; one-sided in m at the transition rows",
         "the tangential difference Δψ<sub>t</sub> of each face (K12)"],
        ["consistency checks", "none at the transitions", "GCL residual (Σ outward normals) = 0 to round-off at every class; "
                                                         "uniform flow exact"]]
story.append(table(coef, [32 * mm, 70 * mm, 72 * mm]))

story.append(P("5  The transition control volume and the closure face", h2))
le = [r for r in cv if r["station"] == cv[0]["station"]]
te = [r for r in cv if r["station"] != cv[0]["station"]]
story.append(P(
    "On Aungier's H-grid the first and last blade stations lie inside the blade. The two images of the last inlet station "
    "therefore meet different nodes: the suction wall node (f, 0) and the pressure wall node (f, J) one pitch down, a blade "
    "thickness h<sub>f</sub> apart. The two half-edges toward them end at different midpoints, so the union of quarter cells "
    "leaves a gap. The operator closes it with one closure face from the last centroid of one member to the first of the "
    "other, toward Q* = mean of the two wall nodes, with ψ(Q*) the mean of the two wall values (GeneralOperator.cpp 348-490). "
    f"On the cambered very_coarse grid each transition class has {len(le)} faces at the LE and {len(te)} at the TE, one of them "
    "a closure face. Its GCL residual is "
    f"{max(abs(float(r['gcl_x'])) for r in cv):.1e} / {max(abs(float(r['gcl_y'])) for r in cv):.1e}.", body))
story.append(Image(f"{OUT}/fig_cv.png", width=176 * mm, height=176 * mm * 5.0 / 11.0))
story.append(P(
    "The control volume of the two transition classes, drawn with the operator's own rule from the grid nodes (lower image "
    "shifted up one pitch). Orange and blue: the quarter cells of the two members. Yellow: the area added by the closure face. "
    "Without the closure face (commit 0ede48c) the GCL failed there by h<sub>f</sub>/2 and the manufactured-solution orders "
    "were 0.99 (sharp edge) and 0.57 (round edge); with it they are 2.00 and 1.00.", small))
fdata = [["station", "face", "closure", "neighbours", "d = Q − P", "t = C2 − C1", "K_nn", "K_nt"]]
for r in cv:
    fdata.append([r["station"], r["face"], "yes" if r["closure"] == "1" else "", r["n_neighbours"],
                  f"({float(r['x_n']):+.4f}, {float(r['y_n']):+.4f})", f"({float(r['x_t']):+.4f}, {float(r['y_t']):+.4f})",
                  f"{float(r['G_nn']):.4f}", f"{float(r['G_nt']):+.4f}"])
story.append(table(fdata, [16 * mm, 12 * mm, 15 * mm, 18 * mm, 36 * mm, 36 * mm, 18 * mm, 18 * mm], wrap=False, align_right=True))
story.append(P("The faces of the LE (station f − 1) and TE (station l + 1) transition classes, cambered very_coarse, from "
               "cv_very_coarse.csv. The closure face has two neighbours, the two wall nodes.", small))

story.append(P("6  Nodal differences, boundary rows and velocities", h2))
story.append(P(
    "Nodal derivatives are needed for the flow-angle rows, the velocity recovery, the rotation source and the Kutta "
    "geometry, not for the PDE. They are central (Q<sub>+</sub> − Q<sub>−</sub>)/2 when both neighbours exist, otherwise "
    "second-order one-sided (−3P + 4Q<sub>1</sub> − Q<sub>2</sub>)/2 into the block (Aungier Eqs. 5-40 to 5-43). Along a "
    "boundary face a difference <b>never crosses between a wall node and a non-wall node</b>: this is Aungier's run rule "
    "(Metrics.hpp), applied by the function <i>compatible</i> (GeneralOperator.cpp 293-303). Across periodic and interface "
    "connections the neighbour is the node on the other side, with θ and ψ shifted by its images.", body))
story.append(P("ψ<sub>x</sub> = (y<sub>η</sub>ψ<sub>ζ</sub> − y<sub>ζ</sub>ψ<sub>η</sub>)/J,  ψ<sub>y</sub> = (x<sub>ζ</sub>ψ<sub>η</sub> − "
               "x<sub>η</sub>ψ<sub>ζ</sub>)/J,  W<sub>m</sub> = mdot′ψ<sub>y</sub>/(ρbr),  W<sub>θ</sub> = −mdot′ψ<sub>x</sub>/(ρbr)", eq))
story.append(P("Each class takes its representative's velocity, so the two images of a periodic node agree (Eqs. 5-30 to 5-32).", body))

story.append(P("7  The solve: density and Kutta loops", h2))
for t in ["pass n: κ = mdot′/(ρ<sub>n</sub>b) at every node → assemble → SparseLU or PARDISO → ψ → W → static state from "
          "rothalpy (Eos.hpp) → ρ<sub>target</sub>, M → ρ<sub>n+1</sub> by the same relaxation as the Aungier solver;",
          "M ≥ 1 anywhere stops the run (no transonic extension), as in the Aungier solver;",
          "Kutta (Aungier 2003 Eq. 5-34): equal speeds at the SS and PS trailing-edge tags; correction of tanβ<sub>out</sub> by Aungier "
          "2000 Eqs. 13-57 and 13-59 written for a general mesh: wall difference W<sub>+</sub> − W<sub>−</sub>, the m distance to "
          "the upstream wall neighbour, cosβ from the wall's nodal tangent, the TE passage width, and the mean outlet "
          "W<sub>m</sub> from a trapezoidal integral over θ;",
          "β<sub>out</sub> enters as the outlet's T<sub>f</sub>; optionally (exit_mesh) the mesh is rebuilt at each new angle, like "
          "Aungier's rebuild_exit. The node count, the inlet and outlet nodes and the TE tags must not change;",
          "stop tests: those of Convergence.hpp (density and velocity change, and ε<sub>K</sub> for the Kutta loop) on one pass, then "
          "one more evaluation is reported, as in the Aungier solver."]:
    story.append(B(t))

story.append(P("8  Verification evidence", h2))
ver = [["check", "result", "source"],
       ["nine-point table of the flux form", "re-derived and matched", "test_general_operator: 'the nine-point table…'"],
       ["metric identities, uniform flow", "GCL ≤ 1e-15 at every class; uniform flow exact", "'discrete metric identities…'"],
       ["manufactured solutions, single / turned / O blocks", "observed second order", "test_general_operator [mms]"],
       ["MMS on Aungier's H-grid layout", "ψ order 2.00 (zero thickness, sharp, bump), 1.00 round edge; GCL ≤ 1e-15 at transitions",
        "'manufactured solution on Aungier's H-grid layout…'"],
       ["Aungier's own transition rows, same MMS", "first order sharp, about ½ round (independent review of 0ede48c)", "GeneralOperator.hpp 66-70"],
       ["symmetric NACA 65-010 (Day 1 step 1)", "β<sub>out</sub> ≤ 9e-12° on all levels, from 0 and ±1°", "same_nodes study"],
       ["symmetric case through Day 2", "|β<sub>out</sub>| ≤ 1.1e-8° on all five levels (tolerances 1e-9)", "day2.csv"]]
story.append(table(ver, [52 * mm, 70 * mm, 52 * mm]))
story.append(Spacer(1, 4))
data = [["level", "symmetric G", "cambered G", "cambered Aungier today (v0)", "cambered Aungier one-sided (v2)"]]
for lv in LEVELS:
    s0, c0, c2 = get("symmetric", lv, 0), get("cambered", lv, 0), get("cambered", lv, 2)
    if not (s0 or c0):
        continue
    data.append([lv.replace("_", " "), f"{float(s0['G_beta']):+.1e}" if s0 else "-", f"{float(c0['G_beta']):.3f}" if c0 else "-",
                 f"{float(c0['beta_out']):.3f}" if c0 else "-", f"{float(c2['beta_out']):.3f}" if c2 else "-"])
story.append(table(data, [24 * mm, 28 * mm, 28 * mm, 46 * mm, 46 * mm], wrap=False, align_right=True))
story.append(P("β<sub>out</sub> [deg] of the general operator (G) on the Aungier nodes, Kutta loop with the exit rebuilt. "
               "The cambered answer still drops by 0.5 to 0.8° per level, so it is not grid-converged.", small))

story.append(P("9  Known limits", h2))
for t in ["At a round leading edge (blade thickness ~ √h at the first blade station) the scheme is first order in ψ, and the "
          "velocity next to the edge does not converge in the max norm (MMS: 3.6e-2 at N = 160). This likely explains much of "
          "the cambered level drift and the 0.1 to 0.16 LE Mach difference to the Aungier operator at the first blade "
          "station. Not studied here.",
          "Where the closure face's chord lies upstream of a round nose, its flux surface cuts a sliver of the nose (at most "
          "Δx/2), documented in the header with edge offsets of ±0.45Δx.",
          "Subsonic only (M ≥ 1 stops), the wall-speed Kutta form only (Eq. 13-58 not implemented), no boundary-layer coupling "
          "in this solver.",
          "Singular vertices (one neighbour on more than two half-edges) are refused; O-H or C meshes with them need another "
          "rule."]:
    story.append(B(t))
story.append(P("10  Not verified in this document", h2))
for t in ["The descriptions are read from the source and its header comments at e06d17e; the tests quoted were not re-run here "
          "(their numbers are those recorded in the test file).",
          "The equivalence 'general operator = expanded form with both images' kink terms' is an interpretation of the "
          "control volume, not a derived identity.",
          "No comparison with experiment or another code; both TURBOlenza operators are only verified on constructed cases."]:
    story.append(B(t))


def footer(c, d):
    c.saveState()
    c.setFont("Helvetica", 7.5)
    c.setFillColor(colors.HexColor("#666666"))
    c.drawString(18 * mm, 10 * mm, "TURBOlenza general curvilinear solver · implementation notes · BladeGen e06d17e")
    c.drawRightString(192 * mm, 10 * mm, f"page {d.page}")
    c.restoreState()


SimpleDocTemplate(PDF, pagesize=A4, leftMargin=17 * mm, rightMargin=17 * mm, topMargin=15 * mm, bottomMargin=16 * mm,
                  title="TURBOlenza general curvilinear solver: implementation").build(story, onFirstPage=footer, onLaterPages=footer)
print("wrote", PDF)
