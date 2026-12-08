# 2026-12-08 · Aungier grid family: the symmetric-section defect

**Question.** Why does the Aungier grid family give β_out ≠ 0 on a symmetric section at zero incidence (exact answer:
0)? The designer gives 1.508 / 1.306 / 0.976 / 0.883 / 2.106° on very_coarse … very_fine. The ENIGMAgrid H-grid gives 0.

**Case.** NACA 65-(0A10)10 Kovach–Sandercock (the designer's NACA 65 with C_l0 = 0, t/c 0.10). Stagger 0, solidity 1,
chord 0.5 m, β1 0°, M1 0.3, inviscid. Grid family Aungier, standard levels, edge nodes inside.

## Findings

| Step | Result | Report |
|------|--------|--------|
| 1. Same nodes, both operators | The Aungier grid is mirror-symmetric to 1.7e-15. On the same nodes the general operator gives β_out ≤ 9e-12° and returns to 0 from ±1°. The Aungier operator gives 0.88–2.11°. At a fixed exit angle of 0° its TE wall speeds are 13–14 % apart (36 % on very_fine). The asymmetry peaks at the first exit station and the last inlet station. | `reports/TURBOlenza_day1_step1_same_nodes.pdf` |
| 2. Grid mirror check | Answered within step 1: the grid is symmetric. | — |
| 3. Mirror test of the assembled matrix | Of 1 125 … 16 986 rows, only two break the mirror on every level: the periodic LE transition row (f−1, J) and the periodic TE transition row (l+1, J). Cause: D = ∂A/∂η − ∂B/∂m (Eq. 5-25), whose central ∂B/∂m crosses into the first or last blade station. The transition point's two images get ±D. The single PDE row uses the upper one only, so its two η weights differ. With D at the mean of the two images, the linear system is symmetric to ≤ 1e-12. With the lower image's D, the asymmetry flips exactly. The TE row dominates. The row error is ≈ \|tan β_wall\|·S·(Δη/Δm)/4, which is O(1) in h. The very_fine jump: station l moves onto the TE circle (tan β −0.085 → −0.341). | `reports/TURBOlenza_day1_step3_matrix_rows.pdf` |
| 4. Mechanism vs level | Answered within step 3 (Result 5). | — |
| Day 2. The m-derivative at the transitions, full solver | Five variants of ∂B/∂m (in D) and ∂C/∂m (in E), through the density and Kutta loops, on the symmetric case and on the cambered NACA 65-(12A10)10 (stagger 33°, β1 45°, M1 0.5), against the general operator on the same nodes. **v2, one-sided into the periodic run at the two periodic transition points only**, gives β_out < 1e-9° on every symmetric level (Kutta 32 passes instead of 174–383). On the cambered case it is the closest to the general operator on every level (−0.35 to −0.59°; today −0.42 to −1.30°). The mean of the two images is exact only for a symmetric blade at zero incidence; on the cambered case it is the furthest off (−1.79 to −2.74°). One-sided along the whole station (v3) or everywhere (v4) drops the jump of B across the grid kink, which the expanded form needs to stay conservative: +2 to +5° or sonic. | `reports/TURBOlenza_day2_one_sided_transitions.pdf` |
| General solver notes | How the general curvilinear operator is built (flux form, node classes, dual control volumes, closure face, nodal differences, solve loop, verification). It forms no D or E: its transition control volume takes half a cell from each image. | `reports/TURBOlenza_general_curvilinear_solver.pdf` |

Not yet done: the change in the repository (an option departing from v1, with tests), a manufactured-solution order test of
the Aungier transition rows with v2, and a check of Aungier (2003, Ch. 5) for D and E at the transition points. The cambered
case is not grid-converged by either operator (0.5–0.8° per level).

## Layout

```
step1_same_nodes/     same_nodes.cpp (driver), build.cmd, run.cmd, figures.py, report.py, out/ (CSV, PNG, run.log)
step3_matrix_mirror/  matrix_mirror.cpp (driver), build.cmd, run.cmd, figures.py, report.py, out/ (CSV, PNG, run.log)
day2_one_sided/       day2.cpp (driver), Coefficients_patched.cpp (variants 0..4), dump_cv.cpp, build*.cmd, run*.cmd,
                      figures_day2.py, figures_general.py, report_day2.py, report_general.py, out/ (CSV, PNG), run.log
reports/              the four PDFs
make_manifest.py      writes / checks MANIFEST.json (code version, tools, sha256 of every file)
MANIFEST.json
```

## Reproduce

Each step, from its folder (Windows, VS 18 BuildTools, the `bladegen` conda env, a release build of BladeGen in
`build/windows-msvc-release`):

```
build.cmd                       compiles the driver against the release libraries (paths inside)
run.cmd out                     writes out/*.csv (step 1 ~6.5 min, step 3 ~5 s)
python figures.py out           out/fig_*.png from the CSVs only
python report.py out <file.pdf>
python ..\make_manifest.py --check
```

The drivers change no repository source. Step 3's D experiment edits a copy of the coefficient fields inside the driver.
Day 2 compiles a patched copy of `src/turbolenza/Coefficients.cpp` into its driver; with static libraries the linker then
takes `build_coefficients` from that copy instead of the library (v0 reproduces step 1 to all printed digits). Day 2 run
~25 min; then `build_dump.cmd`, `run_dump.cmd out very_coarse`, `python figures_day2.py out`, `python figures_general.py out`,
`python report_day2.py out <pdf>`, `python report_general.py out <pdf>`.
