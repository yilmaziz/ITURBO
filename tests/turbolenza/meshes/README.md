# Test meshes (turbolenza.mesh files)

## naca65_star20_nobl.turbolenza.mesh.json

- **What it is.** ENIGMAgrid's 20-block star (OH-type) grid of the NACA 65-(12A10)10 Kovach cascade: stagger 33°, chord 0.5 m, pitch 0.5 m (solidity 1). It is a byte-identical copy of a scratch export made on 2026-12-09.
- **Source.** ENIGMAgrid feat-smoother-multiblock @ cc980e4 plus `topology/oh.cpp` and `oh.hpp` @ 29885b5, built with g++ 16.1 `-O2 -ffp-contract=off`. It is not a merged ENIGMAgrid topology.
- **Grid.**
  - Elliptically smoothed. No boundary-layer clustering.
  - The axial faces are 0.375 c from the LE and the TE.
  - The periodic lines carry no blade wall.
- **Size.** 6100 cells, 6832 block nodes, 6050 unknowns of the general operator.
- **Quality.** Max skewness 0.404, min scaled Jacobian 0.805.
- **Coordinates** (planar cascade, mesh_format.md section 1).
  - r = 0.5 m and b = 1 at every node.
  - m′ = x / 0.5 and θ = y / 0.5, so the pitch in θ is 1 rad.
  - The LE point is (0, 0). The TE point is (0.83867, 0.54464) in (m′, θ).
- **Tags.**
  - Both leading tags are on `le_l_side` (0, 5).
  - Both trailing tags are on `te_nose` (0, 28), the exact point of the round TE. The Kutta condition therefore needs a `KuttaPoint` other than `Tags`.
  - The exporter's variant `_te1` has the trailing tags one wall node off the TE, at `te_nose` (0, 29) and (0, 27). `KuttaPoint{WallNodesUpstream, 1}` on this file reproduces it bit for bit (`test_general_kutta_point.cpp`).
- **Exporter's smoke runs.** These are not a validation.
  - Fixed exit angle 17.92°: 108 passes, max M 0.952. `test_case_mesh_file.cpp` reproduces this.
  - `_te1` with the Kutta condition: β_out 20.30°.
