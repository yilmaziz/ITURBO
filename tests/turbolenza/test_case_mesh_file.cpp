// GridFamily::MeshFile (Case.hpp): build_case reads a turbolenza.mesh file, derives the geometry from its edge tags and
// resolves the Kutta point; run_case solves on the fixed mesh with the general solver.  The mesh is ENIGMAgrid's
// 20-block star grid of the NACA 65-(12A10)10 Kovach cascade (tests/turbolenza/meshes/README.md): chord 0.5 m,
// pitch 0.5 m, stagger 33 deg, the blade a closed wall inside the passage, no wall on the periodic segments.
//
// Checks against independent numbers: the chord, pitch and stagger against the exporter's README (LE (0, 0), TE
// (0.83867, 0.54464) in (m', theta), r = 0.5 m); the mass flow against rho1 W1 cos(beta1) s of the inlet state; the
// solve's own balance (inlet and outlet mass-flow errors); the surfaces from x/c 0 to 1 against the chord; the
// Kutta nodes against KuttaPoint's definition.  Settings the family does not support are refused.
#include "CascadeFixture.hpp"

#include "turbolenza/Case.hpp"
#include "turbolenza/MeshStudy.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <filesystem>
#include <string>

using namespace BladeGen::Turbolenza;

namespace {

const std::string kMesh = std::string(BLADEGEN_SOURCE_DIR) + "/tests/turbolenza/meshes/naca65_star20_nobl.turbolenza.mesh.json";
constexpr double kDeg = 3.141592653589793 / 180.0;

CaseSettings star(SolverMode mode)
{
    CaseSettings s;
    s.case_name = "star";
    s.grid_family = GridFamily::MeshFile;
    s.mesh_file = kMesh;
    s.solver_mode = mode;
    s.inlet_mach = 0.65;
    s.inlet_flow_angle_deg = 45.0;
    s.measure_runtime = false;
    s.density_relaxation = 0.3;
    s.kutta_relaxation = 0.3;
    if (mode == SolverMode::FixedExit) s.fixed_exit_angle_deg = 17.92;
    s.kutta_point.kind = KuttaPointKind::WallNodesUpstream;
    s.kutta_point.wall_nodes = 1;
    return s;
}

}  // namespace

TEST_CASE("case mesh file: the geometry, the inlet state and the Kutta nodes come from the file", "[turbolenza][case][meshfile]")
{
    const Case c = build_case(star(SolverMode::CoupledKutta), fixture::synthetic_section());
    REQUIRE(c.mesh_file);
    const MeshFileCase& f = *c.mesh_file;
    CHECK(f.mesh.blocks.size() == 20);
    CHECK(f.nodes == 6832);
    CHECK(f.unknowns == 6050);
    // the README's LE (0, 0) and TE (0.83867, 0.54464) in (m', theta), r = 0.5 m (5 digits)
    CHECK(std::abs(f.chord - 0.5 * std::hypot(0.83867, 0.54464)) < 5e-5);
    CHECK(std::abs(f.pitch - 0.5) < 1e-12);
    CHECK(std::abs(f.stagger_deg - std::atan2(0.54464, 0.83867) / kDeg) < 1e-2);
    CHECK(std::abs(c.settings.solidity - f.chord / f.pitch) < 1e-15);
    // the TE wall angle (only the start of the Kutta loop): below the chord line, the blade turns the flow toward the
    // axial direction.  Measured 14.23 deg; BladeGen's camber line gives kappa_te = 17.92 deg at the TE point itself
    INFO("TE wall angle " << f.te_angle_deg);
    CHECK(f.te_angle_deg > 5.0);
    CHECK(f.te_angle_deg < f.stagger_deg);
    CHECK(std::abs(c.exit_angle_start / kDeg - f.te_angle_deg) < 1e-12);  // BladeTeAngle: the start of the Kutta loop
    // the inlet state: mdot' = rho1 W1 cos(beta1) s
    REQUIRE(c.inlet);
    CHECK(std::abs(c.mass_flow_per_depth - c.inlet->density * c.inlet->speed * std::cos(45.0 * kDeg) * f.pitch) <=
          1e-12 * c.mass_flow_per_depth);
    // one wall node upstream of the tags on each surface
    REQUIRE(f.kutta);
    CHECK(f.kutta->kind == KuttaPointKind::WallNodesUpstream);
    CHECK(f.kutta->suction_from_tag == 1);
    CHECK(f.kutta->pressure_from_tag == 1);
    // one wall cell (5.0e-4 m = 0.1 % c, the exporter's README) from the TE point; on the round TE the suction node
    // projects just past the TE tag on the chord (x/c 1.00044 measured), so the test is |1 - x/c|, not x/c < 1
    CHECK(std::abs(1.0 - f.kutta->x_c_suction) < 2e-3);
    CHECK(std::abs(1.0 - f.kutta->x_c_pressure) < 2e-3);
    CHECK(f.kutta->x_c_suction != 1.0);
    CHECK(f.kutta->x_c_pressure != 1.0);
    CHECK(format_case_summary(c).find("Kutta point") != std::string::npos);
    CHECK(format_grid_summary(c).find("turbolenza.mesh file") != std::string::npos);
    // x/c
    CaseSettings s = star(SolverMode::CoupledKutta);
    s.kutta_point.kind = KuttaPointKind::ChordFraction;
    s.kutta_point.x_c = 0.99;
    const Case cx = build_case(s, fixture::synthetic_section());
    REQUIRE(cx.mesh_file->kutta);
    CHECK(std::abs(cx.mesh_file->kutta->x_c_suction - 0.99) < 0.01);
    CHECK(std::abs(cx.mesh_file->kutta->x_c_pressure - 0.99) < 0.01);
}

TEST_CASE("case mesh file: a fixed-exit run on the fixed mesh, and the first passes of the Kutta loop",
          "[turbolenza][case][meshfile]")
{
    const Case c = build_case(star(SolverMode::FixedExit), fixture::synthetic_section());
    const RunResult r = run_case(c);
    INFO(r.error);
    REQUIRE(r.converged);
    CHECK(!r.solution);  // the Aungier-shaped form is not filled for a multi-block mesh
    REQUIRE(r.mesh_file);
    const MeshFileRunData& d = *r.mesh_file;
    CHECK(d.blocks.size() == 20);
    CHECK(std::abs(d.exit_angle / kDeg - 17.92) < 1e-12);
    CHECK(d.inlet_mass_flow_error < 1e-10);
    CHECK(d.outlet_mass_flow_error < 1e-10);
    CHECK(d.mach_max > 0.65);
    CHECK(d.mach_max < 1.0);
    for (const GeneralSurfaceData* sd : {&d.suction, &d.pressure_side}) {
        REQUIRE(sd->x_c.size() > 50);
        CHECK(std::abs(sd->x_c.front()) < 1e-12);       // the LE tag
        CHECK(std::abs(sd->x_c.back() - 1.0) < 1e-12);  // the TE tag
        CHECK(sd->mach.size() == sd->x_c.size());
    }
    CHECK(!d.kutta);  // fixed exit: no Kutta nodes
    CHECK(format_run_report(r).find("turbolenza.mesh file") != std::string::npos);
    std::printf("  star mesh, fixed beta_out 17.92 deg: %d passes, max Mach %.4f\n", r.iterations, d.mach_max);

    // the Kutta loop: three passes, the angle moves, the Kutta nodes are reported
    CaseSettings k = star(SolverMode::CoupledKutta);
    k.max_kutta_iterations = 3;
    const RunResult rk = run_case(build_case(k, fixture::synthetic_section()));
    CHECK(!rk.converged);
    REQUIRE(rk.mesh_file);
    REQUIRE(rk.mesh_file->kutta);
    CHECK(rk.mesh_file->kutta->suction_from_tag == 1);
    CHECK(std::isfinite(rk.mesh_file->kutta_residual));
    REQUIRE(rk.records.size() >= 3);
    CHECK(rk.records.back().exit_angle != rk.records.front().exit_angle);
}

TEST_CASE("case mesh file: what the family does not support is refused", "[turbolenza][case][meshfile]")
{
    const auto section = fixture::synthetic_section();
    // the tags of the round TE name one node: the default Kutta point cannot carry Eq. 5-34
    CaseSettings s = star(SolverMode::CoupledKutta);
    s.kutta_point = KuttaPoint{};
    CHECK_THROWS_AS(build_case(s, section), CaseError);
    s.solver_mode = SolverMode::FixedExit;  // but a fixed-exit run needs no Kutta nodes
    s.fixed_exit_angle_deg = 17.92;
    CHECK_NOTHROW(build_case(s, section));
    s = star(SolverMode::CoupledKutta);
    s.mesh_file.clear();
    CHECK_THROWS_AS(build_case(s, section), CaseError);
    s.mesh_file = (std::filesystem::path(kMesh).parent_path() / "no_such.turbolenza.mesh.json").string();
    CHECK_THROWS_AS(build_case(s, section), CaseError);
    s = star(SolverMode::CoupledKutta);
    s.viscous = true;
    CHECK_THROWS_AS(build_case(s, section), CaseError);
    s = star(SolverMode::CoupledKutta);
    s.kutta_form = KuttaForm::Averaged;
    CHECK_THROWS_AS(build_case(s, section), CaseError);
    s = star(SolverMode::CoupledKutta);
    s.te_condition = TeCondition::GostelowFairing;
    CHECK_THROWS_AS(build_case(s, section), CaseError);
    s = star(SolverMode::CoupledKutta);
    s.kutta_point.wall_nodes = 100000;
    CHECK_THROWS_AS(build_case(s, section), CaseError);
    // the Kutta point is the mesh-file family's: the other families refuse it rather than ignore it
    CaseSettings a;
    a.chord = 0.127;
    a.inlet_mach = 0.5;
    a.grid_level = "very_coarse";
    a.kutta_point.kind = KuttaPointKind::ChordFraction;
    CHECK_THROWS_AS(build_case(a, section), CaseError);
    a.grid_family = GridFamily::EnigmaHGrid;
    CHECK_THROWS_AS(build_case(a, section), CaseError);
    // a saved run and a mesh study are not defined for one file
    const Case c = build_case(star(SolverMode::FixedExit), section);
    RunResult none;
    CHECK_THROWS_AS(export_run(none, c, (std::filesystem::temp_directory_path() / "tl_meshfile_refused").string(), true),
                    CaseError);
    CHECK_THROWS_AS(run_mesh_study(star(SolverMode::FixedExit), section, {"coarse"}), std::invalid_argument);
    CHECK(std::string(grid_family_name(GridFamily::MeshFile)) == "mesh_file");
}
