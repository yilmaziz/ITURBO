// The Kutta point of the general solver (GeneralSolver.hpp KuttaPoint, general_wall_chain) on a mesh whose blade is a
// closed wall inside the passage: tests/turbolenza/meshes/naca65_star20_nobl.turbolenza.mesh.json, ENIGMAgrid's
// 20-block star (OH-type) grid of the NACA 65-(12A10)10 Kovach cascade (README.md there).  Its periodic segments carry
// no wall; the round trailing edge's exact point is one wall node with both trailing tags on it, so the tags alone
// cannot carry the Kutta condition (Eq. 5-34 compares two nodes).
//
// Checks against independent numbers: the chains against the mesh's wall-node count and the tags; WallNodesUpstream 1
// against the mesh with its two trailing tags moved by hand one node off the TE point (te_nose (0, 29) suction,
// (0, 27) pressure, the exporter's te1 variant), bit for bit in the trailing-edge geometry and in three solver passes;
// ChordFraction against a brute-force nearest-node search; the defining chord (x/c 0 at the LE tags, 1 at the TE
// tags, |chord| = 0.5 m).  Degenerate input is refused.
#include "turbolenza/GeneralSolver.hpp"
#include "turbolenza/MeshFormat.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <set>
#include <string>
#include <vector>

using namespace BladeGen::Turbolenza;

namespace {

std::size_t z(int k) { return static_cast<std::size_t>(k); }

const GeneralMesh& star_mesh()
{
    static const GeneralMesh m =
        read_mesh_file(std::string(BLADEGEN_SOURCE_DIR) + "/tests/turbolenza/meshes/naca65_star20_nobl.turbolenza.mesh.json");
    return m;
}

constexpr int kTeNose = 13;  // the block "te_nose", the TE point its imin node j = 28

GeneralMesh te1_mesh()
{
    GeneralMesh m = star_mesh();
    for (EdgeTag& t : m.tags)
        if (t.edge == EdgeKind::Trailing) {
            REQUIRE(t.block == kTeNose);
            REQUIRE(t.j == 28);
            t.j = t.surface == Surface::Suction ? 29 : 27;
        }
    return m;
}

GeneralConfig config(KuttaPoint point, int passes)
{
    GeneralConfig g;
    g.flow.inlet_mach = 0.65;
    g.flow.inlet_angle_deg = 45.0;
    g.flow.exit_angle_guess_deg = 17.92;
    g.iteration.density_tolerance = 1e-5;
    g.iteration.kutta_tolerance = 1e-5;
    g.iteration.density_relaxation = 0.3;
    g.iteration.kutta_relaxation = 0.3;
    g.iteration.max_density_iterations = passes;
    g.iteration.max_kutta_iterations = passes;
    g.kutta_point = point;
    return g;
}

}  // namespace

TEST_CASE("general wall chain: each surface of the star mesh from its LE tag to its TE tag", "[turbolenza][general][kutta]")
{
    const GeneralOperator op(star_mesh());
    std::set<int> wall;  // the wall's node classes
    for (int g = 0; g < op.n_nodes(); ++g)
        if (op.wall(g)) wall.insert(op.representative(g));
    const std::vector<int> ss = general_wall_chain(op, 0, Surface::Suction);
    const std::vector<int> ps = general_wall_chain(op, 0, Surface::Pressure);
    // the ends are the tags; the two chains share exactly the LE and the TE node and together cover the wall
    const int le = op.node(5, 0, 5), te = op.node(kTeNose, 0, 28);
    CHECK(ss.front() == le);
    CHECK(ps.front() == le);
    CHECK(ss.back() == te);
    CHECK(ps.back() == te);
    std::set<int> seen;
    for (const auto* chain : {&ss, &ps})
        for (int g : *chain) {
            CHECK(op.wall(g));
            seen.insert(op.representative(g));
        }
    CHECK(seen == wall);
    CHECK(ss.size() + ps.size() == wall.size() + 2);
    // each chain is a path: no class twice, consecutive nodes one wall cell apart (no jump across the blade)
    for (const auto* chain : {&ss, &ps}) {
        std::set<int> once;
        double longest = 0.0;
        for (std::size_t k = 0; k < chain->size(); ++k) {
            CHECK(once.insert(op.representative((*chain)[k])).second);
            if (k == 0) continue;
            const int a = (*chain)[k - 1], b = (*chain)[k];
            longest = std::max(longest, std::hypot(op.m(b) - op.m(a), op.r(b) * (op.y(b) - op.y(a))));
        }
        CHECK(longest < 0.02);  // m; the wall cells are about 1/300 of the 0.5 m chord, the chord itself 0.5
    }
    // a surface without tags
    CHECK_THROWS_AS(general_wall_chain(op, 1, Surface::Suction), GeneralOperatorError);
}

TEST_CASE("Kutta point: the tags of a round TE name one node; one wall node upstream equals the te1 tags, bit for bit",
          "[turbolenza][general][kutta]")
{
    const GeneralOperator op(star_mesh());
    CHECK_THROWS_AS(general_trailing_edge(op), GeneralOperatorError);  // the default (tags): one node
    KuttaPoint one;
    one.kind = KuttaPointKind::WallNodesUpstream;
    one.wall_nodes = 1;
    const GeneralTrailingEdge a = general_trailing_edge(op, one);
    const GeneralOperator op1(te1_mesh());
    const GeneralTrailingEdge b = general_trailing_edge(op1);  // the tags, by hand
    CHECK(op.representative(a.suction) == op.representative(op.node(kTeNose, 0, 29)));
    CHECK(op.representative(a.pressure) == op.representative(op.node(kTeNose, 0, 27)));
    CHECK(a.suction == b.suction);
    CHECK(a.pressure == b.pressure);
    CHECK(a.plus == b.plus);
    CHECK(a.minus == b.minus);
    CHECK(a.passage_width == b.passage_width);
    CHECK(a.dm == b.dm);
    CHECK(a.cos_plus == b.cos_plus);
    CHECK(a.cos_minus == b.cos_minus);
    CHECK(a.suction_from_tag == 1);
    CHECK(a.pressure_from_tag == 1);
    CHECK(b.suction_from_tag == 0);
    // the chord of the defining tags: the README's 5.0e-4 m (0.1 % c) per node near the TE
    CHECK(std::abs(1.0 - a.x_c_suction) < 2e-3);
    CHECK(std::abs(1.0 - a.x_c_pressure) < 2e-3);
    // the solve: the same passes, bit for bit (three Kutta passes, then the pass limit)
    auto passes = [](const GeneralMesh& mesh, KuttaPoint p) {
        try {
            (void)solve_general(mesh, config(p, 3));
        } catch (const GeneralSolverError& e) {
            REQUIRE(e.solution);
            return e.solution->passes;
        }
        FAIL("three passes converged");
        return std::vector<GeneralPass>{};
    };
    const std::vector<GeneralPass> pa = passes(star_mesh(), one);
    const std::vector<GeneralPass> pb = passes(te1_mesh(), KuttaPoint{});
    REQUIRE(pa.size() == pb.size());
    REQUIRE(pa.size() >= 3);
    for (std::size_t k = 0; k < pa.size(); ++k) {
        CHECK(pa[k].exit_angle == pb[k].exit_angle);
        CHECK(pa[k].exit_angle_next == pb[k].exit_angle_next);
        CHECK(pa[k].kutta_residual == pb[k].kutta_residual);
        CHECK(pa[k].density_change == pb[k].density_change);
    }
    CHECK(pa.back().exit_angle_next != pa.front().exit_angle);  // the Kutta loop moved the angle
}

TEST_CASE("Kutta point: x/c picks the nearest wall node on each surface; the chord runs from the LE to the TE tags",
          "[turbolenza][general][kutta]")
{
    const GeneralOperator op(star_mesh());
    // the chord: LE (0, 0), TE (0.83867, 0.54464) in (m', theta), r = 0.5 m: |chord| = 0.5 m
    const double cm = op.m(op.node(kTeNose, 0, 28)) - op.m(op.node(5, 0, 5));
    const double cy = op.r(0) * (op.y(op.node(kTeNose, 0, 28)) - op.y(op.node(5, 0, 5)));
    CHECK(std::abs(std::hypot(cm, cy) - 0.5) < 1e-4);
    auto xc = [&](int g) {
        const double pm = op.m(g) - op.m(op.node(5, 0, 5)), py = op.r(g) * (op.y(g) - op.y(op.node(5, 0, 5)));
        return (pm * cm + py * cy) / (cm * cm + cy * cy);
    };
    for (const double target : {0.99, 0.95, 0.5}) {
        KuttaPoint p;
        p.kind = KuttaPointKind::ChordFraction;
        p.x_c = target;
        const GeneralTrailingEdge te = general_trailing_edge(op, p);
        for (const Surface s : {Surface::Suction, Surface::Pressure}) {
            const std::vector<int> chain = general_wall_chain(op, 0, s);
            std::size_t best = 1;
            for (std::size_t k = 1; k < chain.size(); ++k)
                if (std::abs(xc(chain[k]) - target) < std::abs(xc(chain[best]) - target)) best = k;
            const int got = s == Surface::Suction ? te.suction : te.pressure;
            const double got_xc = s == Surface::Suction ? te.x_c_suction : te.x_c_pressure;
            CHECK(op.representative(got) == op.representative(chain[best]));
            CHECK(std::abs(got_xc - xc(chain[best])) < 1e-12);
            CHECK(std::abs(got_xc - target) < 0.01);  // the wall cells are far finer than 1 % c
            CHECK((s == Surface::Suction ? te.suction_from_tag : te.pressure_from_tag) ==
                  static_cast<int>(chain.size() - 1 - best));
        }
    }
    // x/c = 1: both surfaces pick the TE point, one node
    KuttaPoint at_te;
    at_te.kind = KuttaPointKind::ChordFraction;
    at_te.x_c = 1.0;
    CHECK_THROWS_AS(general_trailing_edge(op, at_te), GeneralOperatorError);
}

TEST_CASE("Kutta point: degenerate input is refused", "[turbolenza][general][kutta]")
{
    const GeneralOperator op(star_mesh());
    KuttaPoint p;
    p.kind = KuttaPointKind::WallNodesUpstream;
    for (const int n : {0, -1, 100000}) {
        p.wall_nodes = n;
        CHECK_THROWS_AS(general_trailing_edge(op, p), GeneralOperatorError);
    }
    p.kind = KuttaPointKind::ChordFraction;
    for (const double x : {0.0, -0.1, 1.5, std::nan("")}) {
        p.x_c = x;
        CHECK_THROWS_AS(general_trailing_edge(op, p), GeneralOperatorError);
    }
    CHECK(std::string(kutta_point_kind_name(KuttaPointKind::Tags)) == "tags");
    CHECK(std::string(kutta_point_kind_name(KuttaPointKind::WallNodesUpstream)) == "wall_nodes_upstream");
    CHECK(std::string(kutta_point_kind_name(KuttaPointKind::ChordFraction)) == "chord_fraction");
}
