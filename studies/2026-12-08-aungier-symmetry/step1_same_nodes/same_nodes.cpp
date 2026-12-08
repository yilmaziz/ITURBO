// Day 1 step 1 (scratch driver, not part of the repository): the symmetric NACA 65-010 at stagger 0, beta1 0,
// M1 0.3 (the user's designer case), on the Aungier family grids very_coarse .. very_fine.  On each level, on the
// SAME nodes:
//   A_case  run_case of the designer settings (reproduces the user's table)
//   A_K     the Aungier solver, Kutta loop (exit rebuilt), tight tolerances
//   A_F     the Aungier solver at the fixed symmetric angle 0 (no Kutta): its TE wall-speed imbalance
//   G_F     the general operator on mesh_from_grid(grid0) at the fixed angle 0
//   G_K     the general operator, Kutta loop, exit rebuilt like Aungier's (exit_mesh = rebuild_exit), from 0, +1, -1 deg
// plus the mirror symmetry of the grid nodes and of the fixed-angle solutions (y -> P - y, j -> J - j).
#include "design/BladeDesign.hpp"
#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/Case.hpp"
#include "turbolenza/Detail.hpp"
#include "turbolenza/GeneralAdapter.hpp"
#include "turbolenza/GeneralSolver.hpp"
#include "turbolenza/Grid.hpp"
#include "turbolenza/Solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <memory>
#include <numbers>
#include <string>
#include <vector>

namespace T = BladeGen::Turbolenza;
namespace D = BladeGen::Design;

static const double kDeg = 180.0 / std::numbers::pi;
static std::size_t z(int k) { return static_cast<std::size_t>(k); }

static T::SolverConfig aungier_config(const T::CaseSettings& s, double tol)
{
    T::SolverConfig c;
    c.flow.inlet_mach = s.inlet_mach;
    c.flow.inlet_angle_deg = s.inlet_flow_angle_deg;
    c.flow.inlet_absolute_total_pressure = s.inlet_total_pressure;
    c.flow.inlet_absolute_total_temperature = s.inlet_total_temperature;
    c.gas = T::PerfectGas(s.gamma, s.gas_constant);
    c.iteration.density_tolerance = tol;
    c.iteration.kutta_tolerance = tol;
    c.iteration.max_density_iterations = 8000;
    c.iteration.max_kutta_iterations = 8000;
    c.iteration.density_relaxation = 0.5;
    c.iteration.kutta_relaxation = 0.5;
    return c;
}

static T::GeneralConfig general_config(const T::SolverConfig& a, double exit_angle_deg, bool kutta)
{
    T::GeneralConfig g;
    g.flow = a.flow;
    g.flow.exit_angle_guess_deg = exit_angle_deg;
    g.gas = a.gas;
    g.iteration = a.iteration;
    g.kutta = kutta;
    return g;
}

// mirror defects of a grid: node (i, j) against (i, J - j) about the station's own mid line
struct GridMirror { double dm = 0.0, dy = 0.0; int at_i = -1, at_j = -1; };
static GridMirror grid_mirror(const T::Grid& g)
{
    GridMirror r;
    const int J = g.n_eta() - 1;
    // the mirror line: y = P/2 + y0 with y0 from the far-inlet station (stagger 0: the chord line)
    const double y0 = 0.5 * (g.node_y(0, 0) + g.node_y(0, J)) ;
    for (int i = 0; i < g.n_m(); ++i)
        for (int j = 0; j <= J; ++j) {
            const double dm = std::abs(g.node_m(i, j) - g.node_m(i, J - j));
            const double dy = std::abs((g.node_y(i, j) - y0) + (g.node_y(i, J - j) - y0));
            r.dm = std::max(r.dm, dm);
            if (dy > r.dy) { r.dy = dy; r.at_i = i; r.at_j = j; }
        }
    return r;
}

// mirror defect of a stream function on the grid: psi(i, j) + psi(i, J - j) - (psi(i, 0) + psi(i, J)), over mdot range
template <class Psi> static double psi_mirror(const T::Grid& g, Psi psi, int* at_i)
{
    const int J = g.n_eta() - 1;
    double r = 0.0;
    for (int i = 0; i < g.n_m(); ++i) {
        const double ref = psi(i, 0) + psi(i, J), span = std::abs(psi(i, J) - psi(i, 0));
        for (int j = 0; j <= J; ++j) {
            const double e = std::abs(psi(i, j) + psi(i, J - j) - ref) / span;
            if (e > r) { r = e; *at_i = i; }
        }
    }
    return r;
}

int main(int argc, char** argv)
{
    const std::string out = argc > 1 ? argv[1] : ".";
    D::Layer layer;
    layer.method = D::Method::Naca65;
    layer.naca.cl0 = 0.0;
    layer.naca.t_max_over_c = 0.10;
    layer.naca.variant = BladeGen::Naca::Variant::KovachSandercock;
    D::Evaluator ev;
    const T::BladeSection sec = T::section_from_layer(layer, ev);
    std::printf("section %s  R_LE %.5f  R_TE %.5f\n", sec.designation.c_str(), sec.le_radius, sec.te_radius);

    T::CaseSettings s;
    s.stagger_deg = 0.0;
    s.inlet_flow_angle_deg = 0.0;
    s.inlet_mach = 0.3;
    s.grid_family = T::GridFamily::Aungier;

    std::vector<std::string> levels{"very_coarse", "coarse", "medium", "fine", "very_fine"};
    if (argc > 2) levels.resize(std::stoul(argv[2]));

    FILE* f = std::fopen((out + "/same_nodes.csv").c_str(), "w");
    std::fprintf(f, "level,n_m,n_eta,first_i,last_i,dm,grid_mirror_dm,grid_mirror_dy,grid_mirror_i,grid_mirror_j,"
                    "A_case_beta,A_case_conv,A_K_beta,A_K_conv,A_K_passes,"
                    "A_F_Wss,A_F_Wps,A_F_epsK,A_F_psi_mirror,A_F_psi_mirror_i,"
                    "G_F_Wss,G_F_Wps,G_F_epsK,G_F_psi_mirror,G_F_psi_mirror_i,"
                    "G_K0_beta,G_K0_conv,G_K0_passes,G_Kp1_beta,G_Km1_beta,G_Kfix_beta,mdot\n");
    for (const std::string& level : levels) {
        s.grid_level = level;
        try {
            const T::Case c = T::build_case(s, sec);
            const auto grid0 = std::make_shared<const T::Grid>(c.grid);
            const T::Grid& g = *grid0;
            std::printf("\n== %s  %d x %d  blade stations %d .. %d  exit angle of grid0 %.3e deg\n", level.c_str(), g.n_m(),
                        g.n_eta(), g.first_blade_i, g.last_blade_i, g.exit_angle() * kDeg);
            const GridMirror gm = grid_mirror(g);
            std::printf("  grid mirror: max |dm| %.3e, max |dy| %.3e at (%d, %d)\n", gm.dm, gm.dy, gm.at_i, gm.at_j);

            // A_case: the designer's run
            const T::RunResult rc = T::run_case(c);
            const double a_case = rc.solution ? rc.solution->exit_angle * kDeg : NAN;
            std::printf("  A_case beta_out %.6f deg (conv %d) %s\n", a_case, rc.converged ? 1 : 0, rc.error.c_str());

            const T::SolverConfig ac = aungier_config(s, 1e-9);
            // A_K
            const T::Solution ak = T::solve_coupled(grid0, ac, s.chord);
            std::printf("  A_K    beta_out %.6f deg (conv %d, %d passes)\n", ak.exit_angle * kDeg, ak.converged ? 1 : 0, ak.iterations);
            // A_F
            const T::Solution af = T::solve_at_exit_angle(grid0, ac, s.chord);
            if (!af.kutta) throw std::runtime_error("A_F: no Kutta residual at the fixed angle");
            int afi = -1;
            const double af_mir = psi_mirror(g, [&](int i, int j) { return af.psi(i, j); }, &afi);
            std::printf("  A_F    beta 0: W_SS %.6f W_PS %.6f eps_K %.3e, psi mirror %.3e at i %d\n", af.kutta->W_ss,
                        af.kutta->W_ps, af.kutta->normalized, af_mir, afi);
            // G_F
            const T::GeneralSolution gf = T::solve_general(T::mesh_from_grid(g, s.chord), general_config(ac, 0.0, false));
            int gfi = -1;
            const double gf_mir = psi_mirror(g, [&](int i, int j) { return gf.psi[z(T::general_node_of(g, i, j))]; }, &gfi);
            const T::GeneralTrailingEdge te = T::general_trailing_edge(*gf.op);
            const T::GeneralKutta gk_f = T::general_kutta(*gf.op, te, gf.W_m, gf.W);
            std::printf("  G_F    beta 0: W_SS %.6f W_PS %.6f eps_K %.3e, psi mirror %.3e at i %d\n", gk_f.W_ss, gk_f.W_ps,
                        gk_f.normalized, gf_mir, gfi);
            // G_K with the exit rebuilt as in Aungier's loop
            auto gk_run = [&](double start_deg, bool rebuild) {
                const T::Grid gs = T::rebuild_exit(g, start_deg / kDeg);
                T::GeneralConfig gc = general_config(ac, start_deg, true);
                if (rebuild)
                    gc.exit_mesh = [&g, &s](double beta) {
                        return std::make_shared<const T::GeneralOperator>(T::mesh_from_grid(T::rebuild_exit(g, beta), s.chord));
                    };
                return T::solve_general(T::mesh_from_grid(rebuild ? gs : g, s.chord), gc);
            };
            const T::GeneralSolution g0 = gk_run(0.0, true);
            std::printf("  G_K    from  0: beta_out %+.3e deg (conv %d, %d passes)\n", g0.exit_angle * kDeg, g0.converged ? 1 : 0, g0.iterations);
            const T::GeneralSolution gp = gk_run(1.0, true);
            std::printf("  G_K    from +1: beta_out %+.3e deg (conv %d, %d passes)\n", gp.exit_angle * kDeg, gp.converged ? 1 : 0, gp.iterations);
            const T::GeneralSolution gm1 = gk_run(-1.0, true);
            std::printf("  G_K    from -1: beta_out %+.3e deg (conv %d, %d passes)\n", gm1.exit_angle * kDeg, gm1.converged ? 1 : 0, gm1.iterations);
            const T::GeneralSolution gx = gk_run(1.0, false);
            std::printf("  G_K    fixed mesh, from +1: beta_out %+.3e deg (conv %d)\n", gx.exit_angle * kDeg, gx.converged ? 1 : 0);

            std::fprintf(f, "%s,%d,%d,%d,%d,%.9g,%.6e,%.6e,%d,%d,%.9f,%d,%.9f,%d,%d,%.9f,%.9f,%.6e,%.6e,%d,%.9f,%.9f,%.6e,%.6e,%d,"
                            "%.6e,%d,%d,%.6e,%.6e,%.6e,%.9g\n",
                         level.c_str(), g.n_m(), g.n_eta(), g.first_blade_i, g.last_blade_i, g.dm(), gm.dm, gm.dy, gm.at_i, gm.at_j,
                         a_case, rc.converged ? 1 : 0, ak.exit_angle * kDeg, ak.converged ? 1 : 0, ak.iterations, af.kutta->W_ss,
                         af.kutta->W_ps, af.kutta->normalized, af_mir, afi, gk_f.W_ss, gk_f.W_ps, gk_f.normalized, gf_mir, gfi,
                         g0.exit_angle * kDeg, g0.converged ? 1 : 0, g0.iterations, gp.exit_angle * kDeg, gm1.exit_angle * kDeg,
                         gx.exit_angle * kDeg, ak.mass_flow_per_depth);
            std::fflush(f);
            // per-station psi mirror profiles of A_F and G_F, for the figure
            FILE* p = std::fopen((out + "/mirror_" + level + ".csv").c_str(), "w");
            std::fprintf(p, "i,m,region,A_F,G_F,A_K_minus_G_K_psi\n");
            const int J = g.n_eta() - 1;
            for (int i = 0; i < g.n_m(); ++i) {
                double ea = 0.0, eg = 0.0;
                const double ra = af.psi(i, 0) + af.psi(i, J), sa = std::abs(af.psi(i, J) - af.psi(i, 0));
                const double rg = gf.psi[z(T::general_node_of(g, i, 0))] + gf.psi[z(T::general_node_of(g, i, J))];
                const double sg = std::abs(gf.psi[z(T::general_node_of(g, i, J))] - gf.psi[z(T::general_node_of(g, i, 0))]);
                for (int j = 0; j <= J; ++j) {
                    ea = std::max(ea, std::abs(af.psi(i, j) + af.psi(i, J - j) - ra) / sa);
                    eg = std::max(eg, std::abs(gf.psi[z(T::general_node_of(g, i, j))] + gf.psi[z(T::general_node_of(g, i, J - j))] - rg) / sg);
                }
                const char* region = i < g.first_blade_i ? "inlet" : (i > g.last_blade_i ? "exit" : "blade");
                std::fprintf(p, "%d,%.9g,%s,%.6e,%.6e,0\n", i, g.m[z(i)], region, ea, eg);
            }
            std::fclose(p);
        } catch (const std::exception& e) {
            std::printf("  %s FAILED: %s\n", level.c_str(), e.what());
            std::fprintf(f, "%s,ERROR %s\n", level.c_str(), e.what());
        }
    }
    std::fclose(f);
    return 0;
}
