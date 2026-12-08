// Day 2 (scratch driver, not part of the repository): the m-derivative of B and C inside D = A_eta - B_m and
// E = C_m - B_eta at the periodic transition points, five variants (Coefficients_patched.cpp, g_dvariant),
// through the FULL Aungier solver (density + Kutta loops), against the general curvilinear operator on the same
// nodes.  Two cases: the symmetric NACA 65-010 (stagger 0, beta1 0, M1 0.3) and the cambered, staggered
// NACA 65-(12A10)10 (Kovach-Sandercock, stagger 33, solidity 1, beta1 45, M1 0.5).
#include "design/BladeDesign.hpp"
#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/Case.hpp"
#include "turbolenza/GeneralAdapter.hpp"
#include "turbolenza/GeneralSolver.hpp"
#include "turbolenza/Grid.hpp"
#include "turbolenza/Solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace BladeGen::Turbolenza {
extern int g_dvariant;
}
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

struct CaseDef
{
    std::string name;
    double cl0, t, stagger, beta1, mach;
};

int main(int argc, char** argv)
{
    const std::string out = argc > 1 ? argv[1] : ".";
    std::vector<std::string> levels{"very_coarse", "coarse", "medium", "fine", "very_fine"};
    if (argc > 2) levels.resize(std::stoul(argv[2]));
    const std::vector<CaseDef> cases{{"symmetric", 0.0, 0.10, 0.0, 0.0, 0.3}, {"cambered", 1.2, 0.10, 33.0, 45.0, 0.5}};
    const int n_variants = 5;

    FILE* f = std::fopen((out + "/day2.csv").c_str(), "w");
    std::fprintf(f, "case,level,variant,n_m,n_eta,first_i,last_i,dm,beta_out,conv,passes,Wss,Wps,epsK,"
                    "D_le_0,D_le_J,D_te_0,D_te_J,E_le_0,E_le_J,E_te_0,E_te_J,"
                    "B_fm2_J,B_fm1_J,B_f_0,B_f_J,B_l_0,B_l_J,B_lp1_J,B_lp2_J,"
                    "G_beta,G_conv,dM_ss_max,dM_ss_i,dM_ps_max,dM_ps_i,dM_le,dM_te,seconds\n");
    for (const CaseDef& cd : cases) {
        D::Layer layer;
        layer.method = D::Method::Naca65;
        layer.naca.cl0 = cd.cl0;
        layer.naca.t_max_over_c = cd.t;
        layer.naca.variant = BladeGen::Naca::Variant::KovachSandercock;
        D::Evaluator ev;
        const T::BladeSection sec = T::section_from_layer(layer, ev);
        T::CaseSettings s;
        s.stagger_deg = cd.stagger;
        s.inlet_flow_angle_deg = cd.beta1;
        s.inlet_mach = cd.mach;
        s.solidity = 1.0;
        s.grid_family = T::GridFamily::Aungier;
        std::printf("\n#### %s: %s, stagger %.1f, beta1 %.1f, M1 %.2f\n", cd.name.c_str(), sec.designation.c_str(), cd.stagger,
                    cd.beta1, cd.mach);
        for (const std::string& level : levels) {
            s.grid_level = level;
            try {
                const T::Case c = T::build_case(s, sec);
                const auto grid0 = std::make_shared<const T::Grid>(c.grid);
                const T::Grid& g = *grid0;
                const int fb = g.first_blade_i, lb = g.last_blade_i, J = g.n_eta() - 1;
                std::printf("\n== %s %s  %d x %d  blade stations %d .. %d\n", cd.name.c_str(), level.c_str(), g.n_m(), g.n_eta(),
                            fb, lb);
                const T::SolverConfig ac = aungier_config(s, 1e-9);
                // the general operator once per level, Kutta loop with the exit rebuilt like Aungier's
                T::g_dvariant = 0;
                const T::Solution a0 = T::solve_coupled(grid0, ac, s.chord);
                const double start = a0.exit_angle * kDeg;
                T::GeneralConfig gc = general_config(ac, start, true);
                gc.exit_mesh = [&g, &s](double beta) {
                    return std::make_shared<const T::GeneralOperator>(T::mesh_from_grid(T::rebuild_exit(g, beta), s.chord));
                };
                const T::GeneralSolution gk = T::solve_general(T::mesh_from_grid(T::rebuild_exit(g, start / kDeg), s.chord), gc);
                std::printf("  general  beta_out %+.6f deg (conv %d, %d passes)\n", gk.exit_angle * kDeg, gk.converged ? 1 : 0,
                            gk.iterations);
                for (int v = 0; v < n_variants; ++v) try {
                    T::g_dvariant = v;
                    const auto t0 = std::chrono::steady_clock::now();
                    const T::Solution ak = v == 0 ? a0 : T::solve_coupled(grid0, ac, s.chord);
                    const double sec_used = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    const T::CoefficientFields& co = ak.coefficients;
                    // wall Mach against the general operator on the blade stations (same nodes)
                    double ss = 0.0, ps = 0.0, le = 0.0, te = 0.0;
                    int ssi = -1, psi_ = -1;
                    for (int i = fb; i <= lb; ++i) {
                        const double d0 = std::abs(ak.mach(i, 0) - gk.mach[z(T::general_node_of(g, i, 0))]);
                        const double dJ = std::abs(ak.mach(i, J) - gk.mach[z(T::general_node_of(g, i, J))]);
                        if (d0 > ss) { ss = d0; ssi = i; }
                        if (dJ > ps) { ps = dJ; psi_ = i; }
                        if (i <= fb + 2) le = std::max({le, d0, dJ});
                        if (i >= lb - 2) te = std::max({te, d0, dJ});
                    }
                    const double Wss = ak.kutta ? ak.kutta->W_ss : NAN, Wps = ak.kutta ? ak.kutta->W_ps : NAN;
                    const double eps = ak.kutta ? ak.kutta->normalized : NAN;
                    std::printf("  v%d  beta_out %+.6f deg (conv %d, %4d passes, %.1f s)  D_le %+.4g/%+.4g  D_te %+.4g/%+.4g  "
                                "|dM| ss %.4f ps %.4f le %.4f te %.4f\n",
                                v, ak.exit_angle * kDeg, ak.converged ? 1 : 0, ak.iterations, sec_used, co.D(fb - 1, 0),
                                co.D(fb - 1, J), co.D(lb + 1, 0), co.D(lb + 1, J), ss, ps, le, te);
                    std::fprintf(f, "%s,%s,%d,%d,%d,%d,%d,%.9g,%.9f,%d,%d,%.9f,%.9f,%.6e,"
                                    "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,"
                                    "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,"
                                    "%.9f,%d,%.6e,%d,%.6e,%d,%.6e,%.6e,%.2f\n",
                                 cd.name.c_str(), level.c_str(), v, g.n_m(), g.n_eta(), fb, lb, g.dm(), ak.exit_angle * kDeg,
                                 ak.converged ? 1 : 0, ak.iterations, Wss, Wps, eps, co.D(fb - 1, 0), co.D(fb - 1, J),
                                 co.D(lb + 1, 0), co.D(lb + 1, J), co.E(fb - 1, 0), co.E(fb - 1, J), co.E(lb + 1, 0),
                                 co.E(lb + 1, J), co.B(fb - 2, J), co.B(fb - 1, J), co.B(fb, 0), co.B(fb, J), co.B(lb, 0),
                                 co.B(lb, J), co.B(lb + 1, J), co.B(lb + 2, J), gk.exit_angle * kDeg, gk.converged ? 1 : 0, ss,
                                 ssi, ps, psi_, le, te, sec_used);
                    std::fflush(f);
                    // the wall Mach distributions of the medium level, for the figure
                    if (level == "medium") {
                        FILE* p = std::fopen((out + "/mach_" + cd.name + "_v" + std::to_string(v) + ".csv").c_str(), "w");
                        std::fprintf(p, "i,m,M_ss,M_ps,G_ss,G_ps\n");
                        for (int i = fb; i <= lb; ++i)
                            std::fprintf(p, "%d,%.9g,%.9f,%.9f,%.9f,%.9f\n", i, g.m[z(i)], ak.mach(i, 0), ak.mach(i, J),
                                         gk.mach[z(T::general_node_of(g, i, 0))], gk.mach[z(T::general_node_of(g, i, J))]);
                        std::fclose(p);
                    }
                } catch (const std::exception& e) {
                    std::printf("  v%d FAILED: %s\n", v, e.what());
                    std::fprintf(f, "%s,%s,%d,ERROR %s\n", cd.name.c_str(), level.c_str(), v, e.what());
                    std::fflush(f);
                }
            } catch (const std::exception& e) {
                std::printf("  %s %s FAILED: %s\n", cd.name.c_str(), level.c_str(), e.what());
                std::fprintf(f, "%s,%s,ERROR %s\n", cd.name.c_str(), level.c_str(), e.what());
            }
        }
    }
    std::fclose(f);
    return 0;
}
