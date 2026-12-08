// Day 1 step 3 (scratch driver, not part of the repository): which rows of the Aungier system break the mirror
// symmetry of the symmetric NACA 65-010 cascade (stagger 0, beta1 0, M1 0.3, exit angle 0)?
//
// The mirror of the passage is y -> P - y about its mid line, node (i, j) -> (i, J - j), and the stream function
// maps as psi -> 1 - psi(i, J - j) (walls 0 and 1 swap, the periodic jump stays 1).  The system is assembled at a
// UNIFORM density (so the coefficients carry only the grid's symmetry), F psi = Q is solved, and the mirrored
// solution M psi is put back into every row: r = F (M psi) - Q.  A row whose equation has a consistent mirror
// partner gives r = 0 to round-off; a row without one gives r != 0.  The rows of the stations around the edges
// are also written out, coefficient by coefficient, with the mirror defect of each.
#include "design/BladeDesign.hpp"
#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/BoundaryConditions.hpp"
#include "turbolenza/Case.hpp"
#include "turbolenza/Coefficients.hpp"
#include "turbolenza/Discretization.hpp"
#include "turbolenza/LinearSolver.hpp"
#include "turbolenza/MatrixAssembly.hpp"
#include "turbolenza/Metrics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <format>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace T = BladeGen::Turbolenza;
namespace D = BladeGen::Design;
using RowMajor = Eigen::SparseMatrix<double, Eigen::RowMajor, int>;

struct Off
{
    int di, dj;
    bool operator<(const Off& o) const { return di != o.di ? di < o.di : dj < o.dj; }
};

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

    T::CaseSettings s;
    s.stagger_deg = 0.0;
    s.inlet_flow_angle_deg = 0.0;
    s.inlet_mach = 0.3;
    s.grid_family = T::GridFamily::Aungier;

    std::vector<std::string> levels{"very_coarse", "coarse", "medium", "fine", "very_fine"};
    if (argc > 2) levels.resize(std::stoul(argv[2]));

    FILE* fr = std::fopen((out + "/residuals.csv").c_str(), "w");  // every row with |r| > 1e-12, all levels
    std::fprintf(fr, "level,row,i,j,station,kind,abs_r,r\n");
    FILE* fs = std::fopen((out + "/summary.csv").c_str(), "w");
    std::fprintf(fs, "level,n_m,n_eta,f,l,unknowns,max_r_all,max_r_symmetric_rows,n_rows_above_1e-10,rows_above_1e-10,"
                     "psi0_mirror_max,psi0_mirror_i,coef_A_mirror,coef_B_mirror,coef_C_mirror,coef_D_mirror,coef_E_mirror\n");
    FILE* fc = std::fopen((out + "/coefficients.csv").c_str(), "w");  // A..E at the edge stations, both sides
    std::fprintf(fc, "level,i,station,j,A,B,C,D,E,tan_beta,S,dS_dm\n");
    FILE* fd = std::fopen((out + "/d_experiment.csv").c_str(), "w");
    std::fprintf(fd, "level,max_defect_upper,max_defect_lower,flip_residual,max_defect_mean,max_defect_le_mean_only,max_defect_te_mean_only,D_LE_j0,D_LE_jJ,D_TE_j0,D_TE_jJ\n");
    FILE* fw = std::fopen((out + "/rows.csv").c_str(), "w");  // the assembled rows of the edge stations
    std::fprintf(fw, "level,i,station,j,kind,rhs,di,dj,col_i,col_j,coef,mirror_coef,defect\n");

    for (const std::string& level : levels) {
        s.grid_level = level;
        try {
            const T::Case c = T::build_case(s, sec);
            const auto grid = std::make_shared<const T::Grid>(c.grid);
            const T::Grid& g = *grid;
            const int nm = g.n_m(), ne = g.n_eta(), J = ne - 1, f = g.first_blade_i, l = g.last_blade_i;
            const T::GridMetrics metrics = T::build_metrics(grid);
            const T::Field rho(nm, ne, 1.0);
            const T::CoefficientFields cf = T::build_coefficients(metrics, rho, c.mass_flow_per_depth, s.chord);
            const T::BoundaryConditions bc = T::build_boundary_conditions(grid);
            const T::AssemblyResult a = T::assemble_from_coefficients(cf, metrics, bc);
            const std::vector<double> x = T::solve(a.matrix, a.rhs);
            const T::Field psi = T::reconstruct(a, x);

            auto station = [&](int i) -> std::string {
                if (i == f - 1) return "f-1 (LE transition)";
                if (i == l + 1) return "l+1 (TE transition)";
                if (i == f) return "f (first blade)";
                if (i == l) return "l (last blade)";
                if (i < f) return "inlet periodic";
                if (i > l) return "exit periodic";
                return "blade";
            };

            // the mirror of psi and the residual of every row
            std::vector<double> xm(x.size());
            for (std::size_t r = 0; r < x.size(); ++r) {
                const T::Node n = T::node_of(a.active_nodes[r], nm, ne);
                xm[r] = 1.0 - psi(n.i, J - n.j);
            }
            std::vector<double> res(a.rhs.size(), 0.0);
            const RowMajor F = a.matrix;
            for (int r = 0; r < F.rows(); ++r) {
                double v = -a.rhs[static_cast<std::size_t>(r)];
                for (RowMajor::InnerIterator it(F, r); it; ++it) v += it.value() * xm[static_cast<std::size_t>(it.col())];
                res[static_cast<std::size_t>(r)] = v;
            }
            double max_all = 0.0, max_sym = 0.0;
            int n_bad = 0;
            std::string bad;
            for (int r = 0; r < F.rows(); ++r) {
                const double v = std::abs(res[static_cast<std::size_t>(r)]);
                const T::Node n = T::node_of(a.active_nodes[static_cast<std::size_t>(r)], nm, ne);
                max_all = std::max(max_all, v);
                if (v >= 0.0)
                    std::fprintf(fr, "%s,%d,%d,%d,%s,%s,%.6e,%.6e\n", level.c_str(), r, n.i, n.j, station(n.i).c_str(),
                                 T::row_kind_name(a.row_kind[static_cast<std::size_t>(r)]), v, res[static_cast<std::size_t>(r)]);
                if (v > 1e-10) {
                    ++n_bad;
                    if (bad.size() < 400) bad += std::format("({} {} {});", n.i, n.j, T::row_kind_name(a.row_kind[static_cast<std::size_t>(r)]));
                } else
                    max_sym = std::max(max_sym, v);
            }
            // psi0's own mirror defect
            double pm = 0.0;
            int pmi = -1;
            for (int i = 0; i < nm; ++i)
                for (int j = 0; j <= J; ++j) {
                    const double e = std::abs(psi(i, j) - (1.0 - psi(i, J - j)));
                    if (e > pm) { pm = e; pmi = i; }
                }
            // mirror symmetry of the coefficients: A, C, E even, B, D odd (j -> J - j)
            double mA = 0, mB = 0, mC = 0, mD = 0, mE = 0;
            for (int i = 0; i < nm; ++i)
                for (int j = 0; j <= J; ++j) {
                    const double sA = std::abs(cf.A(i, j)) + 1e-300, sC = std::abs(cf.C(i, j)) + 1e-300;
                    mA = std::max(mA, std::abs(cf.A(i, j) - cf.A(i, J - j)) / sA);
                    mC = std::max(mC, std::abs(cf.C(i, j) - cf.C(i, J - j)) / sC);
                    mE = std::max(mE, std::abs(cf.E(i, j) - cf.E(i, J - j)) / sC);
                    mB = std::max(mB, std::abs(cf.B(i, j) + cf.B(i, J - j)) / sC);
                    mD = std::max(mD, std::abs(cf.D(i, j) + cf.D(i, J - j)) / sA);
                }
            std::fprintf(fs, "%s,%d,%d,%d,%d,%d,%.6e,%.6e,%d,\"%s\",%.6e,%d,%.3e,%.3e,%.3e,%.3e,%.3e\n", level.c_str(), nm, ne, f, l,
                         a.n_unknowns(), max_all, max_sym, n_bad, bad.c_str(), pm, pmi, mA, mB, mC, mD, mE);
            std::printf("%s %dx%d f %d l %d: max |r(M psi)| %.3e, symmetric rows <= %.3e, %d rows > 1e-10: %s\n"
                        "   psi0 mirror %.3e at i %d; coefficient mirror A %.1e B %.1e C %.1e D %.1e E %.1e\n",
                        level.c_str(), nm, ne, f, l, max_all, max_sym, n_bad, bad.c_str(), pm, pmi, mA, mB, mC, mD, mE);

            // the D experiment: the two transition points' D taken from the upper image (as built), the lower image,
            // or the mean of the two images (the same coefficients otherwise); the signed mirror defect a = psi - M psi
            {
                auto solve_with = [&](int mode) {
                    T::CoefficientFields c2 = cf;
                    for (int i : {f - 1, l + 1}) {
                        const double d0 = cf.D(i, 0), dJ = cf.D(i, J);
                        const bool mean_here = mode == 2 || (mode == 3 && i == f - 1) || (mode == 4 && i == l + 1);
                        const double v = mode == 1 ? d0 : mean_here ? 0.5 * (d0 + dJ) : dJ;
                        c2.D.v[c2.D.index(i, 0)] = v;
                        c2.D.v[c2.D.index(i, J)] = v;
                    }
                    const T::AssemblyResult a2 = T::assemble_from_coefficients(c2, metrics, bc);
                    const T::Field p2 = T::reconstruct(a2, T::solve(a2.matrix, a2.rhs));
                    T::Field d(nm, ne, 0.0);
                    for (int i = 0; i < nm; ++i)
                        for (int j = 0; j <= J; ++j) d.v[d.index(i, j)] = p2(i, j) - (1.0 - p2(i, J - j));
                    return d;
                };
                const T::Field a0 = solve_with(0), a1 = solve_with(1), a2 = solve_with(2), a3 = solve_with(3), a4 = solve_with(4);
                double m3 = 0, m4 = 0;
                for (std::size_t q = 0; q < a3.v.size(); ++q) { m3 = std::max(m3, std::abs(a3.v[q])); m4 = std::max(m4, std::abs(a4.v[q])); }
                double m0 = 0, m1 = 0, m2 = 0, flip = 0;
                for (std::size_t q = 0; q < a0.v.size(); ++q) {
                    m0 = std::max(m0, std::abs(a0.v[q]));
                    m1 = std::max(m1, std::abs(a1.v[q]));
                    m2 = std::max(m2, std::abs(a2.v[q]));
                    flip = std::max(flip, std::abs(a0.v[q] + a1.v[q]));
                }
                std::printf("   D experiment: max|psi - M psi| upper image %.3e, lower image %.3e (|a_up + a_low| %.3e), mean %.3e\n",
                            m0, m1, flip, m2);
                std::printf("   LE mean only %.3e, TE mean only %.3e\n", m3, m4);
                std::fprintf(fd, "%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.9e,%.9e,%.9e,%.9e\n", level.c_str(), m0, m1, flip, m2, m3, m4, cf.D(f - 1, 0),
                             cf.D(f - 1, J), cf.D(l + 1, 0), cf.D(l + 1, J));
                FILE* pa = std::fopen((out + "/defect_" + level + ".csv").c_str(), "w");
                std::fprintf(pa, "i,m,upper,lower,mean,le_only,te_only\n");
                for (int i = 0; i < nm; ++i) {
                    double e0 = 0, e1 = 0, e2 = 0, e3 = 0, e4 = 0;
                    for (int j = 0; j <= J; ++j) {
                        e0 = std::max(e0, std::abs(a0(i, j)));
                        e1 = std::max(e1, std::abs(a1(i, j)));
                        e2 = std::max(e2, std::abs(a2(i, j)));
                        e3 = std::max(e3, std::abs(a3(i, j)));
                        e4 = std::max(e4, std::abs(a4(i, j)));
                    }
                    std::fprintf(pa, "%d,%.9g,%.6e,%.6e,%.6e,%.6e,%.6e\n", i, g.m[static_cast<std::size_t>(i)], e0, e1, e2, e3, e4);
                }
                std::fclose(pa);
            }
            // coefficients and rows of the stations around the edges
            const std::vector<int> stations{f - 2, f - 1, f, f + 1, l - 1, l, l + 1, l + 2};
            for (int i : stations)
                for (int j = 0; j <= J; ++j)
                    std::fprintf(fc, "%s,%d,%s,%d,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e\n", level.c_str(), i, station(i).c_str(), j,
                                 cf.A(i, j), cf.B(i, j), cf.C(i, j), cf.D(i, j), cf.E(i, j), metrics.tan_beta(i, j),
                                 metrics.S[static_cast<std::size_t>(i)], metrics.dS_dm[static_cast<std::size_t>(i)]);
            // a row as offsets (di, dj), dj unwrapped across the periodic line (column (k, 1) seen from J is dj +1)
            auto row_of = [&](int i, int j, double* rhs, std::string* kind) {
                std::map<Off, std::pair<double, T::Node>> m;
                const int k = T::full_index(i, j, nm, ne);
                const int r = a.full_to_active[static_cast<std::size_t>(k)];
                if (r < 0) return m;
                *rhs = a.rhs[static_cast<std::size_t>(r)];
                *kind = T::row_kind_name(a.row_kind[static_cast<std::size_t>(r)]);
                for (RowMajor::InnerIterator it(F, r); it; ++it) {
                    const T::Node n = T::node_of(a.active_nodes[static_cast<std::size_t>(it.col())], nm, ne);
                    int dj = n.j - j;
                    if (dj < -J / 2) dj += J;
                    if (dj > J / 2) dj -= J;
                    m[{n.i - i, dj}] = {it.value(), n};
                }
                return m;
            };
            for (int i : stations)
                for (int j = 0; j <= J; ++j) {
                    double rhs = 0, rhs_m = 0;
                    std::string kind, kind_m;
                    const auto row = row_of(i, j, &rhs, &kind);
                    // the mirror partner: (i, J - j); a periodic PDE row at (i, J) is its own partner (the line maps onto itself)
                    const int jm = (kind.rfind("periodic", 0) == 0 && j == J) ? J : J - j;
                    const auto mir = row_of(i, jm, &rhs_m, &kind_m);
                    std::map<Off, int> keys;
                    for (const auto& [o, v] : row) keys[o] = 1;
                    for (const auto& [o, v] : mir) keys[{o.di, -o.dj}] = 1;
                    for (const auto& [o, unused] : keys) {
                        const auto p = row.find(o);
                        const auto q = mir.find({o.di, -o.dj});
                        const double cv = p == row.end() ? 0.0 : p->second.first;
                        const double mv = q == mir.end() ? 0.0 : q->second.first;
                        const T::Node n = p != row.end() ? p->second.second : T::Node{i + o.di, -1};
                        std::fprintf(fw, "%s,%d,%s,%d,%s,%.9e,%d,%d,%d,%d,%.12e,%.12e,%.6e\n", level.c_str(), i, station(i).c_str(), j,
                                     kind.c_str(), rhs, o.di, o.dj, n.i, n.j, cv, mv, cv - mv);
                    }
                }
        } catch (const std::exception& e) {
            std::printf("%s FAILED: %s\n", level.c_str(), e.what());
        }
    }
    std::fclose(fr);
    std::fclose(fs);
    std::fclose(fc);
    std::fclose(fw);
    std::fclose(fd);
    return 0;
}
