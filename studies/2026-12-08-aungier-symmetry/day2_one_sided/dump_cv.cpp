// Scratch: the nodes of the very_coarse cambered Aungier grid and the faces of the general operator's
// control volumes at the four periodic transition classes (f-1 and l+1), for the figures.
#include "design/BladeDesign.hpp"
#include "turbolenza/BladeGenSource.hpp"
#include "turbolenza/Case.hpp"
#include "turbolenza/GeneralAdapter.hpp"
#include "turbolenza/GeneralOperator.hpp"
#include "turbolenza/Grid.hpp"

#include <cmath>
#include <cstdio>
#include <string>

namespace T = BladeGen::Turbolenza;
namespace D = BladeGen::Design;

int main(int argc, char** argv)
{
    const std::string out = argc > 1 ? argv[1] : ".";
    const std::string level = argc > 2 ? argv[2] : "very_coarse";
    D::Layer layer;
    layer.method = D::Method::Naca65;
    layer.naca.cl0 = 1.2;
    layer.naca.t_max_over_c = 0.10;
    layer.naca.variant = BladeGen::Naca::Variant::KovachSandercock;
    D::Evaluator ev;
    const T::BladeSection sec = T::section_from_layer(layer, ev);
    T::CaseSettings s;
    s.stagger_deg = 33.0;
    s.inlet_flow_angle_deg = 45.0;
    s.inlet_mach = 0.5;
    s.solidity = 1.0;
    s.grid_family = T::GridFamily::Aungier;
    s.grid_level = level;
    const T::Case c = T::build_case(s, sec);
    const T::Grid& g = c.grid;
    FILE* f = std::fopen((out + "/grid_" + level + ".csv").c_str(), "w");
    std::fprintf(f, "i,j,x,y,first_i,last_i,pitch\n");
    for (int i = 0; i < g.n_m(); ++i)
        for (int j = 0; j < g.n_eta(); ++j)
            std::fprintf(f, "%d,%d,%.12g,%.12g,%d,%d,%.12g\n", i, j, g.node_m(i, j), g.node_y(i, j), g.first_blade_i,
                         g.last_blade_i, g.pitch());
    std::fclose(f);
    const T::GeneralOperator op(T::mesh_from_grid(g, s.chord));
    const auto gcl = op.gcl_residual();
    FILE* q = std::fopen((out + "/cv_" + level + ".csv").c_str(), "w");
    std::fprintf(q, "station,rep_i,rep_j,face,closure,axis,sign,n_neighbours,x_n,y_n,x_t,y_t,G_nn,G_nt,gcl_x,gcl_y\n");
    const int J = g.n_eta() - 1;
    for (int i : {g.first_blade_i - 1, g.last_blade_i + 1}) {
        const int r = op.representative(op.node(0, i, J));
        const auto loc = op.location(r);
        int k = 0;
        for (const T::FaceGeometry& fg : op.faces(r))
            std::fprintf(q, "%d,%d,%d,%d,%d,%d,%d,%zu,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.3e,%.3e\n", i, loc[1], loc[2], k++,
                         fg.closure ? 1 : 0, fg.axis, fg.sign, fg.neighbours.size(), fg.x_n, fg.y_n, fg.x_t, fg.y_t, fg.G_nn,
                         fg.G_nt, gcl[static_cast<std::size_t>(r)][0], gcl[static_cast<std::size_t>(r)][1]);
    }
    std::fclose(q);
    std::printf("dumped %s: %d x %d, f %d, l %d\n", level.c_str(), g.n_m(), g.n_eta(), g.first_blade_i, g.last_blade_i);
    return 0;
}
