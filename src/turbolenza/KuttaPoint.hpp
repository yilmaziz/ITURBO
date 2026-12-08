/// @file turbolenza/KuttaPoint.hpp
/// @brief Where the general solver's Kutta condition compares the wall speeds, and the two nodes it found
///        (GeneralSolver.hpp general_trailing_edge).  Not in v1.  No dependencies, so Case.hpp can carry both.
#pragma once

namespace BladeGen::Turbolenza {

/// Where the Kutta condition compares the two wall speeds (not in v1; Aungier 2003 Eq. 5-34 compares them "at the
/// trailing edge", which on a round trailing edge meshed with the TE point as one wall node is a single node):
///  * Tags: the mesh's two trailing-edge tags, as given (the default; bit for bit the solve before this option);
///  * WallNodesUpstream: on each surface the wall node `wall_nodes` steps from that surface's trailing-edge tag
///    toward its leading-edge tag, along the surface's own wall (general_wall_chain);
///  * ChordFraction: on each surface the wall node nearest the chordwise position x_c (nodes only, no
///    interpolation; the x/c reached is reported in GeneralTrailingEdge).  Chordwise: the projection of (m, r theta)
///    on the chord from the midpoint of the two leading-edge tags to the midpoint of the two trailing-edge tags.
/// The rest of the correction (dm to the upstream wall neighbour, cos beta of the wall, the passage width S between
/// the two nodes) is formed at the selected nodes as at the tags.
enum class KuttaPointKind { Tags, WallNodesUpstream, ChordFraction };

[[nodiscard]] constexpr const char* kutta_point_kind_name(KuttaPointKind k) noexcept
{
    return k == KuttaPointKind::Tags ? "tags" : k == KuttaPointKind::WallNodesUpstream ? "wall_nodes_upstream" : "chord_fraction";
}

struct KuttaPoint
{
    KuttaPointKind kind = KuttaPointKind::Tags;
    int wall_nodes = 1;  ///< WallNodesUpstream: >= 1, and short of the leading edge on both surfaces
    double x_c = 0.99;   ///< ChordFraction: in (0, 1]
};

/// The two trailing-edge nodes of the Kutta condition and their geometry.
struct GeneralTrailingEdge
{
    int suction = -1, pressure = -1;   ///< nodes
    int plus = -1, minus = -1;         ///< the +theta- and -theta-facing sides (one of suction / pressure each)
    double passage_width = 0.0;        ///< S = r (theta_- + pitch - theta_+) [m]
    double dm = 0.0;                   ///< mean m distance to the upstream wall neighbours [m]
    double cos_plus = 0.0, cos_minus = 0.0;
    KuttaPointKind kind = KuttaPointKind::Tags;
    int suction_from_tag = 0, pressure_from_tag = 0;  ///< wall nodes between each selected node and its TE tag
    double x_c_suction = 0.0, x_c_pressure = 0.0;      ///< chordwise x/c of the two nodes (see KuttaPoint); NaN: no chord
};

}  // namespace BladeGen::Turbolenza
