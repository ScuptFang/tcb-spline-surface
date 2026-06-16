#pragma once

#include "tcb_spline/mesh.hpp"
#include "tcb_spline/tcb_spline.hpp"

#include <cstddef>
#include <vector>

namespace tcb {

struct TubeOptions {
    double radius = 0.05;
    std::size_t radial_segments = 16;
    bool curve_closed = false;
    bool cap_ends = true;
};

Mesh make_tube_surface(
    const std::vector<Vec3>& curve_points,
    const TubeOptions& options);

Mesh make_tube_surface(
    const SampledCurve& curve,
    const TubeOptions& options);

struct LoftOptions {
    bool close_profile = false;
    bool close_loft = false;
};

Mesh make_loft_surface(
    const std::vector<SampledCurve>& profiles,
    const LoftOptions& options = {});

Mesh make_loft_surface(
    const std::vector<std::vector<Vec3>>& profile_control_points,
    bool profile_closed,
    std::size_t profile_intervals_per_segment,
    const TcbParameters& parameters = {},
    const LoftOptions& options = {});

}  // namespace tcb
