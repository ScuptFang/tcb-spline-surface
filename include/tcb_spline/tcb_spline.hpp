#pragma once

#include "tcb_spline/math.hpp"

#include <cstddef>
#include <vector>

namespace tcb {

struct TcbParameters {
    double tension = 0.0;
    double continuity = 0.0;
    double bias = 0.0;
};

struct ControlPoint {
    Vec3 position;
    TcbParameters parameters;
};

struct SampledCurve {
    std::vector<Vec3> points;
    std::vector<std::size_t> control_point_indices;
    bool closed = false;
};

struct GlobalSampleOptions {
    std::size_t sample_count = 64;
    std::size_t arc_length_subdivisions_per_segment = 32;
};

class TcbSpline {
public:
    TcbSpline(std::vector<ControlPoint> control_points, bool closed);

    bool closed() const {
        return closed_;
    }

    std::size_t control_point_count() const {
        return points_.size();
    }

    std::size_t segment_count() const;

    const std::vector<ControlPoint>& control_points() const {
        return points_;
    }

    Vec3 evaluate_segment(std::size_t segment, double u) const;
    Vec3 derivative_segment(std::size_t segment, double u) const;

    SampledCurve sample_per_segment(
        std::size_t intervals_per_segment) const;

    SampledCurve sample_global_uniform(
        const GlobalSampleOptions& options) const;

private:
    Vec3 position_at(long long index) const;
    const TcbParameters& parameters_at(std::size_t index) const;
    Vec3 outgoing_tangent(std::size_t index) const;
    Vec3 incoming_tangent(std::size_t index) const;

    std::vector<ControlPoint> points_;
    bool closed_ = false;
};

std::vector<ControlPoint> make_control_points(
    const std::vector<Vec3>& positions,
    const TcbParameters& parameters = {});

SampledCurve sample_per_segment(
    const std::vector<Vec3>& positions,
    std::size_t intervals_per_segment,
    bool closed,
    const TcbParameters& parameters = {});

SampledCurve sample_global_uniform(
    const std::vector<Vec3>& positions,
    bool closed,
    const GlobalSampleOptions& options,
    const TcbParameters& parameters = {});

}  // namespace tcb
