#include "tcb_spline/tcb_spline.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace tcb {
namespace {

double clamp01(double value) {
    return std::max(0.0, std::min(1.0, value));
}

std::size_t wrap_index(long long index, std::size_t size) {
    const long long count = static_cast<long long>(size);
    long long result = index % count;
    if (result < 0) {
        result += count;
    }
    return static_cast<std::size_t>(result);
}

}  // namespace

TcbSpline::TcbSpline(std::vector<ControlPoint> control_points, bool closed)
    : points_(std::move(control_points)), closed_(closed) {
    if (points_.size() < 2) {
        throw std::invalid_argument(
            "TCB spline requires at least two control points");
    }
}

std::size_t TcbSpline::segment_count() const {
    return closed_ ? points_.size() : points_.size() - 1;
}

Vec3 TcbSpline::position_at(long long index) const {
    if (closed_) {
        return points_[wrap_index(index, points_.size())].position;
    }
    if (index < 0) {
        return points_.front().position;
    }
    if (index >= static_cast<long long>(points_.size())) {
        return points_.back().position;
    }
    return points_[static_cast<std::size_t>(index)].position;
}

const TcbParameters& TcbSpline::parameters_at(std::size_t index) const {
    return points_[index].parameters;
}

Vec3 TcbSpline::outgoing_tangent(std::size_t index) const {
    const TcbParameters& p = parameters_at(index);
    const Vec3 previous =
        position_at(static_cast<long long>(index) - 1);
    const Vec3 current = points_[index].position;
    const Vec3 next =
        position_at(static_cast<long long>(index) + 1);

    const double scale = 0.5 * (1.0 - p.tension);
    const double a =
        scale * (1.0 + p.continuity) * (1.0 + p.bias);
    const double b =
        scale * (1.0 - p.continuity) * (1.0 - p.bias);
    return (current - previous) * a + (next - current) * b;
}

Vec3 TcbSpline::incoming_tangent(std::size_t index) const {
    const TcbParameters& p = parameters_at(index);
    const Vec3 previous =
        position_at(static_cast<long long>(index) - 1);
    const Vec3 current = points_[index].position;
    const Vec3 next =
        position_at(static_cast<long long>(index) + 1);

    const double scale = 0.5 * (1.0 - p.tension);
    const double a =
        scale * (1.0 - p.continuity) * (1.0 + p.bias);
    const double b =
        scale * (1.0 + p.continuity) * (1.0 - p.bias);
    return (current - previous) * a + (next - current) * b;
}

Vec3 TcbSpline::evaluate_segment(std::size_t segment, double u) const {
    if (segment >= segment_count()) {
        throw std::out_of_range("TCB segment index is out of range");
    }
    u = clamp01(u);

    const std::size_t next =
        closed_ ? (segment + 1) % points_.size() : segment + 1;
    const Vec3 p0 = points_[segment].position;
    const Vec3 p1 = points_[next].position;
    const Vec3 m0 = outgoing_tangent(segment);
    const Vec3 m1 = incoming_tangent(next);

    const double u2 = u * u;
    const double u3 = u2 * u;
    const double h00 = 2.0 * u3 - 3.0 * u2 + 1.0;
    const double h10 = u3 - 2.0 * u2 + u;
    const double h01 = -2.0 * u3 + 3.0 * u2;
    const double h11 = u3 - u2;
    return p0 * h00 + m0 * h10 + p1 * h01 + m1 * h11;
}

Vec3 TcbSpline::derivative_segment(std::size_t segment, double u) const {
    if (segment >= segment_count()) {
        throw std::out_of_range("TCB segment index is out of range");
    }
    u = clamp01(u);

    const std::size_t next =
        closed_ ? (segment + 1) % points_.size() : segment + 1;
    const Vec3 p0 = points_[segment].position;
    const Vec3 p1 = points_[next].position;
    const Vec3 m0 = outgoing_tangent(segment);
    const Vec3 m1 = incoming_tangent(next);

    const double u2 = u * u;
    const double h00 = 6.0 * u2 - 6.0 * u;
    const double h10 = 3.0 * u2 - 4.0 * u + 1.0;
    const double h01 = -6.0 * u2 + 6.0 * u;
    const double h11 = 3.0 * u2 - 2.0 * u;
    return p0 * h00 + m0 * h10 + p1 * h01 + m1 * h11;
}

SampledCurve TcbSpline::sample_per_segment(
    std::size_t intervals_per_segment) const {
    if (intervals_per_segment == 0) {
        throw std::invalid_argument(
            "intervals_per_segment must be greater than zero");
    }

    SampledCurve result;
    result.closed = closed_;
    result.control_point_indices.assign(
        points_.size(),
        std::numeric_limits<std::size_t>::max());

    if (closed_) {
        result.points.reserve(segment_count() * intervals_per_segment);
        for (std::size_t segment = 0; segment < segment_count(); ++segment) {
            result.control_point_indices[segment] = result.points.size();
            for (std::size_t step = 0;
                 step < intervals_per_segment;
                 ++step) {
                const double u =
                    static_cast<double>(step) /
                    static_cast<double>(intervals_per_segment);
                result.points.push_back(evaluate_segment(segment, u));
            }
        }
    } else {
        result.points.reserve(segment_count() * intervals_per_segment + 1);
        for (std::size_t segment = 0; segment < segment_count(); ++segment) {
            result.control_point_indices[segment] = result.points.size();
            for (std::size_t step = 0;
                 step < intervals_per_segment;
                 ++step) {
                const double u =
                    static_cast<double>(step) /
                    static_cast<double>(intervals_per_segment);
                result.points.push_back(evaluate_segment(segment, u));
            }
        }
        result.control_point_indices.back() = result.points.size();
        result.points.push_back(
            evaluate_segment(segment_count() - 1, 1.0));
    }

    return result;
}

SampledCurve TcbSpline::sample_global_uniform(
    const GlobalSampleOptions& options) const {
    if (options.sample_count == 0) {
        throw std::invalid_argument("sample_count must be greater than zero");
    }
    if (!closed_ && options.sample_count < 2) {
        throw std::invalid_argument(
            "open global sampling requires at least two samples");
    }
    if (options.arc_length_subdivisions_per_segment == 0) {
        throw std::invalid_argument(
            "arc length subdivisions must be greater than zero");
    }

    struct Lookup {
        double distance = 0.0;
        Vec3 point;
    };

    std::vector<Lookup> table;
    table.reserve(
        segment_count() * options.arc_length_subdivisions_per_segment + 1);

    Vec3 previous = evaluate_segment(0, 0.0);
    table.push_back({0.0, previous});
    double accumulated = 0.0;
    for (std::size_t segment = 0; segment < segment_count(); ++segment) {
        for (std::size_t step = 1;
             step <= options.arc_length_subdivisions_per_segment;
             ++step) {
            const double u =
                static_cast<double>(step) /
                static_cast<double>(
                    options.arc_length_subdivisions_per_segment);
            const Vec3 current = evaluate_segment(segment, u);
            accumulated += distance(previous, current);
            table.push_back({accumulated, current});
            previous = current;
        }
    }

    if (accumulated <= std::numeric_limits<double>::epsilon()) {
        throw std::invalid_argument("curve length is degenerate");
    }

    SampledCurve result;
    result.closed = closed_;
    result.points.reserve(options.sample_count);

    for (std::size_t sample = 0; sample < options.sample_count; ++sample) {
        double target = 0.0;
        if (closed_) {
            target =
                accumulated * static_cast<double>(sample) /
                static_cast<double>(options.sample_count);
        } else {
            target =
                accumulated * static_cast<double>(sample) /
                static_cast<double>(options.sample_count - 1);
        }

        const auto upper = std::lower_bound(
            table.begin(),
            table.end(),
            target,
            [](const Lookup& entry, double value) {
                return entry.distance < value;
            });
        if (upper == table.begin()) {
            result.points.push_back(table.front().point);
        } else if (upper == table.end()) {
            result.points.push_back(
                closed_ ? table.front().point : table.back().point);
        } else {
            const Lookup& b = *upper;
            const Lookup& a = *(upper - 1);
            const double span = b.distance - a.distance;
            const double t = span <= std::numeric_limits<double>::epsilon()
                ? 0.0
                : (target - a.distance) / span;
            result.points.push_back(lerp(a.point, b.point, t));
        }
    }

    return result;
}

std::vector<ControlPoint> make_control_points(
    const std::vector<Vec3>& positions,
    const TcbParameters& parameters) {
    std::vector<ControlPoint> result;
    result.reserve(positions.size());
    for (const Vec3& position : positions) {
        result.push_back({position, parameters});
    }
    return result;
}

SampledCurve sample_per_segment(
    const std::vector<Vec3>& positions,
    std::size_t intervals_per_segment,
    bool closed,
    const TcbParameters& parameters) {
    return TcbSpline(
        make_control_points(positions, parameters), closed)
        .sample_per_segment(intervals_per_segment);
}

SampledCurve sample_global_uniform(
    const std::vector<Vec3>& positions,
    bool closed,
    const GlobalSampleOptions& options,
    const TcbParameters& parameters) {
    return TcbSpline(
        make_control_points(positions, parameters), closed)
        .sample_global_uniform(options);
}

}  // namespace tcb
