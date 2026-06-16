#include "tcb_spline/surface.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace tcb {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

std::uint32_t checked_vertex_index(std::size_t index) {
    if (index > static_cast<std::size_t>(
            std::numeric_limits<std::uint32_t>::max())) {
        throw std::overflow_error("mesh has too many vertices");
    }
    return static_cast<std::uint32_t>(index);
}

Vec3 tangent_at(
    const std::vector<Vec3>& points,
    std::size_t index,
    bool closed) {
    const std::size_t count = points.size();
    if (closed) {
        const Vec3 previous = points[(index + count - 1) % count];
        const Vec3 next = points[(index + 1) % count];
        return normalized(next - previous);
    }
    if (index == 0) {
        return normalized(points[1] - points[0]);
    }
    if (index + 1 == count) {
        return normalized(points[count - 1] - points[count - 2]);
    }
    return normalized(points[index + 1] - points[index - 1]);
}

Vec3 choose_initial_normal(const Vec3& tangent) {
    const Vec3 x_axis{1.0, 0.0, 0.0};
    const Vec3 y_axis{0.0, 1.0, 0.0};
    const Vec3 reference =
        std::abs(dot(tangent, x_axis)) < 0.8 ? x_axis : y_axis;
    return normalized(cross(reference, tangent));
}

Vec3 rotate_vector(
    const Vec3& value,
    const Vec3& axis,
    double cos_angle,
    double sin_angle) {
    return value * cos_angle +
        cross(axis, value) * sin_angle +
        axis * dot(axis, value) * (1.0 - cos_angle);
}

void add_quad(
    Mesh& mesh,
    std::uint32_t a,
    std::uint32_t b,
    std::uint32_t c,
    std::uint32_t d) {
    mesh.triangles.push_back({{a, b, c}});
    mesh.triangles.push_back({{a, c, d}});
}

}  // namespace

Mesh make_tube_surface(
    const std::vector<Vec3>& curve_points,
    const TubeOptions& options) {
    if (curve_points.size() < 2) {
        throw std::invalid_argument(
            "tube surface requires at least two curve points");
    }
    if (options.radius <= 0.0 || !std::isfinite(options.radius)) {
        throw std::invalid_argument("tube radius must be finite and positive");
    }
    if (options.radial_segments < 3) {
        throw std::invalid_argument(
            "tube radial_segments must be at least three");
    }

    const bool closed = options.curve_closed;
    const std::size_t ring_count = curve_points.size();
    Mesh mesh;
    mesh.vertices.reserve(ring_count * options.radial_segments + 2);

    std::vector<Vec3> tangents(ring_count);
    std::vector<Vec3> normals(ring_count);
    std::vector<Vec3> binormals(ring_count);
    for (std::size_t i = 0; i < ring_count; ++i) {
        tangents[i] = tangent_at(curve_points, i, closed);
        if (length_squared(tangents[i]) <=
            std::numeric_limits<double>::epsilon()) {
            tangents[i] = {0.0, 0.0, 1.0};
        }
    }

    normals[0] = choose_initial_normal(tangents[0]);
    binormals[0] = normalized(cross(tangents[0], normals[0]));
    for (std::size_t i = 1; i < ring_count; ++i) {
        const Vec3 axis = cross(tangents[i - 1], tangents[i]);
        const double axis_length = length(axis);
        if (axis_length <= 1e-12) {
            normals[i] = normals[i - 1];
        } else {
            const Vec3 unit_axis = axis / axis_length;
            const double cos_angle = std::max(
                -1.0,
                std::min(1.0, dot(tangents[i - 1], tangents[i])));
            normals[i] = normalized(rotate_vector(
                normals[i - 1],
                unit_axis,
                cos_angle,
                axis_length));
        }
        binormals[i] = normalized(cross(tangents[i], normals[i]));
        normals[i] = normalized(cross(binormals[i], tangents[i]));
    }

    for (std::size_t i = 0; i < ring_count; ++i) {
        for (std::size_t j = 0; j < options.radial_segments; ++j) {
            const double angle =
                2.0 * kPi * static_cast<double>(j) /
                static_cast<double>(options.radial_segments);
            const Vec3 offset =
                normals[i] * std::cos(angle) * options.radius +
                binormals[i] * std::sin(angle) * options.radius;
            mesh.vertices.push_back(curve_points[i] + offset);
        }
    }

    const std::size_t segment_count = closed ? ring_count : ring_count - 1;
    for (std::size_t i = 0; i < segment_count; ++i) {
        const std::size_t next_i = (i + 1) % ring_count;
        for (std::size_t j = 0; j < options.radial_segments; ++j) {
            const std::size_t next_j = (j + 1) % options.radial_segments;
            add_quad(
                mesh,
                checked_vertex_index(i * options.radial_segments + j),
                checked_vertex_index(next_i * options.radial_segments + j),
                checked_vertex_index(
                    next_i * options.radial_segments + next_j),
                checked_vertex_index(i * options.radial_segments + next_j));
        }
    }

    if (!closed && options.cap_ends) {
        const std::uint32_t start_center =
            checked_vertex_index(mesh.vertices.size());
        mesh.vertices.push_back(curve_points.front());
        const std::uint32_t end_center =
            checked_vertex_index(mesh.vertices.size());
        mesh.vertices.push_back(curve_points.back());

        const std::size_t end_ring = ring_count - 1;
        for (std::size_t j = 0; j < options.radial_segments; ++j) {
            const std::size_t next_j = (j + 1) % options.radial_segments;
            mesh.triangles.push_back({{
                start_center,
                checked_vertex_index(next_j),
                checked_vertex_index(j),
            }});
            mesh.triangles.push_back({{
                end_center,
                checked_vertex_index(
                    end_ring * options.radial_segments + j),
                checked_vertex_index(
                    end_ring * options.radial_segments + next_j),
            }});
        }
    }

    return mesh;
}

Mesh make_tube_surface(
    const SampledCurve& curve,
    const TubeOptions& options) {
    TubeOptions resolved = options;
    resolved.curve_closed = curve.closed;
    return make_tube_surface(curve.points, resolved);
}

Mesh make_loft_surface(
    const std::vector<SampledCurve>& profiles,
    const LoftOptions& options) {
    if (profiles.size() < 2) {
        throw std::invalid_argument(
            "loft surface requires at least two profiles");
    }
    const std::size_t profile_size = profiles.front().points.size();
    if (profile_size < 2) {
        throw std::invalid_argument(
            "loft profiles require at least two points");
    }
    for (const SampledCurve& profile : profiles) {
        if (profile.points.size() != profile_size) {
            throw std::invalid_argument(
                "all loft profiles must have the same sample count");
        }
    }

    Mesh mesh;
    mesh.vertices.reserve(profiles.size() * profile_size);
    for (const SampledCurve& profile : profiles) {
        mesh.vertices.insert(
            mesh.vertices.end(),
            profile.points.begin(),
            profile.points.end());
    }

    const std::size_t loft_segments =
        options.close_loft ? profiles.size() : profiles.size() - 1;
    const std::size_t profile_segments =
        options.close_profile ? profile_size : profile_size - 1;

    for (std::size_t i = 0; i < loft_segments; ++i) {
        const std::size_t next_i = (i + 1) % profiles.size();
        for (std::size_t j = 0; j < profile_segments; ++j) {
            const std::size_t next_j = (j + 1) % profile_size;
            add_quad(
                mesh,
                checked_vertex_index(i * profile_size + j),
                checked_vertex_index(next_i * profile_size + j),
                checked_vertex_index(next_i * profile_size + next_j),
                checked_vertex_index(i * profile_size + next_j));
        }
    }

    return mesh;
}

Mesh make_loft_surface(
    const std::vector<std::vector<Vec3>>& profile_control_points,
    bool profile_closed,
    std::size_t profile_intervals_per_segment,
    const TcbParameters& parameters,
    const LoftOptions& options) {
    std::vector<SampledCurve> profiles;
    profiles.reserve(profile_control_points.size());
    for (const std::vector<Vec3>& controls : profile_control_points) {
        profiles.push_back(sample_per_segment(
            controls,
            profile_intervals_per_segment,
            profile_closed,
            parameters));
    }
    return make_loft_surface(profiles, options);
}

}  // namespace tcb
