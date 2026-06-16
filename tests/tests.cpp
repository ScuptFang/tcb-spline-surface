#include "tcb_spline/tcb_spline_surface.hpp"

#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void require_near(
    const tcb::Vec3& actual,
    const tcb::Vec3& expected,
    double tolerance,
    const std::string& message) {
    if (!tcb::nearly_equal(actual, expected, tolerance)) {
        throw std::runtime_error(message);
    }
}

std::vector<tcb::Vec3> open_controls() {
    return {
        {0.0, 0.0, 0.0},
        {1.0, 1.0, 0.0},
        {2.0, 0.0, 0.0},
        {3.0, 1.0, 0.0},
    };
}

std::vector<tcb::Vec3> closed_controls() {
    return {
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {-1.0, 0.0, 0.0},
        {0.0, -1.0, 0.0},
    };
}

void require_closed_edges(const tcb::Mesh& mesh, const std::string& label) {
    std::map<std::pair<std::uint32_t, std::uint32_t>, int> edge_counts;
    for (const tcb::Triangle& triangle : mesh.triangles) {
        for (int edge = 0; edge < 3; ++edge) {
            std::uint32_t a = triangle.vertices[edge];
            std::uint32_t b = triangle.vertices[(edge + 1) % 3];
            if (a > b) {
                std::swap(a, b);
            }
            ++edge_counts[{a, b}];
        }
    }
    for (const auto& entry : edge_counts) {
        require(
            entry.second == 2,
            label + " has a non-manifold boundary edge");
    }
}

void test_open_segment_sampling_indices() {
    const std::vector<tcb::Vec3> controls = open_controls();
    const tcb::SampledCurve sampled =
        tcb::sample_per_segment(controls, 3, false);

    require(!sampled.closed, "open sampled curve is marked closed");
    require(sampled.points.size() == 10, "open sample count is wrong");
    require(
        sampled.control_point_indices == std::vector<std::size_t>({0, 3, 6, 9}),
        "open control point index mapping is wrong");
    for (std::size_t i = 0; i < controls.size(); ++i) {
        require_near(
            sampled.points[sampled.control_point_indices[i]],
            controls[i],
            1e-12,
            "open control point was not preserved");
    }
}

void test_closed_segment_sampling_indices() {
    const std::vector<tcb::Vec3> controls = closed_controls();
    const tcb::SampledCurve sampled =
        tcb::sample_per_segment(controls, 4, true);

    require(sampled.closed, "closed sampled curve is not marked closed");
    require(sampled.points.size() == 16, "closed sample count is wrong");
    require(
        sampled.control_point_indices == std::vector<std::size_t>({0, 4, 8, 12}),
        "closed control point index mapping is wrong");
    for (std::size_t i = 0; i < controls.size(); ++i) {
        require_near(
            sampled.points[sampled.control_point_indices[i]],
            controls[i],
            1e-12,
            "closed control point was not preserved");
    }
    require(
        !tcb::nearly_equal(sampled.points.front(), sampled.points.back(), 1e-12),
        "closed sampling duplicated the first point at the end");
}

void test_tension_one_zeroes_tangents() {
    tcb::TcbParameters parameters;
    parameters.tension = 1.0;
    const tcb::TcbSpline spline(
        tcb::make_control_points(open_controls(), parameters),
        false);
    require_near(
        spline.derivative_segment(0, 0.0),
        {0.0, 0.0, 0.0},
        1e-12,
        "tension=1 should zero the outgoing tangent");
    require_near(
        spline.derivative_segment(0, 1.0),
        {0.0, 0.0, 0.0},
        1e-12,
        "tension=1 should zero the incoming tangent");
}

void test_global_uniform_spacing() {
    const std::vector<tcb::Vec3> controls = {
        {0.0, 0.0, 0.0},
        {1.0, 0.0, 0.0},
        {2.0, 0.0, 0.0},
        {3.0, 0.0, 0.0},
    };
    const tcb::SampledCurve sampled = tcb::sample_global_uniform(
        controls,
        false,
        {7, 4});
    require(sampled.points.size() == 7, "global sample count is wrong");
    for (std::size_t i = 1; i < sampled.points.size(); ++i) {
        require(
            std::abs(tcb::distance(sampled.points[i - 1], sampled.points[i]) -
                     0.5) < 1e-9,
            "global uniform spacing on a line is wrong");
    }
}

void test_tube_surface() {
    const tcb::SampledCurve sampled =
        tcb::sample_per_segment(open_controls(), 2, false);
    tcb::TubeOptions options;
    options.radius = 0.1;
    options.radial_segments = 8;
    options.cap_ends = true;
    const tcb::Mesh tube = tcb::make_tube_surface(sampled, options);
    require(
        tube.vertices.size() == sampled.points.size() * 8 + 2,
        "tube vertex count is wrong");
    require(
        tube.triangles.size() ==
            (sampled.points.size() - 1) * 8 * 2 + 8 * 2,
        "tube triangle count is wrong");
    require_closed_edges(tube, "capped tube");
}

void test_loft_surface() {
    const std::vector<tcb::Vec3> bottom = {
        {-1.0, -1.0, 0.0},
        {1.0, -1.0, 0.0},
        {1.0, 1.0, 0.0},
        {-1.0, 1.0, 0.0},
    };
    const std::vector<tcb::Vec3> top = {
        {-0.5, -0.5, 1.0},
        {0.5, -0.5, 1.0},
        {0.5, 0.5, 1.0},
        {-0.5, 0.5, 1.0},
    };
    const tcb::SampledCurve bottom_curve =
        tcb::sample_per_segment(bottom, 2, true);
    const tcb::SampledCurve top_curve =
        tcb::sample_per_segment(top, 2, true);
    tcb::LoftOptions options;
    options.close_profile = true;
    const tcb::Mesh loft =
        tcb::make_loft_surface({bottom_curve, top_curve}, options);
    require(
        loft.vertices.size() == 16,
        "loft vertex count is wrong");
    require(
        loft.triangles.size() == 16,
        "loft triangle count is wrong");
}

}  // namespace

int main() {
    try {
        test_open_segment_sampling_indices();
        test_closed_segment_sampling_indices();
        test_tension_one_zeroes_tangents();
        test_global_uniform_spacing();
        test_tube_surface();
        test_loft_surface();
        std::cout << "All tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}
