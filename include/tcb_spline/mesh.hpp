#pragma once

#include "tcb_spline/math.hpp"

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace tcb {

struct Triangle {
    std::array<std::uint32_t, 3> vertices{};
};

struct Mesh {
    std::vector<Vec3> vertices;
    std::vector<Triangle> triangles;

    bool empty() const {
        return vertices.empty() || triangles.empty();
    }
};

void save_obj(const Mesh& mesh, const std::string& path);

}  // namespace tcb
