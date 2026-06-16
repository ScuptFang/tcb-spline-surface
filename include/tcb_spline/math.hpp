#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

namespace tcb {

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    Vec3() = default;
    Vec3(double x_value, double y_value, double z_value)
        : x(x_value), y(y_value), z(z_value) {}

    double& operator[](int axis) {
        return axis == 0 ? x : (axis == 1 ? y : z);
    }

    double operator[](int axis) const {
        return axis == 0 ? x : (axis == 1 ? y : z);
    }
};

inline Vec3 operator+(const Vec3& a, const Vec3& b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

inline Vec3 operator-(const Vec3& a, const Vec3& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

inline Vec3 operator-(const Vec3& value) {
    return {-value.x, -value.y, -value.z};
}

inline Vec3 operator*(const Vec3& value, double scalar) {
    return {value.x * scalar, value.y * scalar, value.z * scalar};
}

inline Vec3 operator*(double scalar, const Vec3& value) {
    return value * scalar;
}

inline Vec3 operator/(const Vec3& value, double scalar) {
    return {value.x / scalar, value.y / scalar, value.z / scalar};
}

inline Vec3& operator+=(Vec3& a, const Vec3& b) {
    a.x += b.x;
    a.y += b.y;
    a.z += b.z;
    return a;
}

inline bool operator==(const Vec3& a, const Vec3& b) {
    return a.x == b.x && a.y == b.y && a.z == b.z;
}

inline double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    };
}

inline double length_squared(const Vec3& value) {
    return dot(value, value);
}

inline double length(const Vec3& value) {
    return std::sqrt(length_squared(value));
}

inline Vec3 normalized(const Vec3& value) {
    const double value_length = length(value);
    if (value_length <= std::numeric_limits<double>::epsilon()) {
        return {};
    }
    return value / value_length;
}

inline double distance(const Vec3& a, const Vec3& b) {
    return length(a - b);
}

inline Vec3 lerp(const Vec3& a, const Vec3& b, double t) {
    return a + (b - a) * t;
}

inline bool nearly_equal(
    double a,
    double b,
    double tolerance = 1e-9) {
    return std::abs(a - b) <= tolerance;
}

inline bool nearly_equal(
    const Vec3& a,
    const Vec3& b,
    double tolerance = 1e-9) {
    return nearly_equal(a.x, b.x, tolerance) &&
        nearly_equal(a.y, b.y, tolerance) &&
        nearly_equal(a.z, b.z, tolerance);
}

}  // namespace tcb
