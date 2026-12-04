#ifndef GTOC_OPT_ASTRO_ORBIT_MATH_HPP
#define GTOC_OPT_ASTRO_ORBIT_MATH_HPP

#include <array>
#include <cmath>

/****************************************************************************
 * Utilitarios matematicos de baixa sobrecarga (sem alocacoes dinamicas)
 * adaptados de OrbitMath.h (Tsinghua University, LAD - Di Wu).
 ****************************************************************************/

namespace gtoc_opt::astro {

using Vec3 = std::array<double, 3>;
using Mat3 = std::array<std::array<double, 3>, 3>;

struct StateRV {
    Vec3 r{};  // Posicao heliocêntrica (m)
    Vec3 v{};  // Velocidade heliocêntrica (m/s)
};

struct OrbitalElements {
    double a{};            // Semi-eixo maior (m) ou q em parabola
    double e{};            // Excentricidade
    double i{};            // Inclinacao (rad)
    double omega_big{};    // Longitude do nodo ascendente (rad)
    double omega_small{};  // Argumento do periastro (rad)
    double f{};            // Anomalia verdadeira (rad)
};

inline Vec3 add(const Vec3& a, const Vec3& b) noexcept {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

inline Vec3 sub(const Vec3& a, const Vec3& b) noexcept {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline Vec3 negate(const Vec3& a) noexcept {
    return {-a[0], -a[1], -a[2]};
}

inline Vec3 scale(const Vec3& a, double s) noexcept {
    return {a[0] * s, a[1] * s, a[2] * s};
}

inline double dot(const Vec3& a, const Vec3& b) noexcept {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3 cross(const Vec3& a, const Vec3& b) noexcept {
    return {
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]
    };
}

inline double norm2_sq(const Vec3& a) noexcept {
    return dot(a, a);
}

inline double norm2(const Vec3& a) noexcept {
    return std::sqrt(norm2_sq(a));
}

inline bool normalize(const Vec3& a, Vec3& out) noexcept {
    const double n = norm2(a);
    if (!(n > 0.0) || !std::isfinite(n)) {
        return false;
    }
    const double inv = 1.0 / n;
    out = {a[0] * inv, a[1] * inv, a[2] * inv};
    return true;
}

inline Mat3 mat3_transpose(const Mat3& m) noexcept {
    Mat3 out{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out[i][j] = m[j][i];
        }
    }
    return out;
}

inline Vec3 mat3_vec_mul(const Mat3& m, const Vec3& v) noexcept {
    return {
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2]
    };
}

inline int sign(double x) noexcept {
    if (x > 0.0) return 1;
    if (x < 0.0) return -1;
    return 0;
}

inline bool is_finite(const Vec3& v) noexcept {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

inline bool is_finite(const StateRV& rv) noexcept {
    return is_finite(rv.r) && is_finite(rv.v);
}

}  // namespace gtoc_opt::astro

#endif  // GTOC_OPT_ASTRO_ORBIT_MATH_HPP
