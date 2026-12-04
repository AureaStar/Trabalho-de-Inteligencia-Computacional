#include "astro/conic_flyby.hpp"

#include <algorithm>
#include <cmath>

/****************************************************************************
 * Adaptado de GTOC11_problem.cpp (Tsinghua University, LAD - Zhong Zhang).
 * Correcoes aplicadas:
 *  - Zero alocacoes dinamicas (uso exclusivo de Vec3 e Mat3 na stack).
 *  - Limite maximo de iteracoes (kMaxIter = 10000) em find_minimum.
 *  - Correcao da condicao degenerada em calc_trans_f2x e F1 == F2.
 ****************************************************************************/

namespace gtoc_opt::astro {
namespace {

void calc_trans_f2x(Vec3& r1, Vec3& r2, Vec3& r3, Mat3& tm) noexcept {
    Vec3 temp_x = sub(r2, r1);
    if (norm2(r1) == 0.0 && norm2(r2) == 0.0) {
        r1 = {0.0, 0.0, 0.0};
        r2 = {0.0, 0.0, 0.0};
        tm = {{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}};
        return;
    }

    Vec3 temp_z = cross(r1, r2);
    if (norm2(temp_z) == 0.0) {
        temp_z = {0.0, -temp_x[2], temp_x[1]};
        if (norm2(temp_z) == 0.0) {
            temp_z = {0.0, 0.0, 1.0};
        }
    }

    Vec3 temp_y = cross(temp_z, temp_x);
    const double c = norm2(temp_x) / 2.0;
    const Vec3 temp_o = scale(add(r1, r2), -0.5);

    r1 = {-c, 0.0, 0.0};
    r2 = {c, 0.0, 0.0};

    const double nx = norm2(temp_x);
    const double ny = norm2(temp_y);
    const double nz = norm2(temp_z);
    if (nx > 0.0) temp_x = scale(temp_x, 1.0 / nx);
    if (ny > 0.0) temp_y = scale(temp_y, 1.0 / ny);
    if (nz > 0.0) temp_z = scale(temp_z, 1.0 / nz);

    const Mat3 temp_tm{{
        {temp_x[0], temp_x[1], temp_x[2]},
        {temp_y[0], temp_y[1], temp_y[2]},
        {temp_z[0], temp_z[1], temp_z[2]}
    }};
    tm = mat3_transpose(temp_tm);
    r3 = mat3_vec_mul(temp_tm, temp_o);
}

bool verify_f_in_c(const Vec3& rc, double r, double c) noexcept {
    const double d1 = std::sqrt((rc[0] + c) * (rc[0] + c) + rc[1] * rc[1]);
    const double d2 = std::sqrt((rc[0] - c) * (rc[0] - c) + rc[1] * rc[1]);
    if (d1 <= r || d2 <= r) {
        return true;
    }
    const double dc = std::fabs(rc[1]);
    if (dc > r) {
        return false;
    }
    return (rc[0] * rc[0] - c * c) <= 0.0;
}

double compute_2a(double theta, double m, double n, double c, double r) noexcept {
    const double b1 = 2.0 * (m + c) * r;
    const double b2 = 2.0 * (m - c) * r;
    const double A = 2.0 * n * r;
    const double c1 = (m + c) * (m + c) + n * n + r * r;
    const double c2 = (m - c) * (m - c) + n * n + r * r;

    const double term1 = std::sqrt(std::max(0.0, A * std::sin(theta) + b1 * std::cos(theta) + c1));
    const double term2 = std::sqrt(std::max(0.0, A * std::sin(theta) + b2 * std::cos(theta) + c2));
    return term1 + term2;
}

double find_minimum_2a(double m, double n, double c, double r) noexcept {
    double a = (1.0 - 0.01) * kPi;
    double b = 1.501 * kPi;
    const double gr = (std::sqrt(5.0) + 1.0) / 2.0;

    double c_point = b - (b - a) / gr;
    double d_point = a + (b - a) / gr;

    constexpr int kMaxIter = 10000;
    constexpr double kTolerance = 1.0e-4;
    int iter = 0;
    double fc = 1.0;
    double fd = -1.0;
    while (std::fabs(fc - fd) > kTolerance && iter < kMaxIter) {
        fc = compute_2a(c_point, m, n, c, r);
        fd = compute_2a(d_point, m, n, c, r);
        if (!std::isfinite(fc) || !std::isfinite(fd)) {
            break;
        }
        if (fc < fd) {
            b = d_point;
        } else {
            a = c_point;
        }
        ++iter;
        c_point = b - (b - a) / gr;
        d_point = a + (b - a) / gr;
    }

    const double theta = 0.5 * (b + a);
    return compute_2a(theta, m, n, c, r);
}

double calc_eqn_x(double m, double n, double r, double c, double a) noexcept {
    const double mn_norm = std::sqrt(m * m + n * n);
    if (a == 0.0 || mn_norm == 0.0) {
        return (mn_norm > 0.0) ? m * (mn_norm - r) / mn_norm : 0.0;
    }

    const double c2 = c * c;
    const double c4 = c2 * c2;
    const double a2 = a * a;
    const double a4 = a2 * a2;
    const double a6 = a4 * a2;
    const double a8 = a4 * a4;
    const double m2 = m * m;
    const double m3 = m2 * m;
    const double m4 = m2 * m2;
    const double n2 = n * n;
    const double n4 = n2 * n2;
    const double r2 = r * r;
    const double r4 = r2 * r2;

    const double K1 = c4;
    const double K2 = -4.0 * a2 * c2 * m;
    const double K3 = 2.0 * a4 * c2 + 4.0 * a4 * m2 + 4.0 * a4 * n2 - 2.0 * a2 * c4 +
                      2.0 * a2 * c2 * m2 - 2.0 * a2 * c2 * n2 - 2.0 * a2 * c2 * r2;
    const double K4 = -4.0 * a6 * m + 4.0 * a4 * c2 * m - 4.0 * a4 * m3 -
                      4.0 * a4 * m * n2 + 4.0 * a4 * m * r2;
    const double K5 = a8 - 2.0 * a6 * c2 + 2.0 * a6 * m2 - 2.0 * a6 * n2 - 2.0 * a6 * r2 +
                      a4 * c4 - 2.0 * a4 * c2 * m2 + 2.0 * a4 * c2 * n2 + 2.0 * a4 * c2 * r2 +
                      a4 * m4 + 2.0 * a4 * m2 * n2 - 2.0 * a4 * m2 * r2 + a4 * n4 -
                      2.0 * a4 * n2 * r2 + a4 * r4;

    const double D = 3.0 * K2 * K2 - 8.0 * K1 * K3;
    const double E = -(K2 * K2 * K2) + 4.0 * K1 * K2 * K3 - 8.0 * K1 * K1 * K4;
    const double F = 3.0 * K2 * K2 * K2 * K2 + 16.0 * K1 * K1 * K3 * K3 -
                     16.0 * K1 * K2 * K2 * K3 + 16.0 * K1 * K1 * K2 * K4 -
                     64.0 * K1 * K1 * K1 * K5;
    const double A = D * D - 3.0 * F;
    const double B = D * F - 9.0 * E * E;

    if (A * B >= 0.0 || B == 0.0 || K1 == 0.0) {
        return m * (mn_norm - r) / mn_norm;
    }
    return (-K2 - 2.0 * A * E / B) / (4.0 * K1);
}

}  // namespace

ConicFlybyResult conic_flyby_dv(
    const Vec3& last_dv_end,
    const Vec3& next_dv_start,
    double max_rel_speed) noexcept {
    ConicFlybyResult res{};
    Vec3 f1 = negate(last_dv_end);
    Vec3 f2 = next_dv_start;
    Vec3 o{0.0, 0.0, 0.0};

    // Caso degenerado: focos coincidentes (F1 == F2)
    if (norm2(sub(f2, f1)) <= 1.0e-12) {
        const double dist = norm2(f1);
        if (dist <= max_rel_speed) {
            res.dv_in = {0.0, 0.0, 0.0};
            res.dv_out = {0.0, 0.0, 0.0};
            res.total_dv = 0.0;
            return res;
        }
        const double excess = dist - max_rel_speed;
        const Vec3 dir = scale(f1, 1.0 / dist);
        res.dv_in = scale(dir, -excess);
        res.dv_out = scale(dir, excess);
        res.total_dv = 2.0 * excess;
        return res;
    }

    Mat3 tm{};
    calc_trans_f2x(f1, f2, o, tm);
    const double c = std::fabs(f1[0]);

    Vec3 temp_dv1{};
    Vec3 temp_dv2{};

    if (verify_f_in_c(o, max_rel_speed, c)) {
        if (o[0] < c && o[0] > -c) {
            temp_dv1 = {o[0] + c, 0.0, 0.0};
            temp_dv2 = {c - o[0], 0.0, 0.0};
        } else if (std::sqrt((o[0] + c) * (o[0] + c) + o[1] * o[1]) > max_rel_speed) {
            temp_dv1 = {2.0 * c, 0.0, 0.0};
            temp_dv2 = {0.0, 0.0, 0.0};
        } else {
            temp_dv1 = {0.0, 0.0, 0.0};
            temp_dv2 = {2.0 * c, 0.0, 0.0};
        }
    } else {
        const double m = o[0];
        const double n = o[1];
        const double mn_norm = std::sqrt(m * m + n * n);
        const double a = find_minimum_2a(std::fabs(m), std::fabs(n), c, max_rel_speed) / 2.0;

        double temp_x = calc_eqn_x(m, n, max_rel_speed, c, a);
        if (std::fabs(temp_x - m) > max_rel_speed || !std::isfinite(a) || !std::isfinite(temp_x)) {
            temp_x = (mn_norm > 0.0) ? m * (mn_norm - max_rel_speed) / mn_norm : 0.0;
        }
        const double dy_sq = std::max(0.0, max_rel_speed * max_rel_speed - (temp_x - m) * (temp_x - m));
        double temp_y = 0.0;
        if (n != 0.0) {
            temp_y = n - std::fabs(n) * std::sqrt(dy_sq) / n;
        }
        temp_dv1 = {temp_x + c, temp_y, 0.0};
        temp_dv2 = {c - temp_x, -temp_y, 0.0};
    }

    res.dv_in = mat3_vec_mul(tm, temp_dv1);
    res.dv_out = mat3_vec_mul(tm, temp_dv2);
    res.total_dv = norm2(res.dv_in) + norm2(res.dv_out);
    return res;
}

}  // namespace gtoc_opt::astro
