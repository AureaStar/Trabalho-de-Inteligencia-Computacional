#include "astro/kepler.hpp"

#include <cmath>

#include "astro/constants.hpp"

/****************************************************************************
 * Adaptado de OrbitFun.cpp (Tsinghua University, LAD - Di Wu).
 * Mantem a mesma formulacao matematica com tipos de valor e zero alocacoes.
 ****************************************************************************/

namespace gtoc_opt::astro {

double E_to_f(bool& ok, double E, double e) noexcept {
    if (e < 0.0 || !std::isfinite(E) || !std::isfinite(e)) {
        ok = false;
        return E;
    }

    double f = 0.0;
    if (e >= 0.0 && e < 1.0) {
        double E0 = std::fmod(E, kTwoPi);
        if (E0 > kPi) {
            E0 -= kTwoPi;
        }
        if (E0 < -kPi) {
            E0 += kTwoPi;
        }
        f = 2.0 * std::atan(std::sqrt((1.0 + e) / (1.0 - e)) * std::tan(0.5 * E0));
        f = f + E - E0;
    } else if (e > 1.0) {
        f = 2.0 * std::atan(std::sqrt((e + 1.0) / (e - 1.0)) * std::tanh(0.5 * E));
    } else {
        f = E;
    }
    ok = std::isfinite(f);
    return f;
}

double E_to_M(bool& ok, double E, double e) noexcept {
    if (e < 0.0 || !std::isfinite(E) || !std::isfinite(e)) {
        ok = false;
        return E;
    }

    double M = 0.0;
    if (e >= 0.0 && e < 1.0) {
        const double E0 = std::fmod(E, kTwoPi);
        M = E0 - e * std::sin(E0);
        M = M + E - E0;
    } else if (e > 1.0) {
        M = e * std::sinh(E) - E;
    } else {
        M = E;
    }
    ok = std::isfinite(M);
    return M;
}

double f_to_E(bool& ok, double f, double e) noexcept {
    if (e < 0.0 || !std::isfinite(f) || !std::isfinite(e)) {
        ok = false;
        return f;
    }

    double E = 0.0;
    if (e >= 0.0 && e < 1.0) {
        double f0 = std::fmod(f, kTwoPi);
        if (f0 > kPi) {
            f0 -= kTwoPi;
        }
        if (f0 < -kPi) {
            f0 += kTwoPi;
        }
        E = 2.0 * std::atan(std::sqrt((1.0 - e) / (1.0 + e)) * std::tan(0.5 * f0));
        E += f - f0;
    } else if (e > 1.0) {
        const double limit = kPi - std::acos(1.0 / e);
        if (f > limit || f < -limit) {
            ok = false;
            return f;
        }
        E = 2.0 * std::atanh(std::sqrt((e - 1.0) / (1.0 + e)) * std::tan(0.5 * f));
    } else {
        E = f;
    }
    ok = std::isfinite(E);
    return E;
}

double M_to_E(bool& ok, double M, double e, int max_iter, double epsilon) noexcept {
    if (epsilon <= 0.0 || max_iter < 1 || e < 0.0 || !std::isfinite(M) || !std::isfinite(e)) {
        ok = false;
        return M;
    }

    double E = 0.0;
    double delta3 = 1.0;
    int iter = 0;

    if (e >= 0.0 && e < 1.0) {
        double RM = std::fmod(M, kTwoPi);
        if (RM < 0.0) {
            RM += kTwoPi;
        }
        const double sinRM = std::sin(RM);
        E = RM + 0.85 * e * static_cast<double>(sign(sinRM));
        while (std::fabs(delta3) >= epsilon && iter < max_iter) {
            const double minus = E - e * std::sin(E) - RM;
            const double d_minus = 1.0 - e * std::cos(E);
            const double dd_minus = e * std::sin(E);
            const double ddd_minus = e * std::cos(E);
            const double delta1 = -minus / d_minus;
            const double delta2 = -minus / (d_minus + 0.5 * delta1 * dd_minus);
            delta3 = -minus / (d_minus + 0.5 * delta2 * dd_minus + (1.0 / 6.0) * delta2 * delta2 * ddd_minus);
            E += delta3;
            ++iter;
        }
        E = E + M - RM;
    } else if (e > 1.0) {
        E = std::asinh(M / e);
        while (std::fabs(delta3) >= epsilon && iter < max_iter) {
            const double minus = e * std::sinh(E) - E - M;
            const double d_minus = e * std::cosh(E) - 1.0;
            const double dd_minus = e * std::sinh(E);
            const double ddd_minus = e * std::cosh(E);
            const double delta1 = -minus / d_minus;
            const double delta2 = -minus / (d_minus + 0.5 * delta1 * dd_minus);
            delta3 = -minus / (d_minus + 0.5 * delta2 * dd_minus + (1.0 / 6.0) * delta2 * delta2 * ddd_minus);
            E += delta3;
            ++iter;
        }
    } else {
        E = M;
    }

    if (((e >= 0.0 && e < 1.0) || (e > 1.0)) && std::fabs(delta3) >= 5.0 * epsilon && iter >= max_iter) {
        ok = false;
        return M;
    }
    ok = std::isfinite(E);
    return E;
}

double propagate_true_anomaly(
    bool& ok,
    double f0,
    double dt_sec,
    double a,
    double e,
    double mu,
    int max_iter,
    double epsilon) noexcept {
    if (mu <= 0.0 || max_iter < 1 || a <= 0.0 || e < 0.0 || !std::isfinite(dt_sec)) {
        ok = false;
        return f0;
    }

    double ft = 0.0;
    if ((e >= 0.0 && e < 1.0) || (e > 1.0)) {
        double E = f_to_E(ok, f0, e);
        if (!ok) return f0;
        double M = E_to_M(ok, E, e);
        if (!ok) return f0;
        M += std::sqrt(mu / (a * a * a)) * dt_sec;
        E = M_to_E(ok, M, e, max_iter, epsilon);
        if (!ok) return f0;
        ft = E_to_f(ok, E, e);
        if (!ok) return f0;
    } else {
        if ((f0 < -kPi) || (f0 > kPi)) {
            ok = false;
            return f0;
        }
        const double half_tan = std::tan(0.5 * f0);
        const double B = 0.75 * std::sqrt(2.0 * mu / (a * a * a)) * dt_sec +
                         0.5 * half_tan * (half_tan * half_tan + 3.0);
        const double B1B = B + std::sqrt(1.0 + B * B);
        double tanv = 0.0;
        if (std::fabs(dt_sec) < kTwoPi * std::sqrt((a * a * a) / mu) / 1000.0) {
            const double A = std::pow(B1B, 2.0 / 3.0);
            tanv = 2.0 * A * B / (1.0 + (1.0 + A) * A);
        } else {
            const double temp = std::pow(B1B, 1.0 / 3.0);
            tanv = temp - 1.0 / temp;
        }
        ft = 2.0 * std::atan(tanv);
    }
    ok = std::isfinite(ft);
    return ft;
}

bool coe_to_rv(const OrbitalElements& coe, double mu, StateRV& out_rv) noexcept {
    if (mu <= 0.0 || coe.a <= 0.0 || coe.e < 0.0 || coe.i < 0.0 || coe.i > kPi) {
        return false;
    }
    if ((coe.e * std::cos(coe.f)) < -1.0) {
        return false;
    }

    double p = coe.a * std::fabs(1.0 - coe.e * coe.e);
    if (coe.e == 1.0) {
        p = 2.0 * coe.a;
    }

    const double sini = std::sin(coe.i);
    const double cosi = std::cos(coe.i);
    const double sinO = std::sin(coe.omega_big);
    const double cosO = std::cos(coe.omega_big);
    const double sino = std::sin(coe.omega_small);
    const double coso = std::cos(coe.omega_small);

    const Vec3 h_vec{sini * sinO, -sini * cosO, cosi};
    const Vec3 p_vec{
        cosO * coso - sinO * sino * cosi,
        sinO * coso + cosO * sino * cosi,
        sino * sini
    };
    const Vec3 q_vec = cross(h_vec, p_vec);

    double r = 0.0;
    const double denom = 1.0 + coe.e * std::cos(coe.f);
    if (denom <= 0.0) {
        r = 1.0e308;
    } else {
        r = p / denom;
    }

    const double cosf = std::cos(coe.f);
    const double sinf = std::sin(coe.f);
    const double v_scale = std::sqrt(mu / p);
    for (int idx = 0; idx < 3; ++idx) {
        out_rv.r[idx] = r * (cosf * p_vec[idx] + sinf * q_vec[idx]);
        out_rv.v[idx] = v_scale * (-sinf * p_vec[idx] + (cosf + coe.e) * q_vec[idx]);
    }
    return is_finite(out_rv);
}

bool rv_to_coe(const StateRV& rv, double mu, OrbitalElements& out_coe) noexcept {
    if (mu <= 0.0 || !is_finite(rv)) {
        return false;
    }

    const double radius = norm2(rv.r);
    const double velocity = norm2(rv.v);
    if (radius <= 0.0 || velocity <= 0.0) {
        return false;
    }

    const Vec3 unit_r = scale(rv.r, 1.0 / radius);
    const Vec3 unit_v = scale(rv.v, 1.0 / velocity);
    const Vec3 h_raw = cross(unit_r, unit_v);
    const double h_norm = norm2(h_raw);
    const double h = radius * velocity * h_norm;
    if (!(h > 0.0)) {
        return false;
    }
    const Vec3 unit_h = scale(h_raw, 1.0 / h_norm);

    const Vec3 e_cross = cross(unit_v, unit_h);
    const double vh_mu = velocity * h / mu;
    const Vec3 e_vec{
        vh_mu * e_cross[0] - unit_r[0],
        vh_mu * e_cross[1] - unit_r[1],
        vh_mu * e_cross[2] - unit_r[2]
    };

    out_coe.e = norm2(e_vec);
    const double p = (h * h) / mu;
    if (out_coe.e == 1.0) {
        out_coe.a = 0.5 * p;
    } else {
        out_coe.a = p / std::fabs(1.0 - out_coe.e * out_coe.e);
    }

    const bool has_ecc = (out_coe.e > 0.0);
    Vec3 unit_e{};
    if (has_ecc) {
        unit_e = scale(e_vec, 1.0 / out_coe.e);
    }

    double uz = unit_h[2];
    if (uz > 1.0) uz = 1.0;
    if (uz < -1.0) uz = -1.0;
    out_coe.i = std::acos(uz);

    const Vec3 unit_n{-unit_h[1], unit_h[0], 0.0};
    if (norm2(unit_n) == 0.0) {
        out_coe.omega_big = 0.0;
        if (!has_ecc) {
            out_coe.omega_small = 0.0;
            out_coe.f = std::atan2(unit_r[1] * unit_h[2], unit_r[0]);
        } else {
            const Vec3 temp = cross(unit_e, unit_r);
            out_coe.omega_small = std::atan2(unit_e[1] * unit_h[2], unit_e[0]);
            out_coe.f = std::atan2(dot(unit_h, temp), dot(unit_e, unit_r));
        }
    } else {
        const Vec3 temp_nr = cross(unit_n, unit_r);
        out_coe.omega_big = std::atan2(unit_h[0], -unit_h[1]);
        out_coe.f = std::atan2(dot(unit_h, temp_nr), dot(unit_n, unit_r));
        if (!has_ecc) {
            out_coe.omega_small = 0.0;
        } else {
            const Vec3 temp_ne = cross(unit_n, unit_e);
            out_coe.omega_small = std::atan2(dot(unit_h, temp_ne), dot(unit_e, unit_n));
            out_coe.f -= out_coe.omega_small;
        }
    }

    out_coe.omega_big = std::fmod(out_coe.omega_big, kTwoPi);
    if (out_coe.omega_big < 0.0) out_coe.omega_big += kTwoPi;

    out_coe.omega_small = std::fmod(out_coe.omega_small, kTwoPi);
    if (out_coe.omega_small < 0.0) out_coe.omega_small += kTwoPi;

    out_coe.f = std::fmod(out_coe.f, kTwoPi);
    if (out_coe.e >= 1.0) {
        const double limit = kPi - std::acos(1.0 / out_coe.e);
        if (out_coe.f > limit) {
            out_coe.f -= kTwoPi;
        } else if (out_coe.f < -limit) {
            out_coe.f += kTwoPi;
        }
    }
    return true;
}

bool propagate_coe(const OrbitalElements& coe0, double dt_sec, double mu, OrbitalElements& out_coe) noexcept {
    out_coe = coe0;
    bool ok = false;
    out_coe.f = propagate_true_anomaly(ok, coe0.f, dt_sec, coe0.a, coe0.e, mu);
    return ok;
}

bool propagate_coe_to_rv(const OrbitalElements& coe0, double dt_sec, double mu, StateRV& out_rv) noexcept {
    OrbitalElements coe_t{};
    if (!propagate_coe(coe0, dt_sec, mu, coe_t)) {
        return false;
    }
    return coe_to_rv(coe_t, mu, out_rv);
}

}  // namespace gtoc_opt::astro
