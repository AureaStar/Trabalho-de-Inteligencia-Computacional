#include "astro/lambert.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "astro/constants.hpp"

/****************************************************************************
 * Solucionador de Lambert de Izzo (2004), traduzido por Jiang FH e adaptado de
 * Multi_Flyby_Dynamic_Programming/code/include/Lambert.cpp (Tsinghua LAD).
 * Correcoes aplicadas:
 *  - Protecao de iteracao e convergencia no ramo N == 0 e multi-rev.
 *  - Ignorar solucoes nao-convergidas ou nao-finitas em LambEval (sem retorno
 *    de velocidades artificiais 10000.0 m/s).
 *  - Contabilizacao unica via LambertBudget em solve_lambert_arc().
 ****************************************************************************/

namespace gtoc_opt::astro {

double x_to_tof(double x, double s, double c, int lw, int n_rev) noexcept {
    const double am = s / 2.0;
    const double denom = 1.0 - x * x;
    if (std::fabs(denom) < 1.0e-15) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double a = am / denom;
    double beta = 0.0;
    double alfa = 0.0;

    if (x < 1.0) {
        double temp = (s - c) / (2.0 * a);
        if (temp < 0.0) temp = 0.0;
        if (temp > 1.0) temp = 1.0;
        beta = 2.0 * std::asin(std::sqrt(temp));
        if (lw != 0) beta = -beta;
        const double clamped_x = std::clamp(x, -1.0, 1.0);
        alfa = 2.0 * std::acos(clamped_x);
    } else {
        alfa = 2.0 * std::log(x + std::sqrt(x * x - 1.0));
        double temp = (s - c) / (-2.0 * a);
        if (temp < 0.0) temp = 0.0;
        temp = std::sqrt(temp);
        beta = 2.0 * std::log(temp + std::sqrt(temp * temp + 1.0));
        if (lw != 0) beta = -beta;
    }

    if (a > 0.0) {
        return a * std::sqrt(a) * ((alfa - std::sin(alfa)) - (beta - std::sin(beta)) + static_cast<double>(n_rev) * kTwoPi);
    }
    return -a * std::sqrt(-a) * ((std::sinh(alfa) - alfa) - (std::sinh(beta) - beta));
}

bool solve_lambert_single(
    Vec3& out_v1,
    Vec3& out_v2,
    double& out_a,
    double& out_e,
    const Vec3& r1_in,
    const Vec3& r2_in,
    double tf,
    const Vec3& unit_h,
    double mu,
    int way,
    int n_rev,
    int branch,
    int max_iter,
    double tol) noexcept {
    if (!(tf > 0.0) || !(mu > 0.0) || !is_finite(r1_in) || !is_finite(r2_in)) {
        return false;
    }

    const double R = norm2(r1_in);
    if (!(R > 0.0)) {
        return false;
    }
    const double V = std::sqrt(mu / R);
    const double T = R / V;

    const Vec3 r1 = scale(r1_in, 1.0 / R);
    const Vec3 r2 = scale(r2_in, 1.0 / R);
    tf /= T;

    const double r2mod = norm2(r2);
    if (!(r2mod > 0.0)) {
        return false;
    }

    double cos_theta = dot(r1, r2) / r2mod;
    double theta = 0.0;
    if (cos_theta > 1.0 - 1.0e-14) {
        theta = 0.0;
    } else if (cos_theta < -1.0 + 1.0e-14) {
        theta = kPi;
    } else {
        theta = std::acos(cos_theta);
    }

    Vec3 crsprod = cross(r1, r2);
    if (crsprod[2] < 0.0) {
        theta = kTwoPi - theta;
    }
    if (way == 1) {
        theta = kTwoPi - theta;
    }
    const int lw = (theta > kPi + 1.0e-14) ? 1 : 0;

    const double c = std::sqrt(std::max(0.0, 1.0 + r2mod * r2mod - 2.0 * r2mod * std::cos(theta)));
    const double s = (1.0 + r2mod + c) / 2.0;
    const double am = s / 2.0;
    const double lambda = std::sqrt(r2mod) * std::cos(theta / 2.0) / s;

    if (c <= 1.0e-14) {
        double a_nd = tf / (2.0 * (1.0 + static_cast<double>(n_rev)) * kPi);
        out_a = std::pow(a_nd * a_nd * mu, 1.0 / 3.0) * R;
        out_e = 0.0;
        out_v1 = cross(unit_h, r1_in);
        out_v2 = out_v1;
        return is_finite(out_v1);
    }

    double x = 0.0;
    int iter = 0;

    if (n_rev == 0) {
        const double inn1 = -0.5233;
        const double inn2 = 0.5233;
        double x1 = std::log(1.0 + inn1);
        double x2 = std::log(1.0 + inn2);
        double tof1 = x_to_tof(inn1, s, c, lw, n_rev);
        double tof2 = x_to_tof(inn2, s, c, lw, n_rev);
        if (!(tof1 > 0.0) || !(tof2 > 0.0)) {
            return false;
        }
        double y1 = std::log(tof1) - std::log(tf);
        double y2 = std::log(tof2) - std::log(tf);

        double err = 1.0;
        while ((err > tol) && (iter < max_iter) && (y1 != y2)) {
            ++iter;
            const double xnew = (x1 * y2 - y1 * x2) / (y2 - y1);
            const double x_eval = std::exp(xnew) - 1.0;
            const double tof_eval = x_to_tof(x_eval, s, c, lw, n_rev);
            if (!(tof_eval > 0.0) || !std::isfinite(xnew)) {
                return false;
            }
            const double ynew = std::log(tof_eval) - std::log(tf);
            if (!std::isfinite(ynew)) {
                return false;
            }
            x1 = x2;
            y1 = y2;
            x2 = xnew;
            y2 = ynew;
            err = std::fabs(x1 - xnew);
        }
        if (iter >= max_iter) {
            return false;
        }
        x = std::exp(x2) - 1.0;
    } else {
        const double inn1 = (branch == 0) ? -0.5234 : 0.7234;
        const double inn2 = (branch == 0) ? -0.2234 : 0.5234;
        double x1 = std::tan(inn1 * kPi / 2.0);
        double x2 = std::tan(inn2 * kPi / 2.0);
        double y1 = x_to_tof(inn1, s, c, lw, n_rev) - tf;
        double y2 = x_to_tof(inn2, s, c, lw, n_rev) - tf;
        if (!std::isfinite(y1) || !std::isfinite(y2)) {
            return false;
        }

        double err = 1.0;
        while ((err > tol) && (iter < max_iter) && (y1 != y2)) {
            ++iter;
            const double xnew = (x1 * y2 - y1 * x2) / (y2 - y1);
            const double x_eval = std::atan(xnew) * 2.0 / kPi;
            const double tof_eval = x_to_tof(x_eval, s, c, lw, n_rev);
            if (!std::isfinite(tof_eval) || !std::isfinite(xnew)) {
                return false;
            }
            const double ynew = tof_eval - tf;
            x1 = x2;
            y1 = y2;
            x2 = xnew;
            y2 = ynew;
            err = std::fabs(x1 - xnew);
        }
        if (iter >= max_iter) {
            return false;
        }
        x = std::atan(x2) * 2.0 / kPi;
    }

    if (!std::isfinite(x) || std::fabs(1.0 - x * x) < 1.0e-15) {
        return false;
    }

    const double a = am / (1.0 - x * x);
    double eta2 = 0.0;
    double eta = 0.0;

    if (x < 1.0) {
        double temp = (s - c) / (2.0 * a);
        if (temp < 0.0) temp = 0.0;
        if (temp > 1.0) temp = 1.0;
        double beta = 2.0 * std::asin(std::sqrt(temp));
        if (lw != 0) beta = -beta;
        const double alfa = 2.0 * std::acos(std::clamp(x, -1.0, 1.0));
        const double psi = (alfa - beta) / 2.0;
        eta2 = 2.0 * a * std::sin(psi) * std::sin(psi) / s;
        eta = std::sqrt(eta2);
    } else {
        double temp = (c - s) / (2.0 * a);
        if (temp < 0.0) temp = 0.0;
        temp = std::sqrt(temp);
        double beta = 2.0 * std::log(temp + std::sqrt(temp * temp + 1.0));
        if (lw != 0) beta = -beta;
        const double alfa = 2.0 * std::log(x + std::sqrt(x * x - 1.0));
        const double psi = (alfa - beta) / 2.0;
        eta2 = -2.0 * a * std::sinh(psi) * std::sinh(psi) / s;
        eta = std::sqrt(eta2);
    }

    if (!(eta2 > 0.0) || !(eta > 0.0)) {
        return false;
    }

    const double sin_half_theta = std::sin(theta / 2.0);
    const double tan_half_theta = std::tan(theta / 2.0);
    if (std::fabs(tan_half_theta) < 1.0e-14) {
        return false;
    }

    const double p = (r2mod / am / eta2) * sin_half_theta * sin_half_theta;
    if (!(p > 0.0)) {
        return false;
    }

    const double sigma1 = (1.0 / (eta * std::sqrt(am))) * (2.0 * lambda * am - (lambda + x * eta));
    double ecc = 1.0 - p / a;
    ecc = (ecc >= 0.0) ? ecc : 0.0;
    out_e = std::sqrt(ecc);

    const double crs_norm = norm2(crsprod);
    if (crs_norm < 1.0e-14) {
        crsprod = unit_h;
    } else {
        crsprod = scale(crsprod, 1.0 / crs_norm);
    }
    if (lw != 0) {
        crsprod = negate(crsprod);
    }

    const double vr1 = sigma1;
    const double vt1 = std::sqrt(p);
    const Vec3 v1tan = cross(crsprod, r1);
    const Vec3 v2tan = scale(cross(crsprod, r2), 1.0 / r2mod);

    const double vt2 = vt1 / r2mod;
    const double vr2 = -vr1 + (vt1 - vt2) / tan_half_theta;

    for (int idx = 0; idx < 3; ++idx) {
        out_v1[idx] = V * (vr1 * r1[idx] + vt1 * v1tan[idx]);
        out_v2[idx] = V * ((vr2 / r2mod) * r2[idx] + vt2 * v2tan[idx]);
    }
    out_a = a * R;
    return is_finite(out_v1) && is_finite(out_v2) && std::isfinite(out_a) && std::isfinite(out_e);
}

LambertArcResult solve_lambert_arc(
    const StateRV& dep_body,
    const StateRV& arr_body,
    double tof_sec,
    double mu,
    LambertBudget* budget) noexcept {
    LambertArcResult best{};
    if (budget != nullptr && !budget->try_consume()) {
        return best;
    }
    if (!(tof_sec > 0.0) || !(mu > 0.0) || !is_finite(dep_body) || !is_finite(arr_body)) {
        return best;
    }

    Vec3 unit_h{};
    if (!normalize(cross(dep_body.r, dep_body.v), unit_h)) {
        unit_h = {0.0, 0.0, 1.0};
    }

    const double chord = norm2(sub(dep_body.r, arr_body.r));
    const double am = (norm2(dep_body.r) + norm2(arr_body.r) + chord) / 4.0;
    int n_max = 0;
    if (am > 0.0) {
        const double min_period = kTwoPi * std::sqrt(am * am * am / mu);
        if (min_period > 0.0 && std::isfinite(min_period)) {
            const double raw_n = std::floor(tof_sec / min_period);
            if (raw_n > 0.0) {
                n_max = static_cast<int>(std::min(raw_n, 20.0));
            }
        }
    }

    double dv_min = std::numeric_limits<double>::infinity();

    for (int n = 0; n <= n_max; ++n) {
        for (int b = 0; b < 2; ++b) {
            Vec3 v0{};
            Vec3 v1{};
            double a = 0.0;
            double e = 0.0;
            const bool conv = solve_lambert_single(
                v0, v1, a, e, dep_body.r, arr_body.r, tof_sec, unit_h, mu, 0, n, b);
            if (conv && is_finite(v0) && is_finite(v1)) {
                const Vec3 dv0 = sub(v0, dep_body.v);
                const Vec3 dv1 = sub(arr_body.v, v1);
                const double mdv0 = norm2(dv0);
                const double mdv1 = norm2(dv1);
                const double dv = mdv0 + mdv1;
                if (std::isfinite(dv) && dv < dv_min) {
                    dv_min = dv;
                    best.v_dep = v0;
                    best.v_arr = v1;
                    best.dv_dep_norm = mdv0;
                    best.dv_arr_norm = mdv1;
                    best.revs = n;
                    best.branch = b;
                    best.ok = true;
                }
            }
            if (n == 0) {
                break;
            }
        }
    }

    return best;
}

}  // namespace gtoc_opt::astro
