#ifndef GTOC_OPT_ASTRO_KEPLER_HPP
#define GTOC_OPT_ASTRO_KEPLER_HPP

#include "astro/orbit_math.hpp"

/****************************************************************************
 * Conversoes de elementos orbitais classicos e propagacao kepleriana analitica.
 * Adaptado de OrbitFun.h / OrbitFun.cpp (Tsinghua University, LAD - Di Wu).
 ****************************************************************************/

namespace gtoc_opt::astro {

double E_to_f(bool& ok, double E, double e) noexcept;
double E_to_M(bool& ok, double E, double e) noexcept;
double f_to_E(bool& ok, double f, double e) noexcept;
double M_to_E(bool& ok, double M, double e, int max_iter = 100, double epsilon = 1.0e-14) noexcept;

double propagate_true_anomaly(
    bool& ok,
    double f0,
    double dt_sec,
    double a,
    double e,
    double mu,
    int max_iter = 100,
    double epsilon = 1.0e-14) noexcept;

bool coe_to_rv(const OrbitalElements& coe, double mu, StateRV& out_rv) noexcept;
bool rv_to_coe(const StateRV& rv, double mu, OrbitalElements& out_coe) noexcept;

bool propagate_coe(const OrbitalElements& coe0, double dt_sec, double mu, OrbitalElements& out_coe) noexcept;
bool propagate_coe_to_rv(const OrbitalElements& coe0, double dt_sec, double mu, StateRV& out_rv) noexcept;

}  // namespace gtoc_opt::astro

#endif  // GTOC_OPT_ASTRO_KEPLER_HPP
