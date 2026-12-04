#ifndef GTOC_OPT_ASTRO_CONSTANTS_HPP
#define GTOC_OPT_ASTRO_CONSTANTS_HPP

#include <cmath>

/****************************************************************************
 * Constantes matematicas e fisicas de referencia para GTOC4 Impulsivo e GTOC11.
 * Baseado em Constant.h, GTOC4_Problem.h e GTOC11_problem.h de
 * Multi_Flyby_Dynamic_Programming (Tsinghua University, LAD - Di Wu / Zhong Zhang).
 ****************************************************************************/

namespace gtoc_opt::astro {

// Constantes matematicas
inline constexpr double kPi = 3.1415926535897932384626433832795;
inline constexpr double kTwoPi = 6.283185307179586476925286766559;
inline constexpr double kDeg2Rad = 0.017453292519943295769236907684886;
inline constexpr double kRad2Deg = 57.295779513082320876798154814105;
inline constexpr double kEpsilon = 1.0e-14;

// Constantes fisicas e temporais (SI)
inline constexpr double kSecondsPerDay = 86400.0;
inline constexpr double kDaysPerYear = 365.25;
inline constexpr double kG0 = 9.80665;
inline constexpr double kMuSun = 1.32712440018e20;  // m^3 / s^2
inline constexpr double kAuMeters = 1.49597870691e11;  // m (valor exato de GTOC4_Problem.h e GTOC11_problem.h)

// Parametros especificos do GTOC4 Impulsivo
inline constexpr double kGtoc4InitialMjd = 57023.0;
inline constexpr double kGtoc4EndMjd = 61041.0;
inline constexpr double kGtoc4CatalogEpochMjd = 54800.0;
inline constexpr double kGtoc4EarthEpochMjd = 54000.0;
inline constexpr int kGtoc4EarthId = -3;
inline constexpr int kGtoc4NumAsteroids = 1436;
inline constexpr double kGtoc4Isp = 3000.0;
inline constexpr double kGtoc4M0 = 1500.0;
inline constexpr double kGtoc4MMin = 500.0;
inline constexpr double kGtoc4VinfMax = 4000.0;
inline constexpr double kGtoc4MaxDurationDays = 10.0 * kDaysPerYear;
inline constexpr double kGtoc4TofMinDays = 1.0;
inline constexpr double kGtoc4TofMaxDays = kDaysPerYear;

// Parametros especificos do GTOC11
inline constexpr double kGtoc11InitMjd = 95739.0;
inline constexpr double kGtoc11EndMjd = 103044.0;
inline constexpr double kGtoc11CatalogEpochMjd = 59396.0;
inline constexpr int kGtoc11EarthId = -2;
inline constexpr int kGtoc11NumAsteroids = 83453;
inline constexpr int kGtoc11NumMissions = 10;
inline constexpr double kGtoc11VinfMax = 6000.0;
inline constexpr double kGtoc11FlybyVrelMax = 2000.0;
inline constexpr double kGtoc11ConicRadius = (2.0 - 1.0e-12) * 1000.0;
inline constexpr double kGtoc11TofMinDays = 1.0;
inline constexpr double kGtoc11TofMaxDays = 2.0 * kDaysPerYear;

/// Unidade canonica de tempo do GTOC11 em segundos: sqrt(AU^3 / mu_Sun).
inline double gtoc11_t_unit() noexcept {
    return std::sqrt(kAuMeters * kAuMeters * kAuMeters / kMuSun);
}

}  // namespace gtoc_opt::astro

#endif  // GTOC_OPT_ASTRO_CONSTANTS_HPP
