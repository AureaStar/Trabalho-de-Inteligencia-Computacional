#ifndef GTOC_OPT_ASTRO_CONIC_FLYBY_HPP
#define GTOC_OPT_ASTRO_CONIC_FLYBY_HPP

#include "astro/constants.hpp"
#include "astro/orbit_math.hpp"

/****************************************************************************
 * Metodo conico analitico para otimizar o impulso total de sobrevoo sob
 * restricao de velocidade relativa maxima (||v_flyby - v_body|| <= r).
 * Adaptado de rendezvous2flyby() em GTOC11_problem.cpp (Tsinghua LAD - Zhong Zhang).
 ****************************************************************************/

namespace gtoc_opt::astro {

struct ConicFlybyResult {
    Vec3 dv_in{};       // Impulso otimo antes/no encontro de chegada (m/s)
    Vec3 dv_out{};      // Impulso otimo na saida para o proximo corpo (m/s)
    double total_dv{0.0};
};

/// Resolve min(||dv_in|| + ||dv_out||) sujeito a v_flyby na esfera de raio max_rel_speed.
/// Entradas:
///   last_dv_end   = v_ast - v_arr_arc (m/s)
///   next_dv_start = v_dep_arc - v_ast (m/s)
ConicFlybyResult conic_flyby_dv(
    const Vec3& last_dv_end,
    const Vec3& next_dv_start,
    double max_rel_speed = kGtoc11ConicRadius) noexcept;

}  // namespace gtoc_opt::astro

#endif  // GTOC_OPT_ASTRO_CONIC_FLYBY_HPP
