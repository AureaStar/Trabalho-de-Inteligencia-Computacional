#ifndef GTOC_OPT_ASTRO_LAMBERT_HPP
#define GTOC_OPT_ASTRO_LAMBERT_HPP

#include <cstdint>
#include <limits>

#include "astro/orbit_math.hpp"

/****************************************************************************
 * Solucionador de Lambert multi-revolucao (Izzo 2004 / traducao Jiang FH)
 * e instrumentacao centralizada de orcamento de chamadas (LambertBudget).
 * Baseado em Lambert.h / Lambert.cpp de Multi_Flyby_Dynamic_Programming.
 ****************************************************************************/

namespace gtoc_opt::astro {

/// Contador unico de orcamento de chamadas ao solucionador de arco de Lambert.
class LambertBudget {
public:
    explicit LambertBudget(std::uint64_t max_calls = std::numeric_limits<std::uint64_t>::max()) noexcept
        : limit_(max_calls), used_(0) {}

    std::uint64_t used() const noexcept { return used_; }
    std::uint64_t limit() const noexcept { return limit_; }
    std::uint64_t remaining() const noexcept { return (used_ < limit_) ? (limit_ - used_) : 0; }
    bool exhausted() const noexcept { return used_ >= limit_; }
    bool can_consume(std::uint64_t n = 1) const noexcept { return n <= remaining(); }

    bool try_consume() noexcept {
        if (used_ >= limit_) {
            return false;
        }
        ++used_;
        return true;
    }

    void reset(std::uint64_t new_limit = std::numeric_limits<std::uint64_t>::max()) noexcept {
        limit_ = new_limit;
        used_ = 0;
    }

private:
    std::uint64_t limit_;
    std::uint64_t used_;
};

struct LambertArcResult {
    Vec3 v_dep{};            // Velocidade heliocentrica da nave na partida (m/s)
    Vec3 v_arr{};            // Velocidade heliocentrica da nave na chegada (m/s)
    double dv_dep_norm{0.0}; // ||v_dep - dep_body.v|| (m/s)
    double dv_arr_norm{0.0}; // ||arr_body.v - v_arr|| (m/s)
    int revs{0};             // Numero de revolucoes escolhido
    int branch{0};           // Ramo escolhido (0: esquerdo, 1: direito)
    bool ok{false};          // Verdadeiro somente se um arco valido convergiu
};

double x_to_tof(double x, double s, double c, int lw, int n_rev) noexcept;

bool solve_lambert_single(
    Vec3& out_v1,
    Vec3& out_v2,
    double& out_a,
    double& out_e,
    const Vec3& r1,
    const Vec3& r2,
    double tf,
    const Vec3& unit_h,
    double mu,
    int way = 0,
    int n_rev = 0,
    int branch = 0,
    int max_iter = 200,
    double tol = 1.0e-11) noexcept;

/// Ponto unico instrumentado para resolucao de arco de Lambert multi-revolucao.
LambertArcResult solve_lambert_arc(
    const StateRV& dep_body,
    const StateRV& arr_body,
    double tof_sec,
    double mu,
    LambertBudget* budget = nullptr) noexcept;

}  // namespace gtoc_opt::astro

#endif  // GTOC_OPT_ASTRO_LAMBERT_HPP
