#ifndef GTOC_OPT_PROBLEM_EVALUATOR_HPP
#define GTOC_OPT_PROBLEM_EVALUATOR_HPP

#include <cstddef>
#include <vector>

#include "astro/lambert.hpp"
#include "astro/orbit_math.hpp"
#include "problem/catalog.hpp"
#include "problem/mission_instance.hpp"

namespace gtoc_opt::problem {

struct PenaltyWeights {
    double w_launch{10.0};
    double w_duration{500.0};
    double w_mass{200.0};
    double w_tof{1000.0};
    double w_window{1000.0};
    double w_lambert_fail{1.0e6};
    bool strict_launch_vinf{false};
};

struct ArcEvaluation {
    astro::Vec3 v_dep{};
    astro::Vec3 v_arr{};
    double tof_days{0.0};
    int revs{0};
    int branch{0};
    bool ok{false};
};

struct EvaluationResult {
    std::vector<astro::StateRV> body_states;
    std::vector<ArcEvaluation> arcs;
    std::vector<double> dv_node;

    double v_inf_launch{0.0};
    double raw_dv{0.0};
    double final_mass_kg{0.0};
    double total_duration_days{0.0};

    double violation_launch{0.0};
    double violation_duration{0.0};
    double violation_mass{0.0};
    double violation_tof{0.0};
    double violation_window{0.0};
    int failed_arcs{0};

    double penalty{0.0};
    double fitness{0.0};
    bool feasible{false};
    bool budget_exhausted{false};
};

/// Avaliador fisico completo para GTOC4 Impulsivo e GTOC11.
/// Nao possui estado mutavel; buffers de EvaluationResult podem ser reutilizados sem alocacoes.
class Evaluator {
public:
    Evaluator(
        const AsteroidCatalog& catalog,
        const MissionInstance& instance,
        PenaltyWeights weights = {}) noexcept;

    const AsteroidCatalog& catalog() const noexcept { return catalog_; }
    const MissionInstance& instance() const noexcept { return instance_; }
    const PenaltyWeights& weights() const noexcept { return weights_; }

    /// Calcula o impulso (m/s) no no k a partir das efemerides e arcos adjacentes ja resolvidos.
    double compute_node_dv(
        std::size_t k,
        const std::vector<astro::StateRV>& body_states,
        const std::vector<ArcEvaluation>& arcs,
        double* out_v_inf_launch = nullptr) const noexcept;

    /// Consolida soma de dv_node, massa final, violacoes, penalidade, fitness e viabilidade.
    void finalize_metrics(
        const std::vector<double>& epochs_mjd,
        EvaluationResult& out) const noexcept;

    /// Avaliacao completa da trajetoria (M propagacoes + M-1 chamadas Lambert).
    void evaluate_full(
        const std::vector<double>& epochs_mjd,
        EvaluationResult& out,
        astro::LambertBudget* budget = nullptr) const;

    EvaluationResult evaluate_full(
        const std::vector<double>& epochs_mjd,
        astro::LambertBudget* budget = nullptr) const;

private:
    const AsteroidCatalog& catalog_;
    const MissionInstance& instance_;
    PenaltyWeights weights_;
};

}  // namespace gtoc_opt::problem

#endif  // GTOC_OPT_PROBLEM_EVALUATOR_HPP
