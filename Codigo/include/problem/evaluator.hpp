#ifndef GTOC_OPT_PROBLEM_EVALUATOR_HPP
#define GTOC_OPT_PROBLEM_EVALUATOR_HPP

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

#include "astro/lambert.hpp"
#include "astro/orbit_math.hpp"
#include "problem/catalog.hpp"
#include "problem/mission_instance.hpp"

namespace gtoc_opt::ga { class Individual; }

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

struct EvaluationMetrics {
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

struct EvaluationResult : EvaluationMetrics {
    std::vector<astro::StateRV> body_states;
    std::vector<ArcEvaluation> arcs;
    std::vector<double> dv_node;
    std::vector<unsigned char> body_ok;
};

class DateUpdateSnapshot {
    friend class Evaluator;

    std::size_t index_{};
    double epoch_{};
    astro::StateRV body_state_{};
    unsigned char body_ok_{};
    std::array<ArcEvaluation, 2> arcs_{};
    std::array<double, 3> dv_node_{};
    EvaluationMetrics metrics_{};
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

    void evaluate_full(ga::Individual& individual, astro::LambertBudget* budget = nullptr) const;

    /// Uses a cache evaluated by this Evaluator. Insufficient budget leaves it intact.
    std::optional<DateUpdateSnapshot> evaluate_single_date_update(
        ga::Individual& individual, std::size_t k, double epoch_mjd,
        astro::LambertBudget* budget = nullptr) const;

    /// Restores the latest update on the same individual. Lambert calls remain charged.
    static void rollback_date_update(ga::Individual& individual, const DateUpdateSnapshot& snapshot) noexcept;

private:
    void evaluate_body(std::size_t k, double epoch_mjd, EvaluationResult& out) const noexcept;
    void evaluate_arc(std::size_t a, const std::vector<double>& epochs_mjd,
                      EvaluationResult& out, astro::LambertBudget* budget) const noexcept;

    const AsteroidCatalog& catalog_;
    const MissionInstance& instance_;
    PenaltyWeights weights_;
};

}  // namespace gtoc_opt::problem

#endif  // GTOC_OPT_PROBLEM_EVALUATOR_HPP
