#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <random>
#include <stdexcept>

#include "ga/individual.hpp"

namespace {

using namespace gtoc_opt;

bool same_bits(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

bool same_vector(const astro::Vec3& a, const astro::Vec3& b) {
    return std::equal(a.begin(), a.end(), b.begin(), same_bits);
}

bool same_evaluation(const problem::EvaluationResult& a, const problem::EvaluationResult& b) {
    // Compare field representations individually since struct padding is unspecified.
    const double problem::EvaluationMetrics::* fields[] = {
        &problem::EvaluationMetrics::v_inf_launch, &problem::EvaluationMetrics::raw_dv,
        &problem::EvaluationMetrics::final_mass_kg, &problem::EvaluationMetrics::total_duration_days,
        &problem::EvaluationMetrics::violation_launch, &problem::EvaluationMetrics::violation_duration,
        &problem::EvaluationMetrics::violation_mass, &problem::EvaluationMetrics::violation_tof,
        &problem::EvaluationMetrics::violation_window, &problem::EvaluationMetrics::penalty,
        &problem::EvaluationMetrics::fitness
    };
    for (auto field : fields) {
        if (!same_bits(a.*field, b.*field)) {
            return false;
        }
    }
    if (a.failed_arcs != b.failed_arcs || a.feasible != b.feasible ||
        a.budget_exhausted != b.budget_exhausted || a.body_ok != b.body_ok ||
        a.body_states.size() != b.body_states.size() || a.arcs.size() != b.arcs.size() ||
        !std::equal(a.dv_node.begin(), a.dv_node.end(), b.dv_node.begin(), b.dv_node.end(), same_bits)) {
        return false;
    }
    for (std::size_t k = 0; k < a.body_states.size(); ++k) {
        if (!same_vector(a.body_states[k].r, b.body_states[k].r) ||
            !same_vector(a.body_states[k].v, b.body_states[k].v)) {
            return false;
        }
    }
    for (std::size_t k = 0; k < a.arcs.size(); ++k) {
        const auto& x = a.arcs[k];
        const auto& y = b.arcs[k];
        if (!same_vector(x.v_dep, y.v_dep) || !same_vector(x.v_arr, y.v_arr) ||
            !same_bits(x.tof_days, y.tof_days) || x.ok != y.ok ||
            x.revs != y.revs || x.branch != y.branch) {
            return false;
        }
    }
    return true;
}

void test_updates(const problem::AsteroidCatalog& catalog, const problem::MissionInstance& instance,
                  std::mt19937_64& rng) {
    const problem::Evaluator evaluator(catalog, instance);
    const auto m = instance.num_bodies();
    ga::Individual individual(instance.reference_winner_mjd);
    evaluator.evaluate_full(individual);

    // An interior update must be atomic even when only one of its two calls fits.
    astro::LambertBudget insufficient(1);
    const auto original = individual;
    if (evaluator.evaluate_single_date_update(individual, 1, individual.epochs_mjd()[1] + 1.0,
                                              &insufficient) ||
        insufficient.used() != 0 || individual.epochs_mjd() != original.epochs_mjd() ||
        !same_evaluation(individual.evaluation(), original.evaluation())) {
        throw std::runtime_error(instance.name + " budget rejection modified the cache");
    }

    std::uniform_int_distribution<std::size_t> interior(1, m - 2);
    std::uniform_real_distribution<double> offset(-100.0, 100.0);
    double max_dv_error = 0.0;
    double max_fitness_error = 0.0;
    int rollbacks = 0;
    astro::LambertBudget budget;
    problem::EvaluationResult full;
    for (int trial = 0; trial < 1000; ++trial) {
        const std::size_t k = trial % 3 == 0 ? 0 : trial % 3 == 1 ? m - 1 : interior(rng);
        const auto before = individual;
        const double new_epoch = instance.reference_winner_mjd[k] + offset(rng);
        const auto used = budget.used();
        const auto snapshot = evaluator.evaluate_single_date_update(individual, k, new_epoch, &budget);
        const auto expected = k == 0 || k == m - 1 ? 1u : 2u;
        if (!snapshot || budget.used() - used != expected || individual.epochs_mjd()[k] != new_epoch) {
            throw std::runtime_error(instance.name + " unexpected update or Lambert count");
        }

        evaluator.evaluate_full(individual.epochs_mjd(), full);
        const auto& incremental = individual.evaluation();
        const double dv_error = std::abs(incremental.raw_dv - full.raw_dv);
        const double fitness_error = std::abs(incremental.fitness - full.fitness);
        if (!(dv_error <= 1e-9 && fitness_error <= 1e-9) || !same_evaluation(incremental, full)) {
            throw std::runtime_error(instance.name + " incremental and full evaluations diverged");
        }
        max_dv_error = std::max(max_dv_error, dv_error);
        max_fitness_error = std::max(max_fitness_error, fitness_error);

        // Exercise rollback on every move and keep half the moves for chained updates.
        const auto updated = individual;
        evaluator.rollback_date_update(individual, *snapshot);
        if (budget.used() - used != expected ||
            !std::equal(individual.epochs_mjd().begin(), individual.epochs_mjd().end(),
                        before.epochs_mjd().begin(), same_bits) ||
            !same_evaluation(individual.evaluation(), before.evaluation())) {
            throw std::runtime_error(instance.name + " rollback changed the cache or Lambert count");
        }
        ++rollbacks;
        if (trial % 2 == 0) {
            individual = updated;
        }
    }
    std::cout << instance.name << " updates=1000 rollbacks=" << rollbacks
              << " Lambert_calls=" << budget.used() << " max_dv_error=" << max_dv_error
              << " max_fitness_error=" << max_fitness_error << '\n';
}

}  // namespace

int main() {
    const auto input = std::filesystem::path(GTOC_WORKSPACE_ROOT) /
                       "Multi_Flyby_Dynamic_Programming/code/input";
    const auto gtoc4 = problem::load_gtoc4_catalog(input / "GTOC4_data.txt");
    const auto gtoc11 = problem::load_gtoc11_catalog(input / "Candidate_Asteroids.txt");
    std::mt19937_64 rng(30302);
    test_updates(gtoc4, problem::make_gtoc4_impulsive_instance(), rng);
    for (const auto& instance : problem::make_all_gtoc11_instances()) {
        test_updates(gtoc11, instance, rng);
    }
}
