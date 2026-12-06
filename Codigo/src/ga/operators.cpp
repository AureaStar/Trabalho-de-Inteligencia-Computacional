#include "ga/operators.hpp"

#include <algorithm>
#include <cmath>

#include "ga/repair.hpp"

namespace gtoc_opt::ga {

bool better_individual(const Individual& lhs, const Individual& rhs) noexcept {
    const auto& a = lhs.evaluation();
    const auto& b = rhs.evaluation();
    if (a.fitness != b.fitness) {
        return a.fitness < b.fitness;
    }
    if (a.raw_dv != b.raw_dv) {
        return a.raw_dv < b.raw_dv;
    }
    return a.feasible && !b.feasible;
}

Individual initialize_individual(const problem::MissionInstance& instance,
                                 bool quasi_linear, std::mt19937_64& rng) {
    std::vector<double> epochs(instance.num_bodies());
    std::normal_distribution<double> noise(0.0, 40.0);
    // The linear profile spans the search envelope without using reference dates.
    for (std::size_t k = 0; k < epochs.size(); ++k) {
        if (quasi_linear) {
            const double fraction = static_cast<double>(k) / (epochs.size() - 1);
            epochs[k] = std::lerp(instance.lower_mjd.front(), instance.upper_mjd.back(), fraction)
                        + noise(rng);
        } else {
            std::uniform_real_distribution<double> date(instance.lower_mjd[k], instance.upper_mjd[k]);
            epochs[k] = date(rng);
        }
    }
    repair_chronological(epochs, instance);
    return Individual(std::move(epochs));
}

const Individual& select_tournament(const std::vector<Individual>& population, std::mt19937_64& rng) {
    std::uniform_int_distribution<std::size_t> draw(0, population.size() - 1);
    std::size_t winner = draw(rng);
    for (int i = 1; i < 3; ++i) {
        const std::size_t challenger = draw(rng);
        if (better_individual(population[challenger], population[winner])) {
            winner = challenger;
        }
    }
    return population[winner];
}

Individual make_offspring(const Individual& first, const Individual& second,
                          const problem::MissionInstance& instance, double budget_fraction,
                          std::mt19937_64& rng) {
    auto epochs = first.epochs_mjd();
    const auto& other = second.epochs_mjd();
    std::bernoulli_distribution crossover(0.85);
    if (crossover(rng)) {
        for (std::size_t k = 0; k < epochs.size(); ++k) {
            const auto bounds = std::minmax(epochs[k], other[k]);
            const double extension = 0.3 * (bounds.second - bounds.first);
            std::uniform_real_distribution<double> blend(bounds.first - extension, bounds.second + extension);
            epochs[k] = blend(rng);
        }
        repair_chronological(epochs, instance);
    }

    const double sigma = 40.0 * std::pow(0.5 / 40.0, budget_fraction);
    std::normal_distribution<double> perturbation(0.0, sigma);
    std::bernoulli_distribution mutate(2.0 / epochs.size());
    for (double& epoch : epochs) {
        if (mutate(rng)) {
            epoch += perturbation(rng);
        }
    }
    repair_chronological(epochs, instance);
    return Individual(std::move(epochs));
}

}  // namespace gtoc_opt::ga
