#include "ga/genetic_algorithm.hpp"

#include <algorithm>
#include <stdexcept>

#include "ga/operators.hpp"

namespace gtoc_opt::ga {

GeneticResult run_genetic_algorithm(const problem::Evaluator& evaluator,
                                    const GeneticConfig& config, std::mt19937_64& rng) {
    constexpr std::size_t elite_count = 2;
    const auto& instance = evaluator.instance();
    const auto arc_count = instance.num_arcs();
    if (arc_count == 0 || config.population_size <= elite_count || config.stagnation_generations == 0) {
        throw std::invalid_argument("GA requires a trajectory, more than two individuals and a positive stagnation limit");
    }

    GeneticResult result;
    astro::LambertBudget budget(config.max_lamberts);
    if (!budget.can_consume(arc_count)) {
        return result;
    }

    // Preflight whole evaluations so partial caches never enter the population.
    auto evaluate = [&](Individual& individual) {
        evaluator.evaluate_full(individual, &budget);
        if (!result.best || better_individual(individual, *result.best)) {
            result.best = individual;
        }
    };
    auto record = [&] {
        const auto& best = result.best->evaluation();
        result.history.push_back({budget.used(), best.fitness, best.raw_dv, best.feasible});
    };

    std::vector<Individual> population;
    for (std::size_t i = 0; i < config.population_size && budget.can_consume(arc_count); ++i) {
        population.push_back(initialize_individual(instance, i % 2 != 0, rng));
        evaluate(population.back());
    }
    record();

    std::vector<Individual> next;
    std::size_t stagnant_generations = 0;
    while (budget.can_consume(arc_count)) {
        const auto start_calls = budget.used();
        const double start_fitness = result.best->evaluation().fitness;
        std::stable_sort(population.begin(), population.end(), better_individual);
        next.clear();
        next.insert(next.end(), population.begin(), population.begin() + elite_count);
        while (next.size() < config.population_size && budget.can_consume(arc_count)) {
            const auto& first = select_tournament(population, rng);
            const auto& second = select_tournament(population, rng);
            const double progress = static_cast<double>(budget.used()) / config.max_lamberts;
            next.push_back(make_offspring(first, second, instance, progress, rng));
            evaluate(next.back());
        }
        population.swap(next);

        if (result.best->evaluation().fitness < start_fitness) {
            stagnant_generations = 0;
        } else {
            ++stagnant_generations;
        }
        if (stagnant_generations == config.stagnation_generations && budget.can_consume(arc_count)) {
            std::stable_sort(population.begin(), population.end(), better_individual);
            const auto replace_count = std::max<std::size_t>(1, population.size() * 3 / 10);
            for (std::size_t i = 0; i < replace_count && budget.can_consume(arc_count); ++i) {
                auto& immigrant = population[population.size() - 1 - i];
                immigrant = initialize_individual(instance, i % 2 != 0, rng);
                evaluate(immigrant);
                ++result.immigrants_evaluated;
            }
            stagnant_generations = 0;
        }
        record();
        // Invalid ephemerides can skip every solver call. Avoid a loop with no budget progress.
        if (budget.used() == start_calls) {
            break;
        }
    }
    result.lamberts_used = budget.used();
    return result;
}

}  // namespace gtoc_opt::ga
