#include "ga/genetic_algorithm.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>

#include "ga/local_search.hpp"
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

    // No modo ga_ls, reserva os ultimos 10% do orcamento para o polimento fino final.
    const bool use_local_search = config.mode == GeneticMode::ga_ls;
    const auto evolution_limit = use_local_search
        ? std::max<std::uint64_t>(arc_count, config.max_lamberts - config.max_lamberts / 10)
        : config.max_lamberts;
    const auto can_evaluate = [&] { return evolution_limit - budget.used() >= arc_count; };
    constexpr std::array periodic_steps{8.0, 2.0, 0.5};
    constexpr std::array polishing_steps{2.0, 0.5, 0.1, 0.02};

    // Garante que apenas individuos totalmente avaliados entrem na populacao.
    const auto consider = [&](const Individual& individual) {
        if (!result.best || better_individual(individual, *result.best)) {
            result.best = individual;
        }
    };
    const auto evaluate = [&](Individual& individual) {
        evaluator.evaluate_full(individual, &budget);
        consider(individual);
    };
    auto record = [&] {
        const auto& best = result.best->evaluation();
        result.history.push_back({budget.used(), best.fitness, best.raw_dv, best.feasible});
    };

    std::vector<Individual> population;
    for (std::size_t i = 0; i < config.population_size && can_evaluate(); ++i) {
        population.push_back(initialize_individual(instance, i % 2 != 0, rng));
        evaluate(population.back());
    }
    record();

    std::vector<Individual> next;
    std::size_t stagnant_generations = 0;
    std::size_t generation = 0;
    while (can_evaluate()) {
        const auto start_calls = budget.used();
        const double start_fitness = result.best->evaluation().fitness;
        std::stable_sort(population.begin(), population.end(), better_individual);
        next.clear();
        next.insert(next.end(), population.begin(), population.begin() + elite_count);
        while (next.size() < config.population_size && can_evaluate()) {
            const auto& first = select_tournament(population, rng);
            const auto& second = select_tournament(population, rng);
            const double progress = static_cast<double>(budget.used()) / config.max_lamberts;
            const double stagnation_ratio = static_cast<double>(stagnant_generations) /
                                            static_cast<double>(config.stagnation_generations);
            next.push_back(make_offspring(first, second, instance, progress, rng, stagnation_ratio));
            evaluate(next.back());
        }
        population.swap(next);
        ++generation;

        // Busca local periodica a cada 10 geracoes no melhor individuo e em 1 do top 25%.
        if (use_local_search && generation % 10 == 0 && population.size() == config.population_size &&
            budget.used() < evolution_limit) {
            std::stable_sort(population.begin(), population.end(), better_individual);
            const auto start_search = budget.used();
            const auto improve = [&](Individual& individual) {
                local_search_pattern(evaluator, individual, periodic_steps, false,
                                     budget, evolution_limit, rng);
                consider(individual);
            };
            const auto top_quarter = (population.size() + 3) / 4;
            improve(population.front());
            if (top_quarter > 1 && budget.used() < evolution_limit) {
                std::uniform_int_distribution<std::size_t> draw(1, top_quarter - 1);
                improve(population[draw(rng)]);
            }
            result.periodic_search_calls += budget.used() - start_search;
        }

        if (start_fitness - result.best->evaluation().fitness > 1.0e-3) {
            stagnant_generations = 0;
        } else {
            ++stagnant_generations;
        }
        // Imigracao parcial (30% piores) apos stagnation_generations sem ganho > 1e-3 m/s.
        if (stagnant_generations == config.stagnation_generations && can_evaluate()) {
            std::stable_sort(population.begin(), population.end(), better_individual);
            const auto replace_count = std::max<std::size_t>(1, population.size() * 3 / 10);
            for (std::size_t i = 0; i < replace_count && can_evaluate(); ++i) {
                auto& immigrant = population[population.size() - 1 - i];
                immigrant = initialize_individual(instance, i % 2 != 0, rng);
                evaluate(immigrant);
                ++result.immigrants_evaluated;
            }
            stagnant_generations = 0;
        }
        record();
        // Evita loop infinito se efemerides invalidas impedirem consumo do orcamento.
        if (budget.used() == start_calls) {
            break;
        }
    }
    if (use_local_search && !budget.exhausted()) {
        const auto start_polishing = budget.used();
        local_search_pattern(evaluator, *result.best, polishing_steps, true,
                             budget, budget.limit(), rng);
        result.polishing_calls = budget.used() - start_polishing;
        if (result.polishing_calls > 0) {
            record();
        }
    }
    result.lamberts_used = budget.used();
    return result;
}

}  // namespace gtoc_opt::ga
