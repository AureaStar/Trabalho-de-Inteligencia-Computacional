#pragma once

#include <optional>
#include <random>
#include <vector>

#include "ga/config.hpp"
#include "ga/individual.hpp"

namespace gtoc_opt::ga {

struct GeneticHistoryEntry {
    std::uint64_t lamberts_used;
    double best_fitness;
    double best_raw_dv;
    bool feasible;
};

struct GeneticResult {
    std::optional<Individual> best;
    std::vector<GeneticHistoryEntry> history;
    std::uint64_t lamberts_used{0};
    std::size_t immigrants_evaluated{0};
    std::uint64_t periodic_search_calls{0};
    std::uint64_t polishing_calls{0};
};

/// Returns an empty result if the budget cannot cover one complete trajectory.
/// The pure GA leaves any remainder smaller than a trajectory unused.
/// The history includes initialization, partial generations, and final polishing.
GeneticResult run_genetic_algorithm(const problem::Evaluator& evaluator,
                                    const GeneticConfig& config, std::mt19937_64& rng);

}  // namespace gtoc_opt::ga
