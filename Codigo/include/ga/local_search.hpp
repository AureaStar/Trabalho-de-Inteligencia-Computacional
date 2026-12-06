#pragma once

#include <random>
#include <span>

#include "ga/individual.hpp"

namespace gtoc_opt::ga {

/// Applies improving coordinate moves to an evaluated, chronologically repaired individual.
/// call_limit is an absolute ceiling on budget.used(), including prior evaluations.
void local_search_pattern(const problem::Evaluator& evaluator, Individual& individual,
                          std::span<const double> steps, bool repeat_until_stable,
                          astro::LambertBudget& budget, std::uint64_t call_limit,
                          std::mt19937_64& rng);

}  // namespace gtoc_opt::ga
