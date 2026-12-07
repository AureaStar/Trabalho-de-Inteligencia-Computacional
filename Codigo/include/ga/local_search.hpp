#pragma once

#include <random>
#include <span>

#include "ga/individual.hpp"

namespace gtoc_opt::ga {

/// Aplica busca local por coordenadas (Pattern Search) em ordem embaralhada
/// sobre um individuo ja avaliado e cronologicamente reparado, usando cache incremental
/// e rollback O(1). call_limit define o teto absoluto sobre budget.used().
void local_search_pattern(const problem::Evaluator& evaluator, Individual& individual,
                          std::span<const double> steps, bool repeat_until_stable,
                          astro::LambertBudget& budget, std::uint64_t call_limit,
                          std::mt19937_64& rng);

}  // namespace gtoc_opt::ga
