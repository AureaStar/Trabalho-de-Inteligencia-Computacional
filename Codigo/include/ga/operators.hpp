#pragma once

#include <random>
#include <vector>

#include "ga/individual.hpp"

namespace gtoc_opt::ga {

bool better_individual(const Individual& lhs, const Individual& rhs) noexcept;

Individual initialize_individual(const problem::MissionInstance& instance,
                                 bool quasi_linear, std::mt19937_64& rng);

const Individual& select_tournament(const std::vector<Individual>& population, std::mt19937_64& rng);

Individual make_offspring(const Individual& first, const Individual& second,
                          const problem::MissionInstance& instance, double budget_fraction,
                          std::mt19937_64& rng, double stagnation_ratio = 0.0);

}  // namespace gtoc_opt::ga
