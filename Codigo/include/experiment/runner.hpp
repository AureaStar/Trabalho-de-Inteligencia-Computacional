#pragma once

#include <filesystem>
#include <vector>

#include "ga/genetic_algorithm.hpp"

namespace gtoc_opt::experiment {

struct Run {
    std::uint64_t seed{};
    double seconds{};
    ga::GeneticResult result;
};

struct ExperimentConfig {
    ga::GeneticConfig genetic{1000000};
    std::size_t runs{30};
    std::uint64_t seed_base{42};
    int jobs{1};
};

std::vector<Run> run_experiment(const problem::Evaluator& evaluator, const ExperimentConfig& config);

}  // namespace gtoc_opt::experiment
