#pragma once

#include <filesystem>
#include <vector>

#include "ga/genetic_algorithm.hpp"

namespace gtoc_opt::experiment {

/// Registro de uma execucao independente (semente, tempo de parede e resultado do AG).
struct Run {
    std::uint64_t seed{};
    double seconds{};
    ga::GeneticResult result;
};

/// Configuracao da campanha experimental (parametros do AG, repeticoes e threads OpenMP).
struct ExperimentConfig {
    ga::GeneticConfig genetic{1000000};
    std::size_t runs{30};
    std::uint64_t seed_base{42};
    int jobs{1};
};

/// Executa config.runs rodadas independentes com seed = seed_base + run_id.
/// Suporta paralelismo via OpenMP mantendo determinismo bit-a-bit por semente.
std::vector<Run> run_experiment(const problem::Evaluator& evaluator, const ExperimentConfig& config);

}  // namespace gtoc_opt::experiment
