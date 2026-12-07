#include "experiment/runner.hpp"

#include <chrono>
#include <exception>
#include <limits>
#include <stdexcept>

namespace gtoc_opt::experiment {

std::vector<Run> run_experiment(const problem::Evaluator& evaluator, const ExperimentConfig& config) {
    if (config.runs == 0 || config.runs > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        config.runs - 1 > std::numeric_limits<std::uint64_t>::max() - config.seed_base ||
        config.jobs < 1 || config.genetic.max_lamberts < evaluator.instance().num_arcs()) {
        throw std::invalid_argument("Invalid runs, seed range, jobs or Lambert budget");
    }
#ifndef _OPENMP
    if (config.jobs != 1) {
        throw std::invalid_argument("This build supports one worker. Enable OpenMP for --jobs greater than 1.");
    }
#endif

    std::vector<Run> runs(config.runs);
    std::vector<std::exception_ptr> failures(config.runs);
    // Cada thread cria seu proprio mt19937_64 isolado para preservar determinismo bit-a-bit;
    // excecoes sao capturadas por indice e relancadas na ordem original apos o join.
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(config.jobs)
#endif
    for (int i = 0; i < static_cast<int>(config.runs); ++i) {
        try {
            auto& run = runs[i];
            run.seed = config.seed_base + i;
            std::mt19937_64 rng(run.seed);
            const auto start = std::chrono::steady_clock::now();
            run.result = ga::run_genetic_algorithm(evaluator, config.genetic, rng);
            run.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        } catch (...) {
            failures[i] = std::current_exception();
        }
    }
    for (const auto& failure : failures) {
        if (failure) {
            std::rethrow_exception(failure);
        }
    }
    return runs;
}

}  // namespace gtoc_opt::experiment
