#pragma once

#include <utility>
#include <vector>

#include "problem/evaluator.hpp"

namespace gtoc_opt::ga {

/// Cromossomo de codificacao real (datas em MJD) acoplado ao cache de avaliacao.
class Individual {
public:
    explicit Individual(std::vector<double> epochs_mjd) : t_(std::move(epochs_mjd)) {}

    const std::vector<double>& epochs_mjd() const noexcept { return t_; }
    const problem::EvaluationResult& evaluation() const noexcept { return cache_; }

private:
    friend class problem::Evaluator;

    std::vector<double> t_;                      // Vetor de datas continuas (MJD)
    problem::EvaluationResult cache_;            // Estados, arcos e metricas em cache
    const problem::Evaluator* evaluator_{nullptr}; // Garante consistencia no modo incremental
};

}  // namespace gtoc_opt::ga
