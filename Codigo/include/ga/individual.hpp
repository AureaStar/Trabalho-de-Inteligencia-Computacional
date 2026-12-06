#pragma once

#include <utility>
#include <vector>

#include "problem/evaluator.hpp"

namespace gtoc_opt::ga {

class Individual {
public:
    explicit Individual(std::vector<double> epochs_mjd) : t_(std::move(epochs_mjd)) {}

    const std::vector<double>& epochs_mjd() const noexcept { return t_; }
    const problem::EvaluationResult& evaluation() const noexcept { return cache_; }

private:
    friend class problem::Evaluator;

    std::vector<double> t_;
    problem::EvaluationResult cache_;
    const problem::Evaluator* evaluator_{nullptr};
};

}  // namespace gtoc_opt::ga
