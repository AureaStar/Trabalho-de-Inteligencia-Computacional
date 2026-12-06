#pragma once

#include <fstream>

#include "experiment/runner.hpp"

namespace gtoc_opt::experiment {

const char* mode_name(ga::GeneticMode mode) noexcept;

class Exporter {
public:
    explicit Exporter(std::filesystem::path root);
    void write(const problem::MissionInstance& instance, const ExperimentConfig& config,
               const std::vector<Run>& runs);
    void finish();

private:
    std::filesystem::path root_;
    std::ofstream comparison_;
    std::ofstream convergence_;
};

}  // namespace gtoc_opt::experiment
