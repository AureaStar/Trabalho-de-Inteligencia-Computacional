#pragma once

#include <fstream>

#include "experiment/runner.hpp"

namespace gtoc_opt::experiment {

/// Converte o modo enum para o rotulo textual usado na CLI, pastas e CSVs ("ga" ou "ga_ls").
const char* mode_name(ga::GeneticMode mode) noexcept;

/// Gerencia a gravacao dos arquivos CSV/TXT por instancia/modo e os consolidados globais.
class Exporter {
public:
    explicit Exporter(std::filesystem::path root);
    /// Exporta estatisticas, detalhes das rodadas, convergencia e melhor trajetoria.
    void write(const problem::MissionInstance& instance, const ExperimentConfig& config,
               const std::vector<Run>& runs);
    /// Fecha explicitamente os fluxos consolidados (comparison_summary e comparison_convergence).
    void finish();

private:
    std::filesystem::path root_;
    std::ofstream comparison_;
    std::ofstream convergence_;
};

}  // namespace gtoc_opt::experiment
