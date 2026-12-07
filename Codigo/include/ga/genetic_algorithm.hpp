#pragma once

#include <optional>
#include <random>
#include <vector>

#include "ga/config.hpp"
#include "ga/individual.hpp"

namespace gtoc_opt::ga {

/// Ponto amostrado da curva de convergencia ao longo do orcamento de Lambert.
struct GeneticHistoryEntry {
    std::uint64_t lamberts_used;
    double best_fitness;
    double best_raw_dv;
    bool feasible;
};

/// Resultado consolidado de uma execucao do AG (puro ou com busca local incremental).
struct GeneticResult {
    std::optional<Individual> best;
    std::vector<GeneticHistoryEntry> history;
    std::uint64_t lamberts_used{0};
    std::size_t immigrants_evaluated{0};
    std::uint64_t periodic_search_calls{0};
    std::uint64_t polishing_calls{0};
};

/// Executa o Algoritmo Genetico (ga ou ga_ls) respeitando estritamente config.max_lamberts.
/// Retorna resultado vazio se o orcamento nao cobrir uma trajetoria completa (M-1 arcos).
/// O historico registra inicializacao, cada geracao (inclusive parcial) e polimento final.
GeneticResult run_genetic_algorithm(const problem::Evaluator& evaluator,
                                    const GeneticConfig& config, std::mt19937_64& rng);

}  // namespace gtoc_opt::ga
