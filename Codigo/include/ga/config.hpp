#pragma once

#include <cstddef>
#include <cstdint>

namespace gtoc_opt::ga {

/// Modo de execucao da metaheuristica: AG puro ou AG com busca local incremental.
enum class GeneticMode { ga, ga_ls };

/// Parametros compartilhados do Algoritmo Genético e do orçamento de Lambert.
struct GeneticConfig {
    std::uint64_t max_lamberts;           // Teto global de chamadas ao solucionador de Lambert
    std::size_t population_size{60};      // Tamanho da populacao por geracao
    std::size_t stagnation_generations{25}; // Geracoes sem melhora para disparar imigracao
    GeneticMode mode{GeneticMode::ga};    // Estrategia selecionada (ga ou ga_ls)
};

}  // namespace gtoc_opt::ga
