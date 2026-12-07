#pragma once

#include <random>
#include <vector>

#include "ga/individual.hpp"

namespace gtoc_opt::ga {

/// Ordenacao lexicografica: menor fitness, depois menor raw_dv e preferencia por viabilidade.
bool better_individual(const Individual& lhs, const Individual& rhs) noexcept;

/// Gera e repara um individuo inicial (sorteio uniforme ou perfil quase-linear com ruido).
Individual initialize_individual(const problem::MissionInstance& instance,
                                 bool quasi_linear, std::mt19937_64& rng);

/// Selecao por torneio de tamanho K = 3 com reposicao.
const Individual& select_tournament(const std::vector<Individual>& population, std::mt19937_64& rng);

/// Gera descendente via BLX-alpha, mutacao adaptativa e fuga guiada por custo nodal/bloco.
Individual make_offspring(const Individual& first, const Individual& second,
                          const problem::MissionInstance& instance, double budget_fraction,
                          std::mt19937_64& rng, double stagnation_ratio = 0.0);

}  // namespace gtoc_opt::ga
