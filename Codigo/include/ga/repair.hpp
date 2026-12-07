#pragma once

#include <vector>

#include "problem/mission_instance.hpp"

namespace gtoc_opt::ga {

/// Impõe as janelas [L_k, U_k] e o tempo mínimo de voo (ToF_min) em duas passadas.
/// Lança std::invalid_argument se as janelas forem fisicamente inconsistentes.
void repair_chronological(std::vector<double>& epochs_mjd, const problem::MissionInstance& instance);

}  // namespace gtoc_opt::ga
