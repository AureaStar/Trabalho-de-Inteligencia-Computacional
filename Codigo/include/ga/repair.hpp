#pragma once

#include <vector>

#include "problem/mission_instance.hpp"

namespace gtoc_opt::ga {

/// Enforces the windows and minimum flight time. Throws for inconsistent windows.
void repair_chronological(std::vector<double>& epochs_mjd, const problem::MissionInstance& instance);

}  // namespace gtoc_opt::ga
