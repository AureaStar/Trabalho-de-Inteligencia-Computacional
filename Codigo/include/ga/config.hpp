#pragma once

#include <cstddef>
#include <cstdint>

namespace gtoc_opt::ga {

struct GeneticConfig {
    std::uint64_t max_lamberts;
    std::size_t population_size{60};
    std::size_t stagnation_generations{25};
};

}  // namespace gtoc_opt::ga
