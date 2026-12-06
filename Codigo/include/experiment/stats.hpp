#pragma once

#include <optional>
#include <vector>

namespace gtoc_opt::experiment {

struct Distribution {
    double best;
    double mean;
    double median;
    double stddev;
};

/// Population standard deviation across the supplied observations.
std::optional<Distribution> summarize(std::vector<double> values);

}  // namespace gtoc_opt::experiment
