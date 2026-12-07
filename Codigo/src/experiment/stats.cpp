#include "experiment/stats.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace gtoc_opt::experiment {

std::optional<Distribution> summarize(std::vector<double> values) {
    if (values.empty()) {
        return std::nullopt;
    }
    std::sort(values.begin(), values.end());
    const auto count = values.size();
    const double mean = std::accumulate(values.begin(), values.end(), 0.0) / count;
    double variance_sum = 0.0;
    for (double value : values) {
        const double difference = value - mean;
        variance_sum += difference * difference;
    }
    // std::midpoint evita overflow ao tirar a media dos dois elementos centrais.
    const double median = std::midpoint(values[(count - 1) / 2], values[count / 2]);
    return Distribution{values.front(), mean, median, std::sqrt(variance_sum / count)};
}

}  // namespace gtoc_opt::experiment
