#pragma once

#include <optional>
#include <vector>

namespace gtoc_opt::experiment {

/// Resumo estatistico de uma amostra (melhor, media, mediana e desvio-padrao populacional).
struct Distribution {
    double best;
    double mean;
    double median;
    double stddev;
};

/// Calcula as metricas descritivas usando desvio-padrao populacional (divisor N).
std::optional<Distribution> summarize(std::vector<double> values);

}  // namespace gtoc_opt::experiment
