#include "ga/local_search.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace gtoc_opt::ga {

void local_search_pattern(const problem::Evaluator& evaluator, Individual& individual,
                          std::span<const double> steps, bool repeat_until_stable,
                          astro::LambertBudget& budget, std::uint64_t call_limit,
                          std::mt19937_64& rng) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const auto& instance = evaluator.instance();
    const auto& epochs = individual.epochs_mjd();
    const auto m = epochs.size();
    const double min_tof = instance.tof_min_days;
    const auto limit = std::min(call_limit, budget.limit());
    std::vector<std::size_t> order(m);
    std::iota(order.begin(), order.end(), 0);

    bool improved;
    do {
        improved = false;
        for (const double step : steps) {
            if (budget.used() >= limit) {
                return;
            }
            // Ordem aleatoria a cada passo evita vies posicional entre inicio e fim da missao.
            std::shuffle(order.begin(), order.end(), rng);
            for (const auto k : order) {
                double lo = instance.lower_mjd[k];
                double hi = instance.upper_mjd[k];
                if (k > 0) {
                    const double previous = epochs[k - 1];
                    double bound = previous + min_tof;
                    if (bound - previous < min_tof) {
                        bound = std::nextafter(bound, infinity);
                    }
                    lo = std::max(lo, bound);
                }
                if (k + 1 < m) {
                    const double next = epochs[k + 1];
                    double bound = next - min_tof;
                    if (next - bound < min_tof) {
                        bound = std::nextafter(bound, -infinity);
                    }
                    hi = std::min(hi, bound);
                }
                // Interrompe direcoes deste no caso o saldo nao comporte 2 arcos, mas nao sai
                // da busca inteira porque um no de borda (custo 1) ainda pode caber no saldo.
                const double origin = epochs[k];
                const auto cost = static_cast<std::uint64_t>(k > 0) + (k + 1 < m);
                for (const double direction : {-1.0, 1.0}) {
                    if (budget.used() == limit) {
                        return;
                    }
                    if (cost > limit - budget.used()) {
                        break;
                    }
                    const double candidate = std::clamp(origin + direction * step, lo, hi);
                    if (candidate == epochs[k]) {
                        continue;
                    }
                    const double before = individual.evaluation().fitness;
                    const auto snapshot = evaluator.evaluate_single_date_update(individual, k, candidate, &budget);
                    // Aceita melhoria estrita na hora; caso contrario restaura o cache em O(1).
                    if (individual.evaluation().fitness < before) {
                        improved = true;
                    } else {
                        evaluator.rollback_date_update(individual, *snapshot);
                    }
                }
            }
        }
    } while (repeat_until_stable && improved);
}

}  // namespace gtoc_opt::ga
