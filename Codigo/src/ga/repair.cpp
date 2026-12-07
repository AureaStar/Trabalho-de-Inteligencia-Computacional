#include "ga/repair.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace gtoc_opt::ga {

void repair_chronological(std::vector<double>& epochs_mjd, const problem::MissionInstance& instance) {
    const auto m = instance.num_bodies();
    const double min_tof = instance.tof_min_days;
    if (epochs_mjd.size() != m || instance.lower_mjd.size() != m ||
        instance.upper_mjd.size() != m || !std::isfinite(min_tof) || min_tof < 0.0) {
        throw std::invalid_argument("Invalid dimensions or minimum flight time");
    }

    auto latest = instance.upper_mjd;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    // Passada reversa: reserva folga ToF_min para todos os encontros futuros antes de limitar cada gene.
    for (std::size_t k = m; k > 0;) {
        --k;
        if (k + 1 < m) {
            double limit = latest[k + 1] - min_tof;
            // Protecao contra perda de 1 ULP em ponto flutuante ao subtrair min_tof.
            if (latest[k + 1] - limit < min_tof) {
                limit = std::nextafter(limit, -infinity);
            }
            latest[k] = std::min(latest[k], limit);
        }
        if (!std::isfinite(instance.upper_mjd[k]) || !std::isfinite(instance.lower_mjd[k]) ||
            instance.lower_mjd[k] > latest[k]) {
            throw std::invalid_argument("Inconsistent encounter windows");
        }
    }

    // Passada direta: garante ordem cronologica estrita com t_k - t_{k-1} >= min_tof.
    for (std::size_t k = 0; k < m; ++k) {
        double lo = instance.lower_mjd[k];
        if (k > 0) {
            const double previous = epochs_mjd[k - 1];
            double earliest = previous + min_tof;
            if (earliest - previous < min_tof) {
                earliest = std::nextafter(earliest, infinity);
            }
            lo = std::max(lo, earliest);
        }
        epochs_mjd[k] = std::isnan(epochs_mjd[k]) ? lo : std::clamp(epochs_mjd[k], lo, latest[k]);
    }
}

}  // namespace gtoc_opt::ga
