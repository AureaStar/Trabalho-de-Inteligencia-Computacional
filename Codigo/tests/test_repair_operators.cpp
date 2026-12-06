#include <algorithm>
#include <iostream>
#include <random>
#include <stdexcept>

#include "ga/repair.hpp"

namespace {

void test_repair(const gtoc_opt::problem::MissionInstance& instance, std::mt19937_64& rng) {
    const auto m = instance.num_bodies();
    std::uniform_real_distribution<double> dates(instance.lower_mjd.front() - 1000.0,
                                                 instance.upper_mjd.back() + 1000.0);
    std::vector<double> epochs(m);
    for (int trial = 0; trial < 1000; ++trial) {
        for (double& epoch : epochs) {
            epoch = dates(rng);
        }
        if (trial % 3 == 0) {
            std::sort(epochs.rbegin(), epochs.rend());
        } else if (trial % 3 == 1) {
            epochs.front() = instance.upper_mjd.front() + 1.0;
            epochs.back() = instance.lower_mjd.back() - 1.0;
        }
        gtoc_opt::ga::repair_chronological(epochs, instance);
        for (std::size_t k = 0; k < m; ++k) {
            if (!(epochs[k] >= instance.lower_mjd[k] && epochs[k] <= instance.upper_mjd[k]) ||
                (k > 0 && !(epochs[k] - epochs[k - 1] >= instance.tof_min_days))) {
                throw std::runtime_error(instance.name + " repair violated a constraint");
            }
        }
        const auto repaired = epochs;
        gtoc_opt::ga::repair_chronological(epochs, instance);
        if (epochs != repaired) {
            throw std::runtime_error(instance.name + " repair was not idempotent");
        }
    }
    std::cout << instance.name << " repaired 1000 vectors\n";
}

}  // namespace

int main() {
    std::mt19937_64 rng(30301);
    test_repair(gtoc_opt::problem::make_gtoc4_impulsive_instance(), rng);
    for (const auto& instance : gtoc_opt::problem::make_all_gtoc11_instances()) {
        test_repair(instance, rng);
    }

    auto instance = gtoc_opt::problem::make_gtoc4_impulsive_instance();
    auto epochs = instance.reference_winner_mjd;
    instance.upper_mjd.back() = instance.lower_mjd.back() - 1.0;
    try {
        gtoc_opt::ga::repair_chronological(epochs, instance);
    } catch (const std::invalid_argument&) {
        return epochs == instance.reference_winner_mjd ? 0 : 1;
    }
    return 1;
}
