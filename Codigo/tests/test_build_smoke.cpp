#include <cstdint>
#include <iostream>
#include <random>
#include <string>

#include "project_info.hpp"

int main() {
    const std::string banner = gtoc_opt::project_banner();
    if (banner.empty()) {
        std::cerr << "FAIL: project_banner() returned empty string\n";
        return 1;
    }

    // Verifica determinismo basico de std::mt19937_64 com seed explicita.
    constexpr std::uint64_t kSeed = 20261207ULL;
    std::mt19937_64 rng_a(kSeed);
    std::mt19937_64 rng_b(kSeed);
    for (int i = 0; i < 16; ++i) {
        if (rng_a() != rng_b()) {
            std::cerr << "FAIL: std::mt19937_64 determinism check failed\n";
            return 1;
        }
    }

    std::cout << "PASS: " << banner << '\n';
    return 0;
}
