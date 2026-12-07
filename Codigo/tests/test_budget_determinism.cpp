#include <algorithm>
#include <bit>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <stdexcept>

#include "ga/genetic_algorithm.hpp"

namespace {

using namespace gtoc_opt;

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

bool same_bits(double lhs, double rhs) {
    return std::bit_cast<std::uint64_t>(lhs) == std::bit_cast<std::uint64_t>(rhs);
}

bool same_trajectory(const ga::GeneticResult& lhs, const ga::GeneticResult& rhs) {
    const auto& first = lhs.best->epochs_mjd();
    const auto& second = rhs.best->epochs_mjd();
    return std::equal(first.begin(), first.end(), second.begin(), second.end(), same_bits);
}

ga::GeneticResult run(const problem::Evaluator& evaluator, const ga::GeneticConfig& config,
                      std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    auto result = ga::run_genetic_algorithm(evaluator, config, rng);
    require(result.lamberts_used <= config.max_lamberts, "Lambert budget exceeded");
    const auto& instance = evaluator.instance();
    const auto arcs = instance.num_arcs();
    if (config.mode == ga::GeneticMode::ga) {
        require(config.max_lamberts - result.lamberts_used < arcs, "A complete evaluation still fits");
    }
    if (config.max_lamberts < arcs) {
        require(!result.best && result.history.empty() && result.lamberts_used == 0,
                "A partial trajectory was evaluated");
        return result;
    }

    require(result.best && !result.history.empty(), "Missing trajectory or history");
    const auto& epochs = result.best->epochs_mjd();
    for (std::size_t k = 0; k < epochs.size(); ++k) {
        require(epochs[k] >= instance.lower_mjd[k] && epochs[k] <= instance.upper_mjd[k],
                "A gene fell outside its window");
        require(k == 0 || epochs[k] - epochs[k - 1] >= instance.tof_min_days,
                "A gene violated minimum flight time");
    }

    const auto initialization_limit = config.mode == ga::GeneticMode::ga_ls
        ? std::max<std::uint64_t>(arcs, config.max_lamberts - config.max_lamberts / 10)
        : config.max_lamberts;
    const auto used_in_initialization = std::min<std::uint64_t>(config.population_size, initialization_limit / arcs) * arcs;
    require(result.history.front().lamberts_used == used_in_initialization, "Wrong initialization cost");
    std::uint64_t previous_calls = 0;
    double previous_fitness = result.history.front().best_fitness;
    for (const auto& row : result.history) {
        require(row.lamberts_used > previous_calls && row.lamberts_used <= config.max_lamberts &&
                    (config.mode == ga::GeneticMode::ga_ls ||
                     (row.lamberts_used - previous_calls) % arcs == 0),
                "Invalid history budget");
        require(std::isfinite(row.best_fitness) && row.best_fitness <= previous_fitness,
                "BestFitness increased or became nonfinite");
        previous_calls = row.lamberts_used;
        previous_fitness = row.best_fitness;
    }

    const auto& last = result.history.back();
    const auto& best = result.best->evaluation();
    const auto full = evaluator.evaluate_full(epochs);
    require(!best.budget_exhausted && last.lamberts_used == result.lamberts_used &&
                same_bits(last.best_fitness, best.fitness) && same_bits(last.best_raw_dv, best.raw_dv) &&
                last.feasible == best.feasible && same_bits(best.fitness, full.fitness) &&
                same_bits(best.raw_dv, full.raw_dv) && best.feasible == full.feasible,
            "Final history, cache and full evaluation disagree");
    return result;
}

void check_reproducibility(const ga::GeneticResult& first, const ga::GeneticResult& repeated,
                           const ga::GeneticResult& different) {
    require(same_trajectory(first, repeated), "Same seed changed the trajectory");
    require(!same_trajectory(first, different), "Different seeds produced the same trajectory");
    require(first.lamberts_used == repeated.lamberts_used &&
                first.immigrants_evaluated == repeated.immigrants_evaluated &&
                first.periodic_search_calls == repeated.periodic_search_calls &&
                first.polishing_calls == repeated.polishing_calls &&
                first.history.size() == repeated.history.size(),
            "Same seed changed execution counts");
    for (std::size_t i = 0; i < first.history.size(); ++i) {
        const auto& a = first.history[i];
        const auto& b = repeated.history[i];
        require(a.lamberts_used == b.lamberts_used && same_bits(a.best_fitness, b.best_fitness) &&
                    same_bits(a.best_raw_dv, b.best_raw_dv) && a.feasible == b.feasible,
                "Same seed changed the history");
    }
}

void test_instance(const problem::AsteroidCatalog& catalog, const problem::MissionInstance& instance) {
    const problem::Evaluator evaluator(catalog, instance);
    const auto arcs = instance.num_arcs();
    run(evaluator, {0}, 42);
    run(evaluator, {arcs - 1}, 42);
    run(evaluator, {arcs}, 42);
    run(evaluator, {4 * arcs + 1}, 42);

    // Leave room for one child in a partial generation after a full generation.
    const ga::GeneticConfig partial{(10 + 8 + 1) * arcs, 10};
    const auto short_run = run(evaluator, partial, 42);
    require(short_run.history.size() == 3 && short_run.history[1].lamberts_used == 18 * arcs &&
                short_run.history[2].lamberts_used == partial.max_lamberts,
            "Elites consumed Lambert calls or the partial generation was not recorded");

    // Lower the threshold so this test exercises immigration even on short runs.
    const ga::GeneticConfig config{340 * arcs + 7, 10, 1};
    const auto first = run(evaluator, config, 40201);
    const auto repeated = run(evaluator, config, 40201);
    const auto different = run(evaluator, config, 40202);
    check_reproducibility(first, repeated, different);
    const ga::GeneticConfig ga_ls_config{config.max_lamberts, 10, 1, ga::GeneticMode::ga_ls};
    for (const auto budget : {std::uint64_t{0}, std::uint64_t{arcs - 1}, std::uint64_t{arcs}, std::uint64_t{arcs + 1}}) {
        run(evaluator, {budget, 10, 1, ga::GeneticMode::ga_ls}, 42);
    }
    const auto hybrid = run(evaluator, ga_ls_config, 40201);
    check_reproducibility(hybrid, run(evaluator, ga_ls_config, 40201), run(evaluator, ga_ls_config, 40202));
    const auto search_calls = hybrid.periodic_search_calls + hybrid.polishing_calls;
    require(hybrid.periodic_search_calls > 0 && hybrid.polishing_calls > 0 &&
                search_calls <= hybrid.lamberts_used && (hybrid.lamberts_used - search_calls) % arcs == 0,
            "Missing or inconsistent Lambert accounting for local searches");
    std::cout << instance.name << " ga_ls used=" << hybrid.lamberts_used
              << " periodic=" << hybrid.periodic_search_calls << " polishing=" << hybrid.polishing_calls
              << '\n';
    require(first.immigrants_evaluated > 0, "Immigration was never exercised");
    std::cout << instance.name << " used=" << first.lamberts_used << '/' << config.max_lamberts
              << " history_rows=" << first.history.size() << " immigrants=" << first.immigrants_evaluated
              << " first_fitness=" << first.history.front().best_fitness
              << " final_fitness=" << first.history.back().best_fitness << '\n';
}

bool pilot(const problem::AsteroidCatalog& catalog, const problem::MissionInstance& instance) {
    constexpr std::uint64_t budget = 1000000;
    constexpr std::uint64_t seed = 42;
    const problem::Evaluator evaluator(catalog, instance);
    const auto pure = run(evaluator, {budget}, seed);
    const auto with_local_search = run(evaluator, {budget, 60, 25, ga::GeneticMode::ga_ls}, seed);
    const auto print = [&](std::string_view mode, const ga::GeneticResult& result) {
        const auto& best = result.best->evaluation();
        std::cout << std::fixed << std::setprecision(6) << std::boolalpha
                  << instance.name << ' ' << mode << " seed=" << seed << " budget=" << budget
                  << " dv=" << best.raw_dv << " feasible=" << best.feasible
                  << " fitness=" << best.fitness << " calls=" << result.lamberts_used
                  << " periodic=" << result.periodic_search_calls
                  << " polishing=" << result.polishing_calls << '\n';
    };
    print("ga", pure);
    print("ga_ls", with_local_search);
    const auto& baseline = pure.best->evaluation();
    const auto& improved = with_local_search.best->evaluation();
    return improved.fitness < baseline.fitness && improved.raw_dv < baseline.raw_dv &&
           (!baseline.feasible || improved.feasible);
}

}  // namespace

int main(int argc, char* argv[]) {
    const auto input = std::filesystem::path(GTOC_WORKSPACE_ROOT) /
                       "Multi_Flyby_Dynamic_Programming/code/input";
    const auto gtoc4 = problem::load_gtoc4_catalog(input / "GTOC4_data.txt");
    const auto gtoc11 = problem::load_gtoc11_catalog(input / "Candidate_Asteroids.txt");
    if (argc == 2 && std::string_view(argv[1]) == "--pilot") {
        const bool gtoc4_improved = pilot(gtoc4, problem::make_gtoc4_impulsive_instance());
        const bool gtoc11_improved = pilot(gtoc11, problem::make_gtoc11_instance(1));
        return gtoc4_improved && gtoc11_improved ? 0 : 1;
    }
    test_instance(gtoc4, problem::make_gtoc4_impulsive_instance());
    for (const auto& instance : problem::make_all_gtoc11_instances()) {
        test_instance(gtoc11, instance);
    }
}
