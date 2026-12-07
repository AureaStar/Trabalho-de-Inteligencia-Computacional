#include <charconv>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

#include "experiment/exporter.hpp"

namespace {

using namespace gtoc_opt;
namespace fs = std::filesystem;

fs::path utf8_path(std::string_view value) {
#if defined(__cpp_char8_t)
    return fs::path(std::u8string(value.begin(), value.end()));
#else
    return fs::u8path(value);
#endif
}

void print_help() {
    std::cout << "gtoc_opt [--problem gtoc4|gtoc11|all] [--mission 1..10|all]\n"
                 "         [--mode ga|ga_ls|both] [--budget N] [--runs N]\n"
                 "         [--seed-base S] [--pop N] [--jobs N] [--out-dir PATH]\n"
                 "Defaults: all problems and missions, both modes, budget 1000000,\n"
                 "30 runs, seed base 42, population 60, one worker, Codigo/results.\n"
                 "Run IDs start at zero. --jobs greater than one requires OpenMP.\n";
}

// Parse estrito de inteiros via std::from_chars (rejeita sufixos invalidos).
template<class Integer>
Integer parse_integer(std::string_view value, std::string_view option) {
    Integer result{};
    const auto end = value.data() + value.size();
    const auto parsed = std::from_chars(value.data(), end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end) {
        throw std::invalid_argument("Invalid integer for " + std::string(option));
    }
    return result;
}

int execute(int argc, char* argv[]) {
    const auto code_dir = fs::weakly_canonical(utf8_path(GTOC_CODE_DIR));
    auto output_dir = code_dir / "results";
    std::string_view selected_problem = "all";
    std::string_view selected_mode = "both";
    int mission = 0;
    experiment::ExperimentConfig config;

    for (int i = 1; i < argc; ++i) {
        const std::string_view option = argv[i];
        if (option == "--help" || option == "-h") {
            print_help();
            return 0;
        }
        if (++i == argc) {
            throw std::invalid_argument("Missing value for " + std::string(option));
        }
        const std::string_view value = argv[i];
        if (option == "--problem") {
            selected_problem = value;
        } else if (option == "--mode") {
            selected_mode = value;
        } else if (option == "--mission") {
            if (value == "all") {
                mission = 0;
            } else {
                mission = parse_integer<int>(value, option);
                if (mission < 1 || mission > 10) {
                    throw std::invalid_argument("--mission must be 1..10 or all");
                }
            }
        } else if (option == "--budget") {
            config.genetic.max_lamberts = parse_integer<std::uint64_t>(value, option);
        } else if (option == "--runs") {
            config.runs = parse_integer<std::size_t>(value, option);
        } else if (option == "--seed-base") {
            config.seed_base = parse_integer<std::uint64_t>(value, option);
        } else if (option == "--pop") {
            config.genetic.population_size = parse_integer<std::size_t>(value, option);
        } else if (option == "--jobs") {
            config.jobs = parse_integer<int>(value, option);
        } else if (option == "--out-dir") {
            output_dir = utf8_path(value);
        } else {
            throw std::invalid_argument("Unknown option " + std::string(option));
        }
    }

    if (selected_problem != "gtoc4" && selected_problem != "gtoc11" && selected_problem != "all") {
        throw std::invalid_argument("--problem must be gtoc4, gtoc11 or all");
    }
    if (selected_mode != "ga" && selected_mode != "ga_ls" && selected_mode != "both") {
        throw std::invalid_argument("--mode must be ga, ga_ls or both");
    }
    if (selected_problem == "gtoc4" && mission != 0) {
        throw std::invalid_argument("A numbered --mission applies only to GTOC11");
    }

    // Trava de seguranca: impede gravar saidas fora de Codigo/ (ex.: pastas somente leitura).
    output_dir = fs::weakly_canonical(output_dir);
    const auto relative = output_dir.lexically_relative(code_dir);
    if (relative.empty() || relative == "." || *relative.begin() == "..") {
        throw std::invalid_argument("--out-dir must be inside Codigo");
    }
    if (config.runs == 0 || config.genetic.population_size < 3 || config.jobs < 1) {
        throw std::invalid_argument("Requires --runs >= 1, --pop >= 3 and --jobs >= 1");
    }

    const auto input = code_dir.parent_path() / "Multi_Flyby_Dynamic_Programming/code/input";
    experiment::Exporter exporter(output_dir);
    const auto execute_instance = [&](const auto& catalog, const auto& instance) {
        const problem::Evaluator evaluator(catalog, instance);
        for (const auto mode : {ga::GeneticMode::ga, ga::GeneticMode::ga_ls}) {
            const auto name = experiment::mode_name(mode);
            if (selected_mode != "both" && selected_mode != name) {
                continue;
            }
            config.genetic.mode = mode;
            std::cout << instance.name << ' ' << name << ": " << config.runs << " runs" << std::flush;
            const auto runs = experiment::run_experiment(evaluator, config);
            exporter.write(instance, config, runs);
            std::cout << " complete\n" << std::flush;
        }
    };
    if (selected_problem != "gtoc11") {
        execute_instance(problem::load_gtoc4_catalog(input / "GTOC4_data.txt"),
                         problem::make_gtoc4_impulsive_instance());
    }
    if (selected_problem != "gtoc4") {
        const auto catalog = problem::load_gtoc11_catalog(input / "Candidate_Asteroids.txt");
        if (mission == 0) {
            for (const auto& instance : problem::make_all_gtoc11_instances()) {
                execute_instance(catalog, instance);
            }
        } else {
            execute_instance(catalog, problem::make_gtoc11_instance(mission));
        }
    }
    exporter.finish();
    return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        return execute(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "gtoc_opt: " << error.what() << '\n';
        return 1;
    }
}
