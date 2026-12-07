#include "experiment/exporter.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <numeric>
#include <stdexcept>

#include "astro/constants.hpp"
#include "experiment/stats.hpp"

namespace gtoc_opt::experiment {
namespace {

constexpr auto summary_fields =
    "Runs,MaxLamberts,BKS_m_s,FeasibleRuns,FeasibilityPct,BestFeasibleDV_m_s,MeanFeasibleDV_m_s,"
    "MedianFeasibleDV_m_s,StddevFeasibleDV_m_s,BestGapPct,BestFitness,MeanFitness,MeanSeconds,MeanLambertsUsed";

// Abre CSV/TXT com locale classico ('.') e precisao maxima de ida-e-volta para double.
std::ofstream open_output(const std::filesystem::path& path) {
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(path);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    return out;
}

double finite(double value) {
    if (!std::isfinite(value)) {
        throw std::runtime_error("Nonfinite experimental result");
    }
    return value;
}

void write_summary(std::ostream& out, const problem::MissionInstance& instance,
                   const ExperimentConfig& config, const std::vector<Run>& runs,
                   std::size_t feasible, const std::optional<Distribution>& dv,
                   const Distribution& fitness, double seconds, double lamberts) {
    const auto bks = instance.bks_dv_ms;
    out << runs.size() << ',' << config.genetic.max_lamberts << ',' << bks << ',' << feasible << ','
        << 100.0 * feasible / runs.size() << ',';
    if (dv) {
        out << dv->best << ',' << dv->mean << ',' << dv->median << ',' << dv->stddev << ','
            << 100.0 * (dv->best / bks - 1.0);
    } else {
        out << ",,,,";
    }
    out << ',' << fitness.best << ',' << fitness.mean << ',' << seconds / runs.size() << ','
        << lamberts / runs.size() << '\n';
}

void write_trajectory(const std::filesystem::path& dir, const problem::MissionInstance& instance,
                      const Run& run, std::size_t run_id) {
    const auto& best = *run.result.best;
    const auto& eval = best.evaluation();
    auto csv = open_output(dir / "best_trajectory.csv");
    auto txt = open_output(dir / "best_trajectory.txt");
    csv << "Stage,EpochMJD,EpochSeconds,X_m,Y_m,Z_m,VX_m_s,VY_m_s,VZ_m_s,DV_m_s,TotalDV_m_s,ID,RunId,Seed,Feasible\n";
    txt << "Total DV: " << finite(eval.raw_dv) << '\n'
        << "Stage Epoch X(m) Y(m) Z(m) VX(m/s) VY(m/s) VZ(m/s) DV(m/s) TOTAL_DV ID\n";
    const auto epoch_origin = instance.type == problem::ProblemType::GTOC4_Impulsive
        ? astro::kGtoc4InitialMjd : astro::kGtoc11InitMjd;
    double total = 0.0;
    for (std::size_t k = 0; k < best.epochs_mjd().size(); ++k) {
        const double mjd = finite(best.epochs_mjd()[k]);
        const double seconds = (mjd - epoch_origin) * astro::kSecondsPerDay;
        const auto& state = eval.body_states[k];
        const double dv = finite(eval.dv_node[k]);
        total += dv;
        csv << k << ',' << mjd << ',' << seconds;
        txt << k << ' ' << seconds;
        for (const auto& xyz : {state.r, state.v}) {
            for (const double component : xyz) {
                csv << ',' << finite(component);
                txt << ' ' << component;
            }
        }
        csv << ',' << dv << ',' << total << ',' << instance.sequence[k] << ',' << run_id << ','
            << run.seed << ',' << eval.feasible << '\n';
        txt << ' ' << dv << ' ' << total << ' ' << instance.sequence[k] << '\n';
    }
    txt << "Feasible: " << std::boolalpha << eval.feasible << "\nFitness: " << finite(eval.fitness)
        << "\nSeed: " << run.seed << "\nLambert calls: " << run.result.lamberts_used << '\n';
    if (instance.type == problem::ProblemType::GTOC4_Impulsive) {
        txt << "Mass: " << finite(eval.final_mass_kg) << " kg\n";
    }
    csv.close();
    txt.close();
}

}  // namespace

const char* mode_name(ga::GeneticMode mode) noexcept {
    return mode == ga::GeneticMode::ga ? "ga" : "ga_ls";
}

Exporter::Exporter(std::filesystem::path root) : root_(std::move(root)) {
    std::filesystem::create_directories(root_);
    comparison_ = open_output(root_ / "comparison_summary.csv");
    comparison_ << "Instance,Mode," << summary_fields << '\n';
    convergence_ = open_output(root_ / "comparison_convergence.csv");
    convergence_ << "Instance,Mode,BudgetPct,LambertCheckpoint,ObservedRuns,MeanBestFitness,FeasibleIncumbentPct\n";
}

void Exporter::write(const problem::MissionInstance& instance, const ExperimentConfig& config,
                     const std::vector<Run>& runs) {
    const auto mode = mode_name(config.genetic.mode);
    const auto dir = root_ / instance.name / mode;
    std::filesystem::create_directories(dir);
    auto details = open_output(dir / "runs_detail.csv");
    details << "RunId,Seed,RawDV_m_s,Fitness,Feasible,LambertsUsados,MaxLamberts,ElapsedSeconds,"
               "PeriodicSearchCalls,PolishingCalls\n";

    std::vector<double> feasible_dv;
    std::vector<double> fitness;
    double seconds = 0.0;
    double lamberts = 0.0;
    std::size_t best_id = 0;
    for (std::size_t i = 0; i < runs.size(); ++i) {
        const auto& run = runs[i];
        const auto& result = run.result;
        if (!result.best || result.history.empty() || result.lamberts_used > config.genetic.max_lamberts) {
            throw std::runtime_error("Incomplete or out-of-budget experimental run");
        }
        const auto& eval = result.best->evaluation();
        fitness.push_back(finite(eval.fitness));
        if (eval.feasible) {
            feasible_dv.push_back(finite(eval.raw_dv));
        }
        const auto& incumbent = runs[best_id].result.best->evaluation();
        if ((eval.feasible && !incumbent.feasible) ||
            (eval.feasible == incumbent.feasible &&
             (eval.feasible ? eval.raw_dv < incumbent.raw_dv : eval.fitness < incumbent.fitness))) {
            best_id = i;
        }
        seconds += finite(run.seconds);
        lamberts += static_cast<double>(result.lamberts_used);
        details << i << ',' << run.seed << ',' << finite(eval.raw_dv) << ',' << eval.fitness << ','
                << eval.feasible << ',' << result.lamberts_used << ',' << config.genetic.max_lamberts << ','
                << run.seconds << ',' << result.periodic_search_calls << ',' << result.polishing_calls << '\n';

        auto history = open_output(dir / ("convergence_run_" + std::to_string(i) + ".csv"));
        history << "LambertsUsados,BestFitness,BestRawDV,Feasible\n";
        for (const auto& entry : result.history) {
            history << entry.lamberts_used << ',' << finite(entry.best_fitness) << ','
                    << finite(entry.best_raw_dv) << ',' << entry.feasible << '\n';
        }
        history.close();
    }
    details.close();
    write_trajectory(dir, instance, runs[best_id], best_id);

    auto summary = open_output(dir / "summary_stats.csv");
    summary << summary_fields << '\n';
    const auto dv = summarize(feasible_dv);
    const auto fit = *summarize(fitness);
    write_summary(summary, instance, config, runs, feasible_dv.size(), dv, fit, seconds, lamberts);
    summary.close();
    comparison_ << instance.name << ',' << mode << ',';
    write_summary(comparison_, instance, config, runs, feasible_dv.size(), dv, fit, seconds, lamberts);

    // Compara os modos exatamente nos mesmos marcos de chamadas usando carry-forward.
    for (const auto percent : {10u, 25u, 50u, 75u, 100u}) {
        const auto cap = config.genetic.max_lamberts;
        const auto checkpoint = cap / 100 * percent + cap % 100 * percent / 100;
        double sum = 0.0;
        std::size_t observed = 0;
        std::size_t feasible = 0;
        for (const auto& run : runs) {
            const auto& history = run.result.history;
            const auto after = std::upper_bound(history.begin(), history.end(), checkpoint,
                [](auto calls, const auto& entry) { return calls < entry.lamberts_used; });
            if (after != history.begin()) {
                const auto& entry = *std::prev(after);
                sum += entry.best_fitness;
                ++observed;
                feasible += entry.feasible;
            }
        }
        convergence_ << instance.name << ',' << mode << ',' << percent << ',' << checkpoint << ',' << observed << ',';
        if (observed) {
            convergence_ << sum / observed << ',' << 100.0 * feasible / observed;
        } else {
            convergence_ << ',';
        }
        convergence_ << '\n';
    }
    comparison_.flush();
    convergence_.flush();
}

void Exporter::finish() {
    comparison_.close();
    convergence_.close();
}

}  // namespace gtoc_opt::experiment
