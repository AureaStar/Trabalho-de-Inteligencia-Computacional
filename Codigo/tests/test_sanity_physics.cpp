#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "astro/constants.hpp"
#include "astro/lambert.hpp"
#include "problem/catalog.hpp"
#include "problem/evaluator.hpp"
#include "problem/mission_instance.hpp"

namespace {

#define CHECK_TRUE(cond, msg)                                                   \
    do {                                                                        \
        if (!(cond)) {                                                          \
            std::cerr << "FAIL [" << __LINE__ << "]: " << (msg) << '\n';        \
            return 1;                                                           \
        }                                                                       \
    } while (false)

struct DpResultBlock {
    double header_total_dv{0.0};
    std::vector<int> sequence;
    std::vector<double> epoch_seconds;
};

std::vector<DpResultBlock> parse_dp_result_file(const std::filesystem::path& filepath) {
    std::ifstream fin(filepath);
    std::vector<DpResultBlock> blocks;
    if (!fin.is_open()) {
        return blocks;
    }

    std::string line;
    DpResultBlock current{};
    bool in_block = false;

    while (std::getline(fin, line)) {
        if (line.rfind("Total DV:", 0) == 0) {
            if (in_block && !current.sequence.empty()) {
                blocks.push_back(current);
            }
            current = DpResultBlock{};
            in_block = true;
            std::istringstream iss(line.substr(9));
            iss >> current.header_total_dv;
            continue;
        }
        if (!in_block) {
            continue;
        }
        if (line.find("Stage") != std::string::npos) {
            continue;
        }
        std::istringstream iss(line);
        int stage = 0;
        double epoch_s = 0.0;
        double x = 0.0, y = 0.0, z = 0.0, vx = 0.0, vy = 0.0, vz = 0.0, dv = 0.0, tot_dv = 0.0;
        if (!(iss >> stage >> epoch_s >> x >> y >> z >> vx >> vy >> vz >> dv >> tot_dv)) {
            continue;
        }
        double col10 = 0.0;
        double col11 = 0.0;
        int id = 0;
        if (iss >> col10) {
            if (iss >> col11) {
                id = static_cast<int>(std::llround(col11));
            } else {
                id = static_cast<int>(std::llround(col10));
            }
        }
        current.sequence.push_back(id);
        current.epoch_seconds.push_back(epoch_s);
    }

    if (in_block && !current.sequence.empty()) {
        blocks.push_back(current);
    }
    return blocks;
}

}  // namespace

int main() {
    using namespace gtoc_opt;

    const std::filesystem::path root(GTOC_WORKSPACE_ROOT);
    const auto gtoc4_cat = problem::load_gtoc4_catalog(
        root / "Multi_Flyby_Dynamic_Programming/code/input/GTOC4_data.txt");
    const auto gtoc11_cat = problem::load_gtoc11_catalog(
        root / "Multi_Flyby_Dynamic_Programming/code/input/Candidate_Asteroids.txt");

    const auto gtoc4_inst = problem::make_gtoc4_impulsive_instance();
    const problem::Evaluator eval_gtoc4(gtoc4_cat, gtoc4_inst);

    std::cout << std::fixed << std::setprecision(3);

    // 1. Conjunto 1: GTOC4 Campeao (T_GTOC4) -> esperado 26167.447 m/s e 616.325 kg
    {
        astro::LambertBudget budget;
        const auto res = eval_gtoc4.evaluate_full(gtoc4_inst.reference_winner_mjd, &budget);
        std::cout << "[GTOC4 Winner] DV=" << res.raw_dv
                  << " m/s, Mass=" << res.final_mass_kg
                  << " kg, V_inf=" << res.v_inf_launch
                  << " m/s, Dur=" << res.total_duration_days
                  << " d, Lamberts=" << budget.used()
                  << ", Feasible=" << (res.feasible ? "true" : "false") << '\n';

        CHECK_TRUE(budget.used() == 49, "GTOC4 deve consumir exatamente 49 chamadas Lambert");
        CHECK_TRUE(res.feasible, "GTOC4 Winner deve ser viavel");
        CHECK_TRUE(res.failed_arcs == 0, "GTOC4 Winner sem falhas de Lambert");
        CHECK_TRUE(res.v_inf_launch <= astro::kGtoc4VinfMax, "GTOC4 Winner V_inf <= 4000 m/s");
        CHECK_TRUE(std::fabs(res.raw_dv - 26167.447) < 0.05, "GTOC4 Winner DV esperado ~26167.447 m/s");
        CHECK_TRUE(std::fabs(res.final_mass_kg - 616.325) < 0.01, "GTOC4 Winner massa esperada ~616.325 kg");
    }

    // 2. Conjunto 2: GTOC4 BKS Tabela 2 (arredondada a 0.1 dia) + polimento fino em +-0.05 dia
    {
        astro::LambertBudget budget;
        const auto res_tab2 = eval_gtoc4.evaluate_full(gtoc4_inst.reference_dp_table_mjd, &budget);
        std::cout << "[GTOC4 Tab2 0.1d] DV=" << res_tab2.raw_dv
                  << " m/s, Mass=" << res_tab2.final_mass_kg
                  << " kg, V_inf=" << res_tab2.v_inf_launch
                  << " m/s, Dur=" << res_tab2.total_duration_days
                  << " d, Feasible=" << (res_tab2.feasible ? "true" : "false") << '\n';

        CHECK_TRUE(res_tab2.feasible, "GTOC4 Tabela 2 deve ser viavel");
        CHECK_TRUE(res_tab2.failed_arcs == 0, "GTOC4 Tabela 2 sem falhas");
        CHECK_TRUE(std::fabs(res_tab2.raw_dv - gtoc4_inst.bks_dv_ms) < 50.0,
                   "GTOC4 Tabela 2 arredondada a 0.1d deve estar proxima da BKS");

        // Ajuste fino deterministico dentro da caixa de arredondamento [-0.05, +0.05] dia
        std::vector<double> t_fine = gtoc4_inst.reference_dp_table_mjd;
        const std::vector<double> base_t = gtoc4_inst.reference_dp_table_mjd;
        auto best_res = res_tab2;
        const std::array<double, 4> steps = {0.04, 0.01, 0.002, 0.0005};
        for (double step : steps) {
            for (int sweep = 0; sweep < 15; ++sweep) {
                bool improved = false;
                for (std::size_t k = 0; k < t_fine.size(); ++k) {
                    const double orig = t_fine[k];
                    const double lo_box = std::max(gtoc4_inst.lower_mjd[k], base_t[k] - 0.05);
                    const double hi_box = std::min(gtoc4_inst.upper_mjd[k], base_t[k] + 0.05);
                    const double lo = (k == 0) ? lo_box : std::max(lo_box, t_fine[k - 1] + gtoc4_inst.tof_min_days);
                    const double hi = (k + 1 == t_fine.size()) ? hi_box : std::min(hi_box, t_fine[k + 1] - gtoc4_inst.tof_min_days);

                    double best_tk = orig;
                    for (int dir : {-1, 1}) {
                        const double cand = std::clamp(orig + static_cast<double>(dir) * step, lo, hi);
                        if (std::fabs(cand - orig) < 1.0e-12) {
                            continue;
                        }
                        t_fine[k] = cand;
                        const auto cand_res = eval_gtoc4.evaluate_full(t_fine, &budget);
                        if (cand_res.feasible && cand_res.fitness < best_res.fitness) {
                            best_res = cand_res;
                            best_tk = cand;
                            improved = true;
                        }
                    }
                    t_fine[k] = best_tk;
                }
                if (!improved) {
                    break;
                }
            }
        }
        std::cout << "[GTOC4 Tab2 +/-0.05d] DV=" << best_res.raw_dv
                  << " m/s, Mass=" << best_res.final_mass_kg
                  << " kg, Feasible=" << (best_res.feasible ? "true" : "false") << '\n';

        CHECK_TRUE(best_res.feasible, "GTOC4 Tab2 ajustada deve ser viavel");
        CHECK_TRUE(best_res.raw_dv <= 25210.5, "GTOC4 Tab2 ajustada deve atingir <= 25210.5 m/s");
        CHECK_TRUE(best_res.final_mass_kg >= 636.69, "GTOC4 Tab2 ajustada deve atingir >= 636.69 kg");
    }

    // 3a. Conjunto 3a: GTOC11 T_GTOC11_multi vs. referencia exata de DP_result.txt (blocos 1-10)
    const std::array<double, 10> kExpectedTMultiDv = {
        14261.473, 17147.721, 16764.969, 18381.558, 16659.698,
        19728.864, 17376.584, 16335.086, 15061.754, 16142.227
    };
    const auto gtoc11_all = problem::make_all_gtoc11_instances();
    for (std::size_t m = 0; m < gtoc11_all.size(); ++m) {
        const auto& inst = gtoc11_all[m];
        const problem::Evaluator eval11(gtoc11_cat, inst);
        astro::LambertBudget budget;
        const auto res = eval11.evaluate_full(inst.reference_winner_mjd, &budget);
        const double diff = std::fabs(res.raw_dv - kExpectedTMultiDv[m]);
        std::cout << "[" << inst.name << " T_multi] DV=" << res.raw_dv
                  << " m/s (ref=" << kExpectedTMultiDv[m]
                  << ", diff=" << diff
                  << ", Tab3_Winner=" << inst.winner_dv_ms
                  << ", Tab3_BKS=" << inst.bks_dv_ms
                  << "), Lamberts=" << budget.used()
                  << ", Feasible=" << (res.feasible ? "true" : "false") << '\n';

        CHECK_TRUE(budget.used() == inst.num_arcs(), "GTOC11 deve consumir exatamente M-1 Lamberts");
        CHECK_TRUE(res.feasible, "GTOC11 T_multi deve ser viavel");
        CHECK_TRUE(res.failed_arcs == 0, "GTOC11 T_multi sem falhas");
        CHECK_TRUE(diff < 0.05, "GTOC11 T_multi deve reproduzir DP_result.txt com erro < 0.05 m/s");
    }

    // 3b. Conjunto 3b: Todos os blocos impulsivos de DP_result.txt
    const auto dp_blocks = parse_dp_result_file(
        root / "Multi_Flyby_Dynamic_Programming/code/bin/DP_result.txt");
    CHECK_TRUE(!dp_blocks.empty(), "DP_result.txt nao pode estar vazio");

    bool gtoc4_dp_verified = false;
    std::array<bool, 10> gtoc11_dp_verified{};
    gtoc11_dp_verified.fill(false);

    for (std::size_t b = 0; b < dp_blocks.size(); ++b) {
        const auto& blk = dp_blocks[b];
        if (blk.sequence == gtoc4_inst.sequence) {
            std::vector<double> t_mjd(blk.epoch_seconds.size());
            for (std::size_t k = 0; k < t_mjd.size(); ++k) {
                t_mjd[k] = astro::kGtoc4InitialMjd + blk.epoch_seconds[k] / astro::kSecondsPerDay;
            }
            const auto res = eval_gtoc4.evaluate_full(t_mjd);
            const double diff = std::fabs(res.raw_dv - blk.header_total_dv);
            CHECK_TRUE(res.feasible, "Bloco GTOC4 em DP_result.txt deve ser viavel");
            CHECK_TRUE(diff < 0.1, "Bloco GTOC4 em DP_result.txt deve bater com header Total DV");
            gtoc4_dp_verified = true;
            continue;
        }

        for (std::size_t m = 0; m < gtoc11_all.size(); ++m) {
            if (blk.sequence == gtoc11_all[m].sequence) {
                std::vector<double> t_mjd(blk.epoch_seconds.size());
                for (std::size_t k = 0; k < t_mjd.size(); ++k) {
                    t_mjd[k] = astro::kGtoc11InitMjd + blk.epoch_seconds[k] / astro::kSecondsPerDay;
                }
                const problem::Evaluator eval11(gtoc11_cat, gtoc11_all[m]);
                const auto res = eval11.evaluate_full(t_mjd);
                const double diff = std::fabs(res.raw_dv - blk.header_total_dv);
                std::cout << "[DP_result block " << b << " -> " << gtoc11_all[m].name
                          << "] DV=" << res.raw_dv
                          << " m/s (header=" << blk.header_total_dv
                          << ", diff=" << diff << ")\n";
                CHECK_TRUE(res.feasible, "Bloco GTOC11 em DP_result.txt deve ser viavel");
                CHECK_TRUE(diff < 0.1, "Bloco GTOC11 em DP_result.txt deve bater com header Total DV");
                gtoc11_dp_verified[m] = true;
                break;
            }
        }
    }

    CHECK_TRUE(gtoc4_dp_verified, "Nenhum bloco GTOC4 verificado em DP_result.txt");
    for (std::size_t m = 0; m < 10; ++m) {
        CHECK_TRUE(gtoc11_dp_verified[m], "Missao GTOC11 ausente na verificacao de DP_result.txt");
    }

    std::cout << "PASS: Gate da Fase 2 (test_sanity_physics) aprovado 100%.\n";
    return 0;
}
