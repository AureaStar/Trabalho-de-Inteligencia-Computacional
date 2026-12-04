#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>

#include "astro/conic_flyby.hpp"
#include "astro/constants.hpp"
#include "astro/kepler.hpp"
#include "astro/lambert.hpp"
#include "problem/catalog.hpp"
#include "problem/mission_instance.hpp"

namespace {

#define CHECK_TRUE(cond, msg)                                                   \
    do {                                                                        \
        if (!(cond)) {                                                          \
            std::cerr << "FAIL [" << __LINE__ << "]: " << (msg) << '\n';        \
            return 1;                                                           \
        }                                                                       \
    } while (false)

}  // namespace

int main() {
    using namespace gtoc_opt;

    // 1. Teste de round-trip Kepleriano (coe_to_rv -> rv_to_coe e propagacao ida/volta)
    {
        astro::OrbitalElements coe0{};
        coe0.a = 1.65 * astro::kAuMeters;
        coe0.e = 0.34;
        coe0.i = 18.5 * astro::kDeg2Rad;
        coe0.omega_big = 123.4 * astro::kDeg2Rad;
        coe0.omega_small = 45.6 * astro::kDeg2Rad;
        coe0.f = 1.23;

        astro::StateRV rv{};
        CHECK_TRUE(astro::coe_to_rv(coe0, astro::kMuSun, rv), "coe_to_rv failed");
        astro::OrbitalElements coe_back{};
        CHECK_TRUE(astro::rv_to_coe(rv, astro::kMuSun, coe_back), "rv_to_coe failed");
        CHECK_TRUE(std::fabs(coe_back.a - coe0.a) / coe0.a < 1.0e-12, "Kepler round-trip a");
        CHECK_TRUE(std::fabs(coe_back.e - coe0.e) < 1.0e-12, "Kepler round-trip e");
        CHECK_TRUE(std::fabs(coe_back.i - coe0.i) < 1.0e-12, "Kepler round-trip i");

        astro::StateRV rv_fwd{};
        astro::OrbitalElements coe_fwd{};
        const double dt_sec = 213.75 * astro::kSecondsPerDay;
        CHECK_TRUE(astro::propagate_coe(coe0, dt_sec, astro::kMuSun, coe_fwd), "propagate_coe fwd");
        CHECK_TRUE(astro::coe_to_rv(coe_fwd, astro::kMuSun, rv_fwd), "coe_to_rv fwd");

        astro::StateRV rv_back{};
        CHECK_TRUE(astro::propagate_coe_to_rv(coe_fwd, -dt_sec, astro::kMuSun, rv_back), "propagate_coe_to_rv back");
        CHECK_TRUE(astro::norm2(astro::sub(rv_back.r, rv.r)) < 1.0e-2, "Kepler fwd/back r");
        CHECK_TRUE(astro::norm2(astro::sub(rv_back.v, rv.v)) < 1.0e-9, "Kepler fwd/back v");
    }

    const std::filesystem::path root(GTOC_WORKSPACE_ROOT);
    const std::filesystem::path gtoc4_path =
        root / "Multi_Flyby_Dynamic_Programming/code/input/GTOC4_data.txt";
    const std::filesystem::path gtoc11_path =
        root / "Multi_Flyby_Dynamic_Programming/code/input/Candidate_Asteroids.txt";

    // 2. Parser GTOC4 e propagacao do asteroide fora da epoca padrao ('2008TC3')
    const problem::AsteroidCatalog gtoc4_cat = problem::load_gtoc4_catalog(gtoc4_path);
    CHECK_TRUE(gtoc4_cat.asteroids.size() == 1436, "GTOC4 deve conter exatamente 1436 asteroides");

    const auto& tc3 = gtoc4_cat.asteroids.at(1407);
    CHECK_TRUE(tc3.name == "'2008TC3'", "Indice 1407 esperado '2008TC3'");
    CHECK_TRUE(std::fabs(tc3.original_epoch_mjd - 54745.918153) < 1.0e-6,
               "Epoca original de '2008TC3' deve ser 54745.918153 MJD");

    // Compara estado propagado a partir do catalogo (ja em 54800.0) com propagacao direta da epoca original
    bool ok = false;
    const astro::StateRV tc3_from_cat = problem::get_body_state_mjd(gtoc4_cat, 1407, 58676.4, ok);
    CHECK_TRUE(ok && astro::is_finite(tc3_from_cat), "Estado de '2008TC3' invalido");

    astro::OrbitalElements tc3_orig_coe{};
    tc3_orig_coe.a = 1.2929046235185100 * astro::kAuMeters;
    tc3_orig_coe.e = 3.0110035325149892e-01;
    tc3_orig_coe.i = 2.4527926293461340e+00 * astro::kDeg2Rad;
    tc3_orig_coe.omega_big = 1.9410727411307312e+02 * astro::kDeg2Rad;
    tc3_orig_coe.omega_small = 2.3415408766465558e+02 * astro::kDeg2Rad;
    bool e_ok = false;
    const double E_tc3 = astro::M_to_E(e_ok, 3.3011536221410017e+02 * astro::kDeg2Rad, tc3_orig_coe.e);
    tc3_orig_coe.f = astro::E_to_f(e_ok, E_tc3, tc3_orig_coe.e);
    CHECK_TRUE(e_ok, "Conversao de anomalia de '2008TC3'");
    astro::StateRV tc3_direct{};
    CHECK_TRUE(astro::propagate_coe_to_rv(
                   tc3_orig_coe,
                   (58676.4 - 54745.918153) * astro::kSecondsPerDay,
                   astro::kMuSun,
                   tc3_direct),
               "Propagacao direta de '2008TC3'");
    const double tc3_pos_err = astro::norm2(astro::sub(tc3_from_cat.r, tc3_direct.r));
    CHECK_TRUE(tc3_pos_err < 1.0e-3, "Consistencia de epoca individual para '2008TC3'");

    // 3. Parser GTOC11 e consistencia com unidades normalizadas
    const problem::AsteroidCatalog gtoc11_cat = problem::load_gtoc11_catalog(gtoc11_path);
    CHECK_TRUE(gtoc11_cat.asteroids.size() == 83453, "GTOC11 deve conter exatamente 83453 asteroides");

    const astro::StateRV earth11 = problem::get_body_state_mjd(gtoc11_cat, astro::kGtoc11EarthId, 95957.0, ok);
    CHECK_TRUE(ok && astro::is_finite(earth11), "Estado da Terra no GTOC11");
    const double earth11_r_au = astro::norm2(earth11.r) / astro::kAuMeters;
    CHECK_TRUE(earth11_r_au > 0.98 && earth11_r_au < 1.02, "Raio heliocentrico da Terra ~ 1 AU");

    // 4. Lambert + LambertBudget (arco inicial GTOC4: Terra -> 1057)
    const auto gtoc4_inst = problem::make_gtoc4_impulsive_instance();
    CHECK_TRUE(gtoc4_inst.num_bodies() == 50, "GTOC4 deve ter 50 corpos");

    const astro::StateRV dep0 = problem::get_body_state_mjd(
        gtoc4_cat, gtoc4_inst.sequence[0], gtoc4_inst.reference_winner_mjd[0], ok);
    CHECK_TRUE(ok, "Estado dep0 GTOC4");
    const astro::StateRV arr1 = problem::get_body_state_mjd(
        gtoc4_cat, gtoc4_inst.sequence[1], gtoc4_inst.reference_winner_mjd[1], ok);
    CHECK_TRUE(ok, "Estado arr1 GTOC4");

    astro::LambertBudget budget(1);
    const double tof0_sec = (gtoc4_inst.reference_winner_mjd[1] - gtoc4_inst.reference_winner_mjd[0]) *
                            astro::kSecondsPerDay;
    const auto arc0 = astro::solve_lambert_arc(dep0, arr1, tof0_sec, astro::kMuSun, &budget);
    CHECK_TRUE(arc0.ok, "Arco 0 GTOC4 deve convergir");
    CHECK_TRUE(arc0.dv_dep_norm <= astro::kGtoc4VinfMax, "V_inf partida GTOC4 <= 4000 m/s");
    CHECK_TRUE(budget.used() == 1 && budget.exhausted(), "LambertBudget deve marcar exatamente 1 uso");

    const auto blocked_arc = astro::solve_lambert_arc(dep0, arr1, tof0_sec, astro::kMuSun, &budget);
    CHECK_TRUE(!blocked_arc.ok && budget.used() == 1, "Orcamento esgotado deve bloquear novas chamadas");

    // 5. Metodo conico conic_flyby_dv (caso interno, caso externo e caso degenerado)
    {
        // Exemplo comentado em Multi_Flyby_Dynamic_Programming/code/src/main.cpp
        const astro::Vec3 last_in{-1018.0583418161496, -1287.8309532006251, 1145.6853084687846};
        const astro::Vec3 next_out{957.93728541547353, 1313.2104821549692, -1166.7200050782531};
        const auto c1 = astro::conic_flyby_dv(last_in, next_out);
        CHECK_TRUE(astro::is_finite(c1.dv_in) && astro::is_finite(c1.dv_out) && std::isfinite(c1.total_dv),
                   "conic_flyby_dv caso principal finito");
        CHECK_TRUE(c1.total_dv <= astro::norm2(last_in) + astro::norm2(next_out) + 1.0e-9,
                   "conic_flyby_dv nao pode piorar que rendezvous");

        // Caso F1 e F2 dentro da esfera (dv = distancia direta entre F1 e F2 -> muito menor que rendezvous)
        const auto c_inside = astro::conic_flyby_dv({500.0, 0.0, 0.0}, {500.0, 0.0, 0.0});
        CHECK_TRUE(std::fabs(c_inside.total_dv - 1000.0) < 1.0e-6, "conic_flyby_dv interior exato");

        // Caso degenerado F1 == F2 dentro da esfera (dv == 0)
        const auto c_deg_zero = astro::conic_flyby_dv({-800.0, 600.0, 0.0}, {800.0, -600.0, 0.0});
        CHECK_TRUE(std::fabs(c_deg_zero.total_dv) < 1.0e-9, "conic_flyby_dv F1==F2 dentro da esfera");

        // Caso degenerado F1 == F2 fora da esfera (||F1|| = 3000 -> excesso = 1000 * 2 = 2000)
        const auto c_deg_out = astro::conic_flyby_dv({-3000.0, 0.0, 0.0}, {3000.0, 0.0, 0.0});
        CHECK_TRUE(std::fabs(c_deg_out.total_dv - 2000.0) < 1.0e-6, "conic_flyby_dv F1==F2 fora da esfera");
    }

    // 6. Validacao das janelas [L_k, U_k], IDs e ToFs para GTOC4 e todas as 10 missoes GTOC11
    auto validate_instance = [](const problem::MissionInstance& inst,
                                const problem::AsteroidCatalog& cat,
                                const std::vector<double>& ref_dates,
                                const char* label) -> bool {
        const std::size_t m = inst.num_bodies();
        if (m < 2 || inst.lower_mjd.size() != m || inst.upper_mjd.size() != m || ref_dates.size() != m) {
            std::cerr << "Dimensao invalida em " << label << '\n';
            return false;
        }
        for (std::size_t k = 0; k < m; ++k) {
            const int body = inst.sequence[k];
            if (body != cat.earth_id && (body < 0 || body >= static_cast<int>(cat.asteroids.size()))) {
                std::cerr << "ID de corpo invalido em " << label << " pos " << k << ": " << body << '\n';
                return false;
            }
            if (!(inst.lower_mjd[k] <= inst.upper_mjd[k])) {
                std::cerr << "Janela invertida em " << label << " pos " << k << '\n';
                return false;
            }
            if (ref_dates[k] < inst.lower_mjd[k] - 1.0e-9 || ref_dates[k] > inst.upper_mjd[k] + 1.0e-9) {
                std::cerr << "Data de referencia fora de [L_k, U_k] em " << label << " pos " << k
                          << ": t=" << ref_dates[k] << " vs [" << inst.lower_mjd[k] << ", "
                          << inst.upper_mjd[k] << "]\n";
                return false;
            }
            if (k + 1 < m) {
                const double tof = ref_dates[k + 1] - ref_dates[k];
                if (tof < inst.tof_min_days || tof > inst.tof_max_days) {
                    std::cerr << "ToF fora dos limites em " << label << " arco " << k << ": " << tof << '\n';
                    return false;
                }
            }
        }
        return true;
    };

    CHECK_TRUE(validate_instance(gtoc4_inst, gtoc4_cat, gtoc4_inst.reference_winner_mjd, "GTOC4_winner"),
               "Validacao janela GTOC4_winner");
    CHECK_TRUE(validate_instance(gtoc4_inst, gtoc4_cat, gtoc4_inst.reference_dp_table_mjd, "GTOC4_Tab2"),
               "Validacao janela GTOC4_Tab2");

    const auto gtoc11_all = problem::make_all_gtoc11_instances();
    CHECK_TRUE(gtoc11_all.size() == 10, "Devem existir 10 missoes GTOC11");
    for (const auto& inst : gtoc11_all) {
        CHECK_TRUE(validate_instance(inst, gtoc11_cat, inst.reference_winner_mjd, inst.name.c_str()),
                   "Validacao janela GTOC11");
    }

    std::cout << "PASS: GTOC4=" << gtoc4_cat.asteroids.size()
              << " asteroids (2008TC3 err=" << tc3_pos_err << " m), "
              << "GTOC11=" << gtoc11_cat.asteroids.size()
              << " asteroids, arc0 dv_dep=" << arc0.dv_dep_norm << " m/s, "
              << "all 11 instances validated.\n";
    return 0;
}
