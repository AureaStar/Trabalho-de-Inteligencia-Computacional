#include "problem/catalog.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "astro/constants.hpp"
#include "astro/kepler.hpp"

namespace gtoc_opt::problem {
namespace {

bool convert_mean_to_true_anomaly(double mean_anomaly_rad, double e, double& out_f) noexcept {
    bool ok = false;
    const double E = astro::M_to_E(ok, mean_anomaly_rad, e);
    if (!ok) {
        return false;
    }
    out_f = astro::E_to_f(ok, E, e);
    return ok;
}

}  // namespace

AsteroidCatalog load_gtoc4_catalog(const std::filesystem::path& filepath) {
    std::ifstream fin(filepath);
    if (!fin.is_open()) {
        throw std::runtime_error("Nao foi possivel abrir catalogo GTOC4: " + filepath.string());
    }

    AsteroidCatalog catalog{};
    catalog.reference_epoch_mjd = astro::kGtoc4CatalogEpochMjd;
    catalog.earth_id = astro::kGtoc4EarthId;
    catalog.earth_epoch_mjd = astro::kGtoc4EarthEpochMjd;
    // Em GTOC4_Problem.h, Earth_coe_GTOC4[5] ja esta armazenado como anomalia verdadeira (rad).
    catalog.earth_coe = astro::OrbitalElements{
        0.999988049532578 * astro::kAuMeters,
        1.671681163160e-2,
        0.8854353079654e-3 * astro::kDeg2Rad,
        175.40647696473 * astro::kDeg2Rad,
        287.61577546182 * astro::kDeg2Rad,
        4.4635844709062136
    };
    catalog.asteroids.reserve(static_cast<std::size_t>(astro::kGtoc4NumAsteroids));

    std::string line;
    int idx = 0;
    while (std::getline(fin, line)) {
        if (line.empty()) {
            continue;
        }
        const std::size_t first_non_ws = line.find_first_not_of(" \t\r\n");
        if (first_non_ws == std::string::npos || line[first_non_ws] == '#') {
            continue;
        }

        std::istringstream iss(line);
        AsteroidRecord rec{};
        double epoch_mjd = 0.0;
        double a_au = 0.0;
        double e = 0.0;
        double inc_deg = 0.0;
        double raan_deg = 0.0;
        double argp_deg = 0.0;
        double mean_anom_deg = 0.0;

        if (!(iss >> rec.name >> epoch_mjd >> a_au >> e >> inc_deg >> raan_deg >> argp_deg >> mean_anom_deg)) {
            throw std::runtime_error("Linha malformada no catalogo GTOC4 no indice " + std::to_string(idx));
        }

        rec.id = idx;
        rec.original_epoch_mjd = epoch_mjd;
        rec.catalog_epoch_mjd = astro::kGtoc4CatalogEpochMjd;
        rec.mass_kg = 0.0;
        rec.coe.a = a_au * astro::kAuMeters;
        rec.coe.e = e;
        rec.coe.i = inc_deg * astro::kDeg2Rad;
        rec.coe.omega_big = raan_deg * astro::kDeg2Rad;
        rec.coe.omega_small = argp_deg * astro::kDeg2Rad;

        if (!convert_mean_to_true_anomaly(mean_anom_deg * astro::kDeg2Rad, e, rec.coe.f)) {
            throw std::runtime_error("Falha ao converter anomalia media para verdadeira em GTOC4 indice " +
                                     std::to_string(idx));
        }

        // Respeita a epoca individual da linha (ex.: '2008TC3' em 54745.918153 MJD),
        // propagando para a epoca de referencia 54800.0 MJD.
        if (std::fabs(epoch_mjd - astro::kGtoc4CatalogEpochMjd) > 1.0e-5) {
            const double dt_sec = (astro::kGtoc4CatalogEpochMjd - epoch_mjd) * astro::kSecondsPerDay;
            astro::OrbitalElements propagated{};
            if (!astro::propagate_coe(rec.coe, dt_sec, astro::kMuSun, propagated)) {
                throw std::runtime_error("Falha ao propagar epoca individual em GTOC4 indice " +
                                         std::to_string(idx));
            }
            rec.coe = propagated;
        }

        catalog.asteroids.push_back(rec);
        ++idx;
    }

    if (static_cast<int>(catalog.asteroids.size()) != astro::kGtoc4NumAsteroids) {
        throw std::runtime_error("Contagem inesperada no catalogo GTOC4: esperado 1436, lido " +
                                 std::to_string(catalog.asteroids.size()));
    }
    return catalog;
}

AsteroidCatalog load_gtoc11_catalog(const std::filesystem::path& filepath) {
    std::ifstream fin(filepath);
    if (!fin.is_open()) {
        throw std::runtime_error("Nao foi possivel abrir catalogo GTOC11: " + filepath.string());
    }

    AsteroidCatalog catalog{};
    catalog.reference_epoch_mjd = astro::kGtoc11CatalogEpochMjd;
    catalog.earth_id = astro::kGtoc11EarthId;
    catalog.earth_epoch_mjd = astro::kGtoc11CatalogEpochMjd;

    double earth_f = 0.0;
    const double earth_e = 1.693309475505424e-2;
    if (!convert_mean_to_true_anomaly(175.7352290983351 * astro::kDeg2Rad, earth_e, earth_f)) {
        throw std::runtime_error("Falha ao converter anomalia da Terra no GTOC11");
    }
    catalog.earth_coe = astro::OrbitalElements{
        9.998012770769207e-1 * astro::kAuMeters,
        earth_e,
        3.049485258137714e-3 * astro::kDeg2Rad,
        1.662869706216879e2 * astro::kDeg2Rad,
        2.978214889887391e2 * astro::kDeg2Rad,
        earth_f
    };

    catalog.asteroids.reserve(static_cast<std::size_t>(astro::kGtoc11NumAsteroids));

    std::string line;
    int idx = 0;
    while (std::getline(fin, line)) {
        if (line.empty()) {
            continue;
        }
        std::istringstream iss(line);
        double file_id = 0.0;
        double epoch_mjd = 0.0;
        double a_au = 0.0;
        double e = 0.0;
        double inc_deg = 0.0;
        double raan_deg = 0.0;
        double argp_deg = 0.0;
        double mean_anom_deg = 0.0;
        double mass_kg = 0.0;

        if (!(iss >> file_id >> epoch_mjd >> a_au >> e >> inc_deg >> raan_deg >> argp_deg >> mean_anom_deg >>
              mass_kg)) {
            throw std::runtime_error("Linha malformada no catalogo GTOC11 no indice " + std::to_string(idx));
        }

        AsteroidRecord rec{};
        rec.name = std::to_string(idx);
        rec.id = idx;
        rec.original_epoch_mjd = epoch_mjd;
        rec.catalog_epoch_mjd = astro::kGtoc11CatalogEpochMjd;
        rec.mass_kg = mass_kg;
        rec.coe.a = a_au * astro::kAuMeters;
        rec.coe.e = e;
        rec.coe.i = inc_deg * astro::kDeg2Rad;
        rec.coe.omega_big = raan_deg * astro::kDeg2Rad;
        rec.coe.omega_small = argp_deg * astro::kDeg2Rad;

        if (!convert_mean_to_true_anomaly(mean_anom_deg * astro::kDeg2Rad, e, rec.coe.f)) {
            throw std::runtime_error("Falha ao converter anomalia media em GTOC11 indice " +
                                     std::to_string(idx));
        }

        if (std::fabs(epoch_mjd - astro::kGtoc11CatalogEpochMjd) > 1.0e-5) {
            const double dt_sec = (astro::kGtoc11CatalogEpochMjd - epoch_mjd) * astro::kSecondsPerDay;
            astro::OrbitalElements propagated{};
            if (!astro::propagate_coe(rec.coe, dt_sec, astro::kMuSun, propagated)) {
                throw std::runtime_error("Falha ao propagar epoca individual em GTOC11 indice " +
                                         std::to_string(idx));
            }
            rec.coe = propagated;
        }

        catalog.asteroids.push_back(rec);
        ++idx;
    }

    if (static_cast<int>(catalog.asteroids.size()) != astro::kGtoc11NumAsteroids) {
        throw std::runtime_error("Contagem inesperada no catalogo GTOC11: esperado 83453, lido " +
                                 std::to_string(catalog.asteroids.size()));
    }
    return catalog;
}

astro::StateRV get_body_state_mjd(
    const AsteroidCatalog& catalog,
    int body_id,
    double epoch_mjd,
    bool& ok) noexcept {
    astro::StateRV rv{};
    if (!std::isfinite(epoch_mjd)) {
        ok = false;
        return rv;
    }

    if (body_id == catalog.earth_id) {
        const double dt_sec = (epoch_mjd - catalog.earth_epoch_mjd) * astro::kSecondsPerDay;
        ok = astro::propagate_coe_to_rv(catalog.earth_coe, dt_sec, astro::kMuSun, rv);
        return rv;
    }

    if (body_id < 0 || body_id >= static_cast<int>(catalog.asteroids.size())) {
        ok = false;
        return rv;
    }

    const AsteroidRecord& ast = catalog.asteroids[static_cast<std::size_t>(body_id)];
    const double dt_sec = (epoch_mjd - ast.catalog_epoch_mjd) * astro::kSecondsPerDay;
    ok = astro::propagate_coe_to_rv(ast.coe, dt_sec, astro::kMuSun, rv);
    return rv;
}

}  // namespace gtoc_opt::problem
