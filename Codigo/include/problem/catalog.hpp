#ifndef GTOC_OPT_PROBLEM_CATALOG_HPP
#define GTOC_OPT_PROBLEM_CATALOG_HPP

#include <filesystem>
#include <string>
#include <vector>

#include "astro/orbit_math.hpp"

namespace gtoc_opt::problem {

struct AsteroidRecord {
    std::string name;
    int id{0};
    double original_epoch_mjd{0.0};
    double catalog_epoch_mjd{0.0};
    double mass_kg{0.0};
    astro::OrbitalElements coe{};  // a em metros, angulos em rad, f = anomalia verdadeira
};

struct AsteroidCatalog {
    double reference_epoch_mjd{0.0};
    int earth_id{-3};
    double earth_epoch_mjd{0.0};
    astro::OrbitalElements earth_coe{};
    std::vector<AsteroidRecord> asteroids;
};

/// Carrega o catalogo GTOC4 (1436 asteroides, pulando linhas '#' e propagando
/// registros fora da epoca padrao 54800.0 MJD para 54800.0 MJD).
AsteroidCatalog load_gtoc4_catalog(const std::filesystem::path& filepath);

/// Carrega o catalogo GTOC11 (83453 asteroides separados por TAB, epoca 59396.0 MJD).
AsteroidCatalog load_gtoc11_catalog(const std::filesystem::path& filepath);

/// Propaga o corpo (Terra ou asteroide 0-based) para a epoca desejada em MJD (SI).
astro::StateRV get_body_state_mjd(
    const AsteroidCatalog& catalog,
    int body_id,
    double epoch_mjd,
    bool& ok) noexcept;

}  // namespace gtoc_opt::problem

#endif  // GTOC_OPT_PROBLEM_CATALOG_HPP
