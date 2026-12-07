#ifndef GTOC_OPT_PROBLEM_MISSION_INSTANCE_HPP
#define GTOC_OPT_PROBLEM_MISSION_INSTANCE_HPP

#include <string>
#include <vector>

namespace gtoc_opt::problem {

/// Tipo de problema de otimizacao suportado pela etapa continua.
enum class ProblemType {
    GTOC4_Impulsive,
    GTOC11
};

/// Definicao completa de uma instancia (sequencia fixa, janelas e referencia BKS).
struct MissionInstance {
    ProblemType type{ProblemType::GTOC4_Impulsive};
    std::string name;
    int mission_index{0};  // 0 para GTOC4; 1..10 para GTOC11

    std::vector<int> sequence;                 // IDs 0-based de asteroides (-3/-2 para Terra)
    std::vector<double> lower_mjd;             // L_k (MJD)
    std::vector<double> upper_mjd;             // U_k (MJD)
    std::vector<double> phase2_max_mjd;        // T_max,k da Fase 2 (GTOC11) ou U_k (GTOC4)
    std::vector<double> reference_winner_mjd;  // T_GTOC4 ou T_GTOC11_multi em MJD
    std::vector<double> reference_dp_table_mjd;// Datas da Tabela 2 do artigo (GTOC4)

    double tof_min_days{1.0};
    double tof_max_days{365.25};
    double max_total_duration_days{3652.5};
    double v_inf_launch_max{4000.0};
    double flyby_vrel_max{2000.0};

    double winner_dv_ms{0.0};
    double bks_dv_ms{0.0};
    double bks_mass_kg{0.0};

    std::size_t num_bodies() const noexcept { return sequence.size(); }
    std::size_t num_arcs() const noexcept { return sequence.empty() ? 0 : sequence.size() - 1; }
};

/// Constroi a instancia GTOC4 Impulsivo (50 corpos, janelas de +-480 dias).
MissionInstance make_gtoc4_impulsive_instance();
/// Constroi uma das 10 missoes do GTOC11 (indice 1..10) com limites em MJD.
MissionInstance make_gtoc11_instance(int mission_1_to_10);
/// Retorna todas as 10 instancias do GTOC11 em ordem de missao.
std::vector<MissionInstance> make_all_gtoc11_instances();

}  // namespace gtoc_opt::problem

#endif  // GTOC_OPT_PROBLEM_MISSION_INSTANCE_HPP
