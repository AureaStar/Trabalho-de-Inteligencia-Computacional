#include "problem/evaluator.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "astro/conic_flyby.hpp"
#include "astro/constants.hpp"

namespace gtoc_opt::problem {

Evaluator::Evaluator(
    const AsteroidCatalog& catalog,
    const MissionInstance& instance,
    PenaltyWeights weights) noexcept
    : catalog_(catalog), instance_(instance), weights_(weights) {}

double Evaluator::compute_node_dv(
    std::size_t k,
    const std::vector<astro::StateRV>& body_states,
    const std::vector<ArcEvaluation>& arcs,
    double* out_v_inf_launch) const noexcept {
    const std::size_t m = instance_.num_bodies();
    if (m < 2 || k >= m) {
        return 0.0;
    }

    if (k == 0) {
        if (!arcs[0].ok) {
            if (out_v_inf_launch != nullptr) {
                *out_v_inf_launch = 0.0;
            }
            return 0.0;
        }
        const double v_inf = astro::norm2(astro::sub(arcs[0].v_dep, body_states[0].v));
        if (out_v_inf_launch != nullptr) {
            *out_v_inf_launch = v_inf;
        }
        return std::max(0.0, v_inf - instance_.v_inf_launch_max);
    }

    if (k == m - 1) {
        if (!arcs[m - 2].ok) {
            return 0.0;
        }
        const double v_rel = astro::norm2(astro::sub(body_states[m - 1].v, arcs[m - 2].v_arr));
        if (instance_.type == ProblemType::GTOC4_Impulsive) {
            return v_rel;
        }
        return std::max(0.0, v_rel - instance_.flyby_vrel_max);
    }

    // No intermediario (0 < k < m - 1)
    if (!arcs[k - 1].ok || !arcs[k].ok) {
        return 0.0;
    }
    if (instance_.type == ProblemType::GTOC4_Impulsive) {
        return astro::norm2(astro::sub(arcs[k].v_dep, arcs[k - 1].v_arr));
    }

    // GTOC11: metodo conico limitando velocidade relativa de sobrevoo a 2000 m/s
    const astro::Vec3 last_dv_end = astro::sub(body_states[k].v, arcs[k - 1].v_arr);
    const astro::Vec3 next_dv_start = astro::sub(arcs[k].v_dep, body_states[k].v);
    return astro::conic_flyby_dv(last_dv_end, next_dv_start, astro::kGtoc11ConicRadius).total_dv;
}

void Evaluator::finalize_metrics(
    const std::vector<double>& epochs_mjd,
    EvaluationResult& out) const noexcept {
    const std::size_t m = instance_.num_bodies();
    const std::size_t n_arcs = instance_.num_arcs();

    double sum_dv = 0.0;
    for (std::size_t k = 0; k < m; ++k) {
        sum_dv += out.dv_node[k];
    }
    out.raw_dv = sum_dv;

    if (instance_.type == ProblemType::GTOC4_Impulsive) {
        out.final_mass_kg =
            astro::kGtoc4M0 * std::exp(-out.raw_dv / (astro::kG0 * astro::kGtoc4Isp));
    } else {
        out.final_mass_kg = 0.0;
    }

    out.total_duration_days = (m >= 2) ? (epochs_mjd[m - 1] - epochs_mjd[0]) : 0.0;

    int fail_cnt = 0;
    double viol_tof = 0.0;
    for (std::size_t a = 0; a < n_arcs; ++a) {
        const double tof = epochs_mjd[a + 1] - epochs_mjd[a];
        if (!out.arcs[a].ok) {
            ++fail_cnt;
        }
        if (tof < instance_.tof_min_days) {
            viol_tof += (instance_.tof_min_days - tof);
        } else if (tof > instance_.tof_max_days) {
            viol_tof += (tof - instance_.tof_max_days);
        }
    }

    double viol_win = 0.0;
    for (std::size_t k = 0; k < m; ++k) {
        if (epochs_mjd[k] < instance_.lower_mjd[k]) {
            viol_win += (instance_.lower_mjd[k] - epochs_mjd[k]);
        } else if (epochs_mjd[k] > instance_.upper_mjd[k]) {
            viol_win += (epochs_mjd[k] - instance_.upper_mjd[k]);
        }
    }

    out.failed_arcs = fail_cnt;
    out.violation_tof = viol_tof;
    out.violation_window = viol_win;
    out.violation_duration = std::max(0.0, out.total_duration_days - instance_.max_total_duration_days);

    if (instance_.type == ProblemType::GTOC4_Impulsive) {
        out.violation_launch =
            out.arcs[0].ok ? std::max(0.0, out.v_inf_launch - instance_.v_inf_launch_max) : 0.0;
        out.violation_mass = std::max(0.0, astro::kGtoc4MMin - out.final_mass_kg);
    } else {
        out.violation_launch =
            (weights_.strict_launch_vinf && out.arcs[0].ok)
                ? std::max(0.0, out.v_inf_launch - instance_.v_inf_launch_max)
                : 0.0;
        out.violation_mass = 0.0;
    }

    out.penalty = weights_.w_launch * out.violation_launch +
                  weights_.w_duration * out.violation_duration +
                  weights_.w_mass * out.violation_mass +
                  weights_.w_tof * out.violation_tof +
                  weights_.w_window * out.violation_window +
                  weights_.w_lambert_fail * static_cast<double>(out.failed_arcs);

    out.fitness = out.raw_dv + out.penalty;
    out.feasible = (!out.budget_exhausted &&
                    out.failed_arcs == 0 &&
                    out.violation_launch == 0.0 &&
                    out.violation_duration == 0.0 &&
                    out.violation_mass == 0.0 &&
                    out.violation_tof == 0.0 &&
                    out.violation_window == 0.0);
}

void Evaluator::evaluate_full(
    const std::vector<double>& epochs_mjd,
    EvaluationResult& out,
    astro::LambertBudget* budget) const {
    const std::size_t m = instance_.num_bodies();
    const std::size_t n_arcs = instance_.num_arcs();
    if (epochs_mjd.size() != m) {
        throw std::invalid_argument("Evaluator::evaluate_full: dimensao de epochs_mjd incompativel");
    }

    out.body_states.resize(m);
    out.arcs.resize(n_arcs);
    out.dv_node.resize(m);
    out.v_inf_launch = 0.0;
    out.budget_exhausted = false;

    std::vector<bool> body_ok(m, false);
    for (std::size_t k = 0; k < m; ++k) {
        bool ok = false;
        out.body_states[k] = get_body_state_mjd(catalog_, instance_.sequence[k], epochs_mjd[k], ok);
        body_ok[k] = ok;
    }

    for (std::size_t a = 0; a < n_arcs; ++a) {
        ArcEvaluation& arc = out.arcs[a];
        arc = ArcEvaluation{};
        arc.tof_days = epochs_mjd[a + 1] - epochs_mjd[a];
        if (!body_ok[a] || !body_ok[a + 1]) {
            continue;
        }
        if (budget != nullptr && budget->exhausted()) {
            out.budget_exhausted = true;
            continue;
        }
        const double tof_sec = arc.tof_days * astro::kSecondsPerDay;
        const astro::LambertArcResult res = astro::solve_lambert_arc(
            out.body_states[a], out.body_states[a + 1], tof_sec, astro::kMuSun, budget);
        arc.v_dep = res.v_dep;
        arc.v_arr = res.v_arr;
        arc.revs = res.revs;
        arc.branch = res.branch;
        arc.ok = res.ok;
    }

    for (std::size_t k = 0; k < m; ++k) {
        out.dv_node[k] = compute_node_dv(
            k, out.body_states, out.arcs, (k == 0) ? &out.v_inf_launch : nullptr);
    }

    finalize_metrics(epochs_mjd, out);
}

EvaluationResult Evaluator::evaluate_full(
    const std::vector<double>& epochs_mjd,
    astro::LambertBudget* budget) const {
    EvaluationResult res{};
    evaluate_full(epochs_mjd, res, budget);
    return res;
}

}  // namespace gtoc_opt::problem
