#include "ga/operators.hpp"

#include <algorithm>
#include <cmath>

#include "ga/repair.hpp"

namespace gtoc_opt::ga {
namespace {

// Seleciona um no-ancora priorizando (em 70% dos casos) regioes com maior dv_node.
std::size_t choose_anchor_gene(const Individual& parent, std::size_t m, std::mt19937_64& rng) {
    const auto& dv_node = parent.evaluation().dv_node;
    std::bernoulli_distribution use_dv_guidance(0.70);
    if (dv_node.size() == m && use_dv_guidance(rng)) {
        double total_weight = 0.0;
        // Mistura 70% Gaussiana (ajuste), 20% Cauchy (saltos) e 10% reset uniforme (diversidade).
    for (std::size_t k = 0; k < m; ++k) {
            const double w = (std::isfinite(dv_node[k]) && dv_node[k] > 0.0) ? (dv_node[k] + 10.0) : 10.0;
            total_weight += w;
        }
        if (total_weight > 0.0 && std::isfinite(total_weight)) {
            std::uniform_real_distribution<double> spin(0.0, total_weight);
            const double target = spin(rng);
            double acc = 0.0;
            // Mistura 70% Gaussiana (ajuste), 20% Cauchy (saltos) e 10% reset uniforme (diversidade).
    for (std::size_t k = 0; k < m; ++k) {
                const double w = (std::isfinite(dv_node[k]) && dv_node[k] > 0.0) ? (dv_node[k] + 10.0) : 10.0;
                acc += w;
                if (acc >= target) {
                    return k;
                }
            }
            return m - 1;
        }
    }
    std::uniform_int_distribution<std::size_t> uniform_idx(0, m - 1);
    return uniform_idx(rng);
}

// Aplica salto amplo (reset uniforme ou perturbacao Cauchy) para transpor barreiras locais.
void wide_jump_gene(std::vector<double>& epochs, std::size_t idx,
                    const problem::MissionInstance& instance, std::mt19937_64& rng) {
    const double lo = instance.lower_mjd[idx];
    const double hi = instance.upper_mjd[idx];
    std::bernoulli_distribution uniform_reset(0.30);
    if (uniform_reset(rng)) {
        std::uniform_real_distribution<double> draw(lo, hi);
        epochs[idx] = draw(rng);
        return;
    }
    const double half_window = 0.5 * (hi - lo);
    std::cauchy_distribution<double> cauchy(0.0, 35.0);
    const double raw = cauchy(rng);
    const double delta = std::isfinite(raw) ? std::clamp(raw, -half_window, half_window) : 0.0;
    epochs[idx] += delta;
}

}  // namespace

bool better_individual(const Individual& lhs, const Individual& rhs) noexcept {
    const auto& a = lhs.evaluation();
    const auto& b = rhs.evaluation();
    if (a.fitness != b.fitness) {
        return a.fitness < b.fitness;
    }
    if (a.raw_dv != b.raw_dv) {
        return a.raw_dv < b.raw_dv;
    }
    return a.feasible && !b.feasible;
}

Individual initialize_individual(const problem::MissionInstance& instance,
                                 bool quasi_linear, std::mt19937_64& rng) {
    std::vector<double> epochs(instance.num_bodies());
    std::normal_distribution<double> noise(0.0, 40.0);
    // Perfil quase-linear cruza o envelope sem usar datas de referencia do problema.
    for (std::size_t k = 0; k < epochs.size(); ++k) {
        if (quasi_linear) {
            const double fraction = static_cast<double>(k) / (epochs.size() - 1);
            epochs[k] = std::lerp(instance.lower_mjd.front(), instance.upper_mjd.back(), fraction)
                        + noise(rng);
        } else {
            std::uniform_real_distribution<double> date(instance.lower_mjd[k], instance.upper_mjd[k]);
            epochs[k] = date(rng);
        }
    }
    repair_chronological(epochs, instance);
    return Individual(std::move(epochs));
}

const Individual& select_tournament(const std::vector<Individual>& population, std::mt19937_64& rng) {
    std::uniform_int_distribution<std::size_t> draw(0, population.size() - 1);
    std::size_t winner = draw(rng);
    for (int i = 1; i < 3; ++i) {
        const std::size_t challenger = draw(rng);
        if (better_individual(population[challenger], population[winner])) {
            winner = challenger;
        }
    }
    return population[winner];
}

Individual make_offspring(const Individual& first, const Individual& second,
                          const problem::MissionInstance& instance, double budget_fraction,
                          std::mt19937_64& rng, double stagnation_ratio) {
    auto epochs = first.epochs_mjd();
    const std::size_t m = epochs.size();
    const auto& other = second.epochs_mjd();
    // Crossover BLX-alpha (P_cross = 0.85, alpha = 0.3) seguido de reparo imediato.
    std::bernoulli_distribution crossover(0.85);
    if (crossover(rng)) {
        // Mistura 70% Gaussiana (ajuste), 20% Cauchy (saltos) e 10% reset uniforme (diversidade).
    for (std::size_t k = 0; k < m; ++k) {
            const auto bounds = std::minmax(epochs[k], other[k]);
            const double extension = 0.3 * (bounds.second - bounds.first);
            std::uniform_real_distribution<double> blend(bounds.first - extension, bounds.second + extension);
            epochs[k] = blend(rng);
        }
        repair_chronological(epochs, instance);
    }

    // Escala adaptativa: decai com o orcamento, mas amplia ate 4x conforme a estagnacao cresce.
    const double stag = std::clamp(stagnation_ratio, 0.0, 1.0);
    const double frac = std::clamp(budget_fraction, 0.0, 1.0);
    const double sigma_base = 40.0 * std::pow(0.5 / 40.0, frac);
    const double sigma = sigma_base * (1.0 + 3.0 * stag);
    const double p_mut = std::min(0.25, (2.0 / static_cast<double>(m)) * (1.0 + 1.5 * stag));

    std::normal_distribution<double> gaussian(0.0, sigma);
    std::cauchy_distribution<double> cauchy(0.0, std::max(sigma, 15.0));
    std::bernoulli_distribution mutate(p_mut);
    std::uniform_real_distribution<double> kind_draw(0.0, 1.0);

    // Mistura 70% Gaussiana (ajuste), 20% Cauchy (saltos) e 10% reset uniforme (diversidade).
    for (std::size_t k = 0; k < m; ++k) {
        if (!mutate(rng)) {
            continue;
        }
        const double lo = instance.lower_mjd[k];
        const double hi = instance.upper_mjd[k];
        const double mode = kind_draw(rng);
        if (mode < 0.70) {
            epochs[k] += gaussian(rng);
        } else if (mode < 0.90) {
            const double half_window = 0.5 * (hi - lo);
            const double raw = cauchy(rng);
            const double delta = std::isfinite(raw) ? std::clamp(raw, -half_window, half_window) : 0.0;
            epochs[k] += delta;
        } else {
            std::uniform_real_distribution<double> uniform_gene(lo, hi);
            epochs[k] = uniform_gene(rng);
        }
    }

    // Mutacao de fuga guiada por dv_node / deslocamento de bloco para vencer barreiras acopladas.
    const double p_escape = 0.15 + 0.25 * stag;
    std::bernoulli_distribution do_escape(p_escape);
    if (m >= 2 && do_escape(rng)) {
        const std::size_t k_star = choose_anchor_gene(first, m, rng);
        std::bernoulli_distribution node_jump_mode(0.50);
        if (node_jump_mode(rng)) {
            wide_jump_gene(epochs, k_star, instance, rng);
            std::bernoulli_distribution also_neighbor(0.50);
            if (also_neighbor(rng)) {
                std::size_t neighbor = k_star;
                if (k_star == 0) {
                    neighbor = 1;
                } else if (k_star + 1 == m) {
                    neighbor = m - 2;
                } else {
                    std::bernoulli_distribution go_left(0.50);
                    neighbor = go_left(rng) ? (k_star - 1) : (k_star + 1);
                }
                wide_jump_gene(epochs, neighbor, instance, rng);
            }
        } else {
            const std::size_t max_len = std::min<std::size_t>(8, m);
            std::uniform_int_distribution<std::size_t> len_draw(2, max_len);
            const std::size_t len = len_draw(rng);
            const std::size_t min_start = (k_star + 1 > len) ? (k_star + 1 - len) : 0;
            const std::size_t max_start = std::min(k_star, m - len);
            std::uniform_int_distribution<std::size_t> start_draw(min_start, max_start);
            const std::size_t start = start_draw(rng);
            const std::size_t end = start + len;

            std::cauchy_distribution<double> block_cauchy(0.0, 45.0);
            const double raw_delta = block_cauchy(rng);
            const double delta = std::isfinite(raw_delta) ? std::clamp(raw_delta, -365.0, 365.0) : 0.0;
            for (std::size_t j = start; j < end; ++j) {
                epochs[j] += delta;
            }
        }
    }

    repair_chronological(epochs, instance);
    return Individual(std::move(epochs));
}

}  // namespace gtoc_opt::ga
