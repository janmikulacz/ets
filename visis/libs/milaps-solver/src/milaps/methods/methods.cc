/**
 * File:    methods.cc
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "milaps/methods/methods.h"

#include <iostream>

// #include "milaps/methods/data_mining.h"
// #include "milaps/methods/frequent_itemset_mining.h"

using namespace milaps;

void methods::Sandbox(const ReferenceHolder &refs) {
    LOGF_INF("=== SANDBOX ===");
    std::vector<std::vector<Node>> fixed_segments = {{0, 1, 2, 3, 4, 5}, {10, 11, 12, 13, 14, 15}};
    std::vector<Node> starts;
    std::vector<Node> successors(refs.solution.n(), kInvalidNode);
    starts.reserve(fixed_segments.size());
    for (const auto &fixed_segment : fixed_segments) {
        starts.push_back(fixed_segment[0]);
        for (int kJ = 0; kJ < fixed_segment.size() - 1; ++kJ) {
            successors[fixed_segment[kJ]] = fixed_segment[kJ + 1];
        }
        successors[fixed_segment[fixed_segment.size() - 1]] = kMarkedNode;
    }
    Param cost;
    SantanaHybridGreedy(0.1,
                        starts,
                        successors,
                        refs.solution,
                        cost,
                        refs.stats.constructive.hybrid_greedy);
    refs.stats.cost_best = cost;
    //auto &sol = refs.solution;
    //for (int kI = 0; kI < sol.n(); ++kI) {
    //  sol.set(kI, kI);
    //}
    //sol.UpdateStructures();
    LOGF_DBG(refs.solution);
    LOGF_INF("=== END OF SANDBOX ===");
}

void methods::MsGvns(const ReferenceHolder &refs) {
    const auto &params = refs.params.ms_gvns;
    auto &stats = refs.stats;
    auto &sol = refs.solution;
    auto &sol_cost = refs.stats.cost_best;
    auto sol_0 = sol.NewUniqueClone();
    auto sol_aux = sol.NewUniqueClone();
    auto &sol_aux_cost = refs.stats.cost_aux;
    auto sol_temp = sol.NewUniqueClone();
    const auto &stop_cond = refs.stop_cond;
    const auto &clock_total = refs.clock_total;
    auto max_iter_outer = (stop_cond.is_set_iter_limit()) ? stop_cond.iter_limit() : params.iter_outer;
    const auto &drawing_fn = refs.drawing_fn;
    int drawer_count = 0;

    // If cost goal or time limit is set, but iter limit is not, then we will run forever until one of the goals is met.
    bool forever = (!stop_cond.is_set_iter_limit()) && (stop_cond.is_set_cost_goal() || stop_cond.is_set_time_limit());

    // If interrupt becomes false, then the method should stop as soon as possible.
    bool interrupt = false;

    // Set the resulting cost to infinity.
    sol_cost = std::numeric_limits<Param>::max();

    // Create sol_0 using greedy heuristics.
    Param sol_0_cost;
    methods::Greedy(*sol_0, sol_0_cost, stats.constructive.greedy);

    if (stats.collect_best_solutions) {
        stats.best_solutions.emplace_back(sol_0_cost, clock_total.TimeInSeconds(), sol_0->sequence());
    }

    // This is the main iteration counter.
    int i = 0;

    // Drawing ...
    if (drawing_fn) {
        DrawingStruct ds;
        ds.id = std::to_string(++drawer_count)
            + "-" + std::to_string(i + 1)
            + "-" + std::to_string(0)
            + "-" + std::to_string(0);
        ds.solutions.push_back({&sol_0->sequence(), sol_0_cost});
        (*drawing_fn)(ds);
    }
    // ... end of drawing.

    // Run until max number of iterations or forever (until interrupt).
    while (i < max_iter_outer || forever) {

        // New restart: let sol_aux be sol_0.
        sol_aux_cost = sol_0_cost;
        sol_aux->Clone(*sol_0);

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // VNS loop:
        int j = 0;
        while (j < params.iter_inner) {

            // Variable neighborhood loop:
            unsigned k = 0;
            while (k < params.p.size()) {

                // sol_temp <- sol_aux
                Param sol_temp_cost = sol_aux_cost;
                sol_temp->Clone(*sol_aux);

                // Drawing ...
                if (drawing_fn) {
                    DrawingStruct ds;
                    ds.id = std::to_string(++drawer_count)
                        + "-" + std::to_string(i + 1)
                        + "-" + std::to_string(j + 1)
                        + "-" + std::to_string(k + 1);
                    if (sol_cost < sol_aux_cost) {
                        ds.solutions.push_back({&sol.sequence(), sol_cost});
                    } else {
                        ds.solutions.push_back({&sol_aux->sequence(), sol_aux_cost});
                    }
                    ds.solutions.push_back({&sol_temp->sequence(), sol_temp_cost});
                    (*drawing_fn)(ds);
                }
                // ... end of drawing.

                // sol_temp <- Perturb(sol_temp)
                Perturb(params.p[k], *sol_temp, sol_temp_cost, stats.perturbation);

                // Drawing ...
                if (drawing_fn) {
                    DrawingStruct ds;
                    ds.id = std::to_string(++drawer_count)
                        + "-" + std::to_string(i + 1)
                        + "-" + std::to_string(j + 1)
                        + "-" + std::to_string(k + 1);
                    if (sol_cost < sol_aux_cost) {
                        ds.solutions.push_back({&sol.sequence(), sol_cost});
                    } else {
                        ds.solutions.push_back({&sol_aux->sequence(), sol_aux_cost});
                    }
                    ds.solutions.push_back({&sol_temp->sequence(), sol_temp_cost});
                    (*drawing_fn)(ds);
                }
                // ... end of drawing.

                // sol_temp <- Vnd(sol_temp)
                Vnd(stop_cond, *sol_temp, sol_temp_cost, interrupt, stats.local_search);

                // Drawing ...
                if (drawing_fn) {
                    DrawingStruct ds;
                    ds.id = std::to_string(++drawer_count)
                        + "-" + std::to_string(i + 1)
                        + "-" + std::to_string(j + 1)
                        + "-" + std::to_string(k + 1);
                    if (sol_cost < sol_aux_cost) {
                        ds.solutions.push_back({&sol.sequence(), sol_cost});
                    } else {
                        ds.solutions.push_back({&sol_aux->sequence(), sol_aux_cost});
                    }
                    ds.solutions.push_back({&sol_temp->sequence(), sol_temp_cost});
                    (*drawing_fn)(ds);
                }
                // ... end of drawing.

                if (stats.collect_best_solutions && sol_temp_cost < stats.best_solutions.back().cost) {
                    stats.best_solutions.emplace_back(sol_temp_cost, clock_total.TimeInSeconds(), sol_temp->sequence());
                }

                // Inner evaluation phase.
                if (sol_temp_cost < sol_aux_cost) {

                    // sol_aux <- sol_temp
                    sol_aux_cost = sol_temp_cost;
                    sol_aux->Clone(*sol_temp);

                    // Null both counters.
                    k = 0;
                    j = 0;

                } else {

                    ++k;

                }

                // Drawing ...
                if (drawing_fn) {
                    DrawingStruct ds;
                    ds.id = std::to_string(++drawer_count)
                        + "-" + std::to_string(i + 1)
                        + "-" + std::to_string(j + 1)
                        + "-" + std::to_string(k + 1);
                    if (sol_cost < sol_aux_cost) {
                        ds.solutions.push_back({&sol.sequence(), sol_cost});
                    } else {
                        ds.solutions.push_back({&sol_aux->sequence(), sol_aux_cost});
                    }
                    (*drawing_fn)(ds);
                }
                // ... end of drawing.

                // Save stats.
                if (stats.collect_history) {
                    stats.cost_best_history.emplace_back(sol_cost);
                    stats.cost_aux_history.emplace_back(sol_aux_cost);
                }

                // Break if interrupt.
                if (interrupt) {
                    break;
                }

            }

            // Break if interrupt.
            if (interrupt) {
                break;
            }

            ++j;

        }

        // Outer evaluation phase.
        if (sol_aux_cost < sol_cost) {

            // sol <- sol_aux
            sol_cost = sol_aux_cost.load();
            sol.Clone(*sol_aux);

        }

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // Break if interrupt.
        if (interrupt) {
            break;
        }

        ++i;
    }

    // Drawing ...
    if (drawing_fn) {
        DrawingStruct ds;
        ds.id = std::to_string(++drawer_count)
            + "-" + std::to_string(i + 1)
            + "-" + std::to_string(0)
            + "-" + std::to_string(0);
        if (sol.sequence().back() == kInvalidNode) {
            ds.solutions.push_back({&sol.sequence(), sol_cost});
        }
        (*drawing_fn)(ds);
    }
    // ... end of drawing.

}

void methods::GilsRvnd(const ReferenceHolder &refs) {
    const auto &params = refs.params.gils_rvnd;
    auto &stats = refs.stats;
    auto &sol = refs.solution;
    auto &sol_cost = refs.stats.cost_best;
    auto sol_0 = sol.NewUniqueClone();
    auto sol_aux = sol.NewUniqueClone();
    auto &sol_aux_cost = refs.stats.cost_aux;
    auto sol_temp = sol.NewUniqueClone();
    const auto &stop_cond = refs.stop_cond;
    auto max_iter_outer = (stop_cond.is_set_iter_limit()) ? stop_cond.iter_limit() : params.iter_outer;

    // If cost goal or time limit is set, but iter limit is not, then we will run forever until one of the goals is met.
    bool forever = (!stop_cond.is_set_iter_limit()) && (stop_cond.is_set_cost_goal() || stop_cond.is_set_time_limit());

    // If interrupt becomes false, then the method should stop as soon as possible.
    bool interrupt = false;

    // Create a dice.
    auto dice = UniformIntDistribution<unsigned>{0, static_cast<unsigned>(params.alpha_domain.size()) - 1};

    // (Line 2) Set the resulting cost to infinity.
    sol_cost = std::numeric_limits<Param>::max();

    // (Line 3) Run until max number of iterations or forever (until interrupt).
    int i = 0; // This is the main iteration counter.
    while (i < max_iter_outer || forever) {

        // (Line 4) Pick random alpha.
        auto alpha = params.alpha_domain[dice(RandGen())];

        // (Line 5) New construction.
        Param sol_temp_cost;
        SilvaGreedyRand(alpha, *sol_temp, sol_temp_cost, stats.constructive.rand_greedy);

        // (Line 6) Aux <- Temp.
        sol_aux->Clone(*sol_temp);
        sol_aux_cost = sol_temp_cost;

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // (Line 7)
        int j = 0;

        // (Line 8)
        while (j < params.iter_inner) {

            // (Line 9) RVND.
            SilvaRvnd(stop_cond, *sol_temp, sol_temp_cost, interrupt, stats.local_search);

            // (Line 10) Evaluation.
            if (sol_temp_cost < sol_aux_cost) {

                // (Line 11) Aux <- Temp
                sol_aux->Clone(*sol_temp);
                sol_aux_cost = sol_temp_cost;

                // (Line 12) Null the inner iteration counter.
                j = 0;
            }

            // Save stats.
            if (stats.collect_history) {
                stats.cost_best_history.emplace_back(sol_cost);
                stats.cost_aux_history.emplace_back(sol_aux_cost);
            }

            // Break if interrupt.
            if (interrupt) {
                break;
            }

            // (Line 14) Temp <- perturb(Aux)
            sol_temp->Clone(*sol_aux);
            sol_temp_cost = sol_aux_cost;
            SilvaRandomDoubleBridge(*sol_temp, sol_temp_cost, stats.perturbation);

            // (Line 15)
            ++j;

        }

        // (Line 17) Outer evaluation.
        if (sol_aux_cost < sol_cost) {

            // (Line 18-19) Sol <- Aux
            sol_cost = sol_aux_cost.load();
            sol.Clone(*sol_aux);
        }

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // Break if interrupt.
        if (interrupt) {
            break;
        }

        ++i;
    }
}

/*
void methods::MdmGilsRvnd(const ReferenceHolder &refs) {
    const auto &params = refs.params.mdm_gils_rvnd;
    auto &stats = refs.stats;
    auto &sol = refs.solution;
    auto &sol_cost = refs.stats.cost_best;
    auto sol_0 = sol.NewUniqueClone();
    auto sol_aux = sol.NewUniqueClone();
    auto &sol_aux_cost = refs.stats.cost_aux;
    auto sol_temp = sol.NewUniqueClone();
    const auto &stop_cond = refs.stop_cond;
    auto max_iter_outer = (stop_cond.is_set_iter_limit()) ? stop_cond.iter_limit() : params.iter_outer;

    // If cost goal or time limit is set, but iter limit is not, then we will run forever until one of the goals is met.
    bool forever = (!stop_cond.is_set_iter_limit()) && (stop_cond.is_set_cost_goal() || stop_cond.is_set_time_limit());

    // If interrupt becomes false, then the method should stop as soon as possible.
    bool interrupt = false;

    // Create a dice.
    auto dice = UniformIntDistribution<unsigned>{0, static_cast<unsigned>(params.alpha_domain.size()) - 1};

    // Set the resulting cost to infinity.
    sol_cost = std::numeric_limits<Param>::max();

    // Create elite set.
    auto elite_set = EliteSet(params.elite_set_size);

    LOGF_DBG("Phase 1");

    // Run until max number of iterations or forever (until interrupt).
    int i = 0; // This is the main iteration counter.
    while (i < max_iter_outer / 2) {

        // Pick random alpha.
        auto alpha = params.alpha_domain[dice(RandGen())];

        // New construction.
        Param sol_temp_cost;
        SilvaGreedyRand(alpha, *sol_temp, sol_temp_cost, stats.constructive.rand_greedy);

        // Aux <- Temp.
        sol_aux->Clone(*sol_temp);
        sol_aux_cost = sol_temp_cost;

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        int j = 0;
        while (j < params.iter_inner) {

            // RVND.
            SilvaRvnd(stop_cond, *sol_temp, sol_temp_cost, interrupt, stats.local_search);

            // Update elite set.
            elite_set.Update(*sol_temp, sol_temp_cost);

            // Evaluation.
            if (sol_temp_cost < sol_aux_cost) {

                // Aux <- Temp.
                sol_aux->Clone(*sol_temp);
                sol_aux_cost = sol_temp_cost;

                // Null the inner iteration counter.
                j = 0;
            }

            // Save stats.
            if (stats.collect_history) {
                stats.cost_best_history.emplace_back(sol_cost);
                stats.cost_aux_history.emplace_back(sol_aux_cost);
            }

            // Break if interrupt.
            if (interrupt) {
                break;
            }

            // Temp <- perturb(Aux)
            sol_temp->Clone(*sol_aux);
            sol_temp_cost = sol_aux_cost;
            SilvaRandomDoubleBridge(*sol_temp, sol_temp_cost, stats.perturbation);

            ++j;

        }

        // Outer evaluation.
        if (sol_aux_cost < sol_cost) {

            // Sol <- Aux
            sol_cost = sol_aux_cost.load();
            sol.Clone(*sol_aux);
        }

        LOGF_DBG("it: " << i + 1 << ", cost: " << sol_aux_cost << ", best: " << sol_cost << ".");

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // Break if interrupt.
        if (interrupt) {
            break;
        }

        ++i;
    }

    // Return if interrupt.
    if (interrupt) {
        return;
    }

    LOGF_DBG("Elite sequences:");
    for (int idx = 0; idx < elite_set.size(); ++idx) {
        LOGF_DBG(" - " << idx << ": cost = " << elite_set.elite_sequences_costs()[idx]);
    }

    bool updated = true;
    std::vector<std::vector<Node>> patterns_starts;
    std::vector<std::vector<Node>> patterns_successors;
    UniformIntDistribution<unsigned> patterns_dice;

    LOGF_DBG("Phase 2");

    // Run until max number of iterations or forever (until interrupt).
    i = 0; // This is the main iteration counter.
    while (i < max_iter_outer / 2 || forever) {

        if (updated) {
            MinePatterns(elite_set, params.sup_min, params.max_p, patterns_starts, patterns_successors);
            patterns_dice = UniformIntDistribution<unsigned>{0, static_cast<unsigned>(patterns_starts.size()) - 1};
            updated = false;
        }

        // Pick random alpha and pattern.
        const auto &alpha = params.alpha_domain[dice(RandGen())];
        const unsigned rand_p_idx = patterns_dice(RandGen());

        // New construction.
        Param sol_temp_cost;
        SantanaHybridGreedy(alpha, patterns_starts[rand_p_idx], patterns_successors[rand_p_idx],
                            *sol_temp, sol_temp_cost, stats.constructive.hybrid_greedy);

        // Aux <- Temp.
        sol_aux->Clone(*sol_temp);
        sol_aux_cost = sol_temp_cost;

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        int j = 0;
        while (j < params.iter_inner) {

            // RVND.
            SilvaRvnd(stop_cond, *sol_temp, sol_temp_cost, interrupt, stats.local_search);

            // Update elite set.
            if (elite_set.Update(*sol_temp, sol_temp_cost)) {
                updated = true;
            }

            // Evaluation.
            if (sol_temp_cost < sol_aux_cost) {

                // Aux <- Temp
                sol_aux->Clone(*sol_temp);
                sol_aux_cost = sol_temp_cost;

                // Null the inner iteration counter.
                j = 0;
            }

            // Save stats.
            if (stats.collect_history) {
                stats.cost_best_history.emplace_back(sol_cost);
                stats.cost_aux_history.emplace_back(sol_aux_cost);
            }

            // Break if interrupt.
            if (interrupt) {
                break;
            }

            // Temp <- perturb(Aux)
            sol_temp->Clone(*sol_aux);
            sol_temp_cost = sol_aux_cost;
            SilvaRandomDoubleBridge(*sol_temp, sol_temp_cost, stats.perturbation);

            ++j;

        }

        // Outer evaluation.
        if (sol_aux_cost < sol_cost) {

            // Sol <- Aux
            sol_cost = sol_aux_cost.load();
            sol.Clone(*sol_aux);
        }

        LOGF_DBG("it: " << i + 1 << ", cost: " << sol_aux_cost << ", best: " << sol_cost << ".");

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // Break if interrupt.
        if (interrupt) {
            break;
        }

        ++i;
    }
}

void methods::MdmTestingMethod(const ReferenceHolder &refs) {
    const auto &params = refs.params.mdm_testing_method;
    auto &stats = refs.stats;
    auto &sol = refs.solution;
    auto &sol_cost = refs.stats.cost_best;
    auto sol_0 = sol.NewUniqueClone();
    auto sol_aux = sol.NewUniqueClone();
    auto &sol_aux_cost = refs.stats.cost_aux;
    auto sol_temp = sol.NewUniqueClone();
    const auto &stop_cond = refs.stop_cond;
    auto max_iter_outer = (stop_cond.is_set_iter_limit()) ? stop_cond.iter_limit() : params.iter_outer;

    // If cost goal or time limit is set, but iter limit is not, then we will run forever until one of the goals is met.
    bool forever = (!stop_cond.is_set_iter_limit()) && (stop_cond.is_set_cost_goal() || stop_cond.is_set_time_limit());

    // If interrupt becomes false, then the method should stop as soon as possible.
    bool interrupt = false;

    // Create a dice.
    auto dice = UniformIntDistribution<unsigned>{0, static_cast<unsigned>(params.alpha_domain.size()) - 1};

    // Set the resulting cost to infinity.
    sol_cost = std::numeric_limits<Param>::max();

    // Create elite set.
    auto elite_set = EliteSet(params.elite_set_size);

    auto max_iter_outer_1 = static_cast<long>(static_cast<double>(max_iter_outer) * params.first_phase_ratio);
    auto max_iter_outer_2 = max_iter_outer - max_iter_outer_1;

    LOGF_DBG("Phase 1");

    // Run until max number of iterations or forever (until interrupt).
    int i = 0; // This is the main iteration counter.
    while (i < max_iter_outer_1) {

        // Pick random alpha.
        auto alpha = params.alpha_domain[dice(RandGen())];

        // New construction.
        Param sol_temp_cost;
        SilvaGreedyRand(alpha, *sol_temp, sol_temp_cost, stats.constructive.rand_greedy);

        // Aux <- Temp.
        sol_aux->Clone(*sol_temp);
        sol_aux_cost = sol_temp_cost;

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        int j = 0;
        while (j < params.iter_inner) {

            // RVND.
            SilvaRvnd(stop_cond, *sol_temp, sol_temp_cost, interrupt, stats.local_search);

            // Update elite set.
            elite_set.Update(*sol_temp, sol_temp_cost);

            // Evaluation.
            if (sol_temp_cost < sol_aux_cost) {

                // Aux <- Temp.
                sol_aux->Clone(*sol_temp);
                sol_aux_cost = sol_temp_cost;

                // Null the inner iteration counter.
                j = 0;
            }

            // Save stats.
            if (stats.collect_history) {
                stats.cost_best_history.emplace_back(sol_cost);
                stats.cost_aux_history.emplace_back(sol_aux_cost);
            }

            // Break if interrupt.
            if (interrupt) {
                break;
            }

            // Temp <- perturb(Aux)
            sol_temp->Clone(*sol_aux);
            sol_temp_cost = sol_aux_cost;
            SilvaRandomDoubleBridge(*sol_temp, sol_temp_cost, stats.perturbation);

            ++j;

        }

        // Outer evaluation.
        if (sol_aux_cost < sol_cost) {

            // Sol <- Aux
            sol_cost = sol_aux_cost.load();
            sol.Clone(*sol_aux);
        }

        LOGF_DBG("it: " << i + 1 << ", cost: " << sol_aux_cost << ", best: " << sol_cost << ".");

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // Break if interrupt.
        if (interrupt) {
            break;
        }

        ++i;
    }

    // Return if interrupt.
    if (interrupt) {
        return;
    }

    LOGF_DBG("Elite sequences:");
    for (int idx = 0; idx < elite_set.size(); ++idx) {
        LOGF_DBG(" - " << idx << ": cost = " << elite_set.elite_sequences_costs()[idx]);
    }

    bool updated = true;
    std::vector<std::vector<Node>> patterns_starts;
    std::vector<std::vector<Node>> patterns_successors;
    UniformIntDistribution<unsigned> patterns_dice;

    LOGF_DBG("Phase 2");

    // Run until max number of iterations or forever (until interrupt).
    i = 0; // This is the main iteration counter.
    while (i < max_iter_outer_2 || forever) {

        if (updated) {
            MinePatterns(elite_set, params.sup_min, params.max_p, patterns_starts, patterns_successors);
            patterns_dice = UniformIntDistribution<unsigned>{0, static_cast<unsigned>(patterns_starts.size()) - 1};
            updated = false;
        }

        // Pick random alpha and pattern.
        const auto &alpha = params.alpha_domain[dice(RandGen())];
        const unsigned rand_p_idx = patterns_dice(RandGen());

        // New construction.
        Param sol_temp_cost;
        SantanaHybridGreedy(alpha, patterns_starts[rand_p_idx], patterns_successors[rand_p_idx],
                            *sol_temp, sol_temp_cost, stats.constructive.hybrid_greedy);

        // Aux <- Temp.
        sol_aux->Clone(*sol_temp);
        sol_aux_cost = sol_temp_cost;

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        int j = 0;
        while (j < params.iter_inner) {

            // RVND.
            SilvaRvnd(stop_cond, *sol_temp, sol_temp_cost, interrupt, stats.local_search);

            // Update elite set.
            if (elite_set.Update(*sol_temp, sol_temp_cost)) {
                updated = true;
            }

            // Evaluation.
            if (sol_temp_cost < sol_aux_cost) {

                // Aux <- Temp
                sol_aux->Clone(*sol_temp);
                sol_aux_cost = sol_temp_cost;

                // Null the inner iteration counter.
                j = 0;
            }

            // Save stats.
            if (stats.collect_history) {
                stats.cost_best_history.emplace_back(sol_cost);
                stats.cost_aux_history.emplace_back(sol_aux_cost);
            }

            // Break if interrupt.
            if (interrupt) {
                break;
            }

            // Temp <- perturb(Aux)
            sol_temp->Clone(*sol_aux);
            sol_temp_cost = sol_aux_cost;
            SilvaRandomDoubleBridge(*sol_temp, sol_temp_cost, stats.perturbation);

            ++j;

        }

        // Outer evaluation.
        if (sol_aux_cost < sol_cost) {

            // Sol <- Aux
            sol_cost = sol_aux_cost.load();
            sol.Clone(*sol_aux);
        }

        LOGF_DBG("it: " << i + 1 << ", cost: " << sol_aux_cost << ", best: " << sol_cost << ".");

        // Save stats.
        if (stats.collect_history) {
            stats.cost_best_history.emplace_back(sol_cost);
            stats.cost_aux_history.emplace_back(sol_aux_cost);
        }

        // Break if interrupt.
        if (interrupt) {
            break;
        }

        ++i;
    }
}
*/
