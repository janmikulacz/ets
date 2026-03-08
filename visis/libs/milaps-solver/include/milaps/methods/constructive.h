/**
 * File:    constructive.h
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_METHODS_CONSTRUCTIVE_H_
#define MLP_METHODS_CONSTRUCTIVE_H_

#include "milaps/solution.h"
#include "milaps/statistics.h"

namespace milaps::methods {

[[maybe_unused]] void Greedy(Solution &sol, Param &cost, StatsConstructive &stats);

[[maybe_unused]] void SilvaGreedyRand(const double &alpha, Solution &sol, Param &cost, StatsConstructive &stats);

[[maybe_unused]] void SantanaHybridGreedy( // params:
    const double &alpha,
    const std::vector<Node> &pattern_starts,
    const std::vector<Node> &pattern_successors,
    Solution &sol,
    Param &cost,
    StatsConstructive &stats);

}

#endif //MLP_METHODS_CONSTRUCTIVE_H_
