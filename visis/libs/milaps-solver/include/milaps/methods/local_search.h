/**
 * File:    local_search.h
 *
 * Date:    10.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef MLP_METHODS_LOCAL_SEARCH_H_
#define MLP_METHODS_LOCAL_SEARCH_H_

#include "milaps/solution.h"
#include "milaps/statistics.h"
#include "milaps/stopping_conditions.h"

namespace milaps::methods {

[[maybe_unused]] bool LS2String(Solution &sol, Param &cost, StatsLS &stats, Index x, Index y);

[[maybe_unused]] bool LS2Opt(Solution &sol, Param &cost, StatsLS &stats);

[[maybe_unused]] bool LS1Point(Solution &sol, Param &cost, StatsLS &stats);

[[maybe_unused]] bool LS2Point(Solution &sol, Param &cost, StatsLS &stats);

[[maybe_unused]] inline bool LSOrOpt2(Solution &sol, Param &cost, StatsLS &stats) {
  return LS2String(sol, cost, stats, 0, 2);
}

[[maybe_unused]] inline bool LSOrOpt3(Solution &sol, Param &cost, StatsLS &stats) {
  return LS2String(sol, cost, stats, 0, 3);
}

[[maybe_unused]] inline bool LSOrOpt4(Solution &sol, Param &cost, StatsLS &stats) {
  return LS2String(sol, cost, stats, 0, 4);
}

[[maybe_unused]] void Vnd( // params:
    const StoppingConditions &cond, Solution &sol, Param &cost, bool &interrupt, StatsLSMethods &stats);

[[maybe_unused]] void SilvaRvnd( // params:
    const StoppingConditions &cond, Solution &sol, Param &cost, bool &interrupt, StatsLSMethods &stats);

[[maybe_unused]] void Perturb(int param, Solution &sol, Param &cost, StatsLS &stats);

[[maybe_unused]] void SilvaRandomDoubleBridge(Solution &sol, Param &cost, StatsLS &stats);

}

#endif //MLP_METHODS_LOCAL_SEARCH_H_
