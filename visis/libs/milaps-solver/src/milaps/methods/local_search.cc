/**
 * File:    local_search.cc
 *
 * Date:    10.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "milaps/methods/local_search.h"

#include <array>

using namespace milaps;

using FunptrLSImproving = bool (*)(Solution &, Param &, StatsLS &);

bool methods::LS2String(Solution &sol, Param &cost, StatsLS &stats, Index x, Index y) {
  auto imp_best = Param(0);
  Index candid_i, candid_j;
  for (Index i = 0; i < static_cast<Param>(sol.n()) - x; ++i) {
    for (Index j = (x == y) ? i + x : 0; j < static_cast<Param>(sol.n()) - y; ++j) {
      if (j - i >= x || i - j >= y) {
        auto imp_curr = sol.Op2StringImpPos(i, j, x, y);
        if (imp_curr < imp_best) {
          imp_best = imp_curr;
          candid_i = i;
          candid_j = j;
        }
      }
    }
  }
  if (imp_best < Param(0)) {
    sol.Op2StringMovePos(candid_i, candid_j, x, y);
    cost += imp_best;
    ++stats.counter;
    stats.imp_accum += imp_best;
    return true;
  } else {
    return false;
  }
}

bool methods::LS2Opt(Solution &sol, Param &cost, StatsLS &stats) {
  auto imp_best = Param(0);
  Index candid_i, candid_j;
  for (Index i = 1; i < sol.n() - 1; ++i) {
    for (Index j = i + 1; j < sol.n(); ++j) {
      auto imp_curr = sol.Op2OptImpPos(i, j);
      if (imp_curr < imp_best) {
        imp_best = imp_curr;
        candid_i = i;
        candid_j = j;
      }
    }
  }
  if (imp_best < Param(0)) {
    sol.Op2OptMovePos(candid_i, candid_j);
    cost += imp_best;
    ++stats.counter;
    stats.imp_accum += imp_best;
    return true;
  } else {
    return false;
  }
}

bool methods::LS1Point(Solution &sol, Param &cost, StatsLS &stats) {
  auto imp_best = Param(0);
  Index candid_i, candid_j;
  for (Index i = 0; i < sol.n(); ++i) {
    for (Index j = 0; j < sol.n() - 1; ++j) {
      if (i < j || j + 1 < i) {
        auto imp_curr = sol.Op1PointImpPos(i, j);
        if (imp_curr < imp_best) {
          imp_best = imp_curr;
          candid_i = i;
          candid_j = j;
        }
      }
    }
  }
  if (imp_best < Param(0)) {
    sol.Op1PointMovePos(candid_i, candid_j);
    cost += imp_best;
    ++stats.counter;
    stats.imp_accum += imp_best;
    return true;
  } else {
    return false;
  }
}

bool methods::LS2Point(Solution &sol, Param &cost, StatsLS &stats) {
  auto imp_best = Param(0);
  Index candid_i, candid_j;
  for (Index i = 0; i < sol.n() - 1; ++i) {
    for (Index j = i + 1; j < sol.n() - 1; ++j) {
      auto imp_curr = sol.Op2PointImpPos(i, j);
      if (imp_curr < imp_best) {
        imp_best = imp_curr;
        candid_i = i;
        candid_j = j;
      }
    }
  }
  if (imp_best < Param(0)) {
    sol.Op2PointMovePos(candid_i, candid_j);
    cost += imp_best;
    ++stats.counter;
    stats.imp_accum += imp_best;
    return true;
  } else {
    return false;
  }
}

void methods::Vnd( // params:
    const StoppingConditions &cond, Solution &sol, Param &cost, bool &interrupt, StatsLSMethods &stats) {
  const auto cost_orig = cost;
  // Find best neighbor within the picked neighborhood and if it is better, then assign the neighbor to the solution
  // and repeat, if not then try the next neighborhood in the sequence.
  while (LS2Opt(sol, cost, stats.two_opt)
      || LS1Point(sol, cost, stats.one_point)
      || LSOrOpt2(sol, cost, stats.or_opt2)
      || LSOrOpt3(sol, cost, stats.or_opt3)
      || LSOrOpt4(sol, cost, stats.or_opt4)) {
    // If the time limit or cost goal are met, then break the loop and set interrupt to true.
    if (cond.IsMetTimeLimit() || cond.IsMetCostGoal(cost)) {
      interrupt = true;
      break;
    }
  }
  // Save stats.
  ++stats.vnd.counter;
  stats.vnd.imp_accum += cost - cost_orig;
}

void methods::SilvaRvnd( // params:
    const StoppingConditions &cond, Solution &sol, Param &cost, bool &interrupt, StatsLSMethods &stats) {
  const auto cost_orig = cost;
  // Create array of neighborhoods.
  const std::array<std::pair<FunptrLSImproving, StatsLS *>, 2> neighborhoods{
      // std::make_pair(LS2Point, &stats.two_point),
      // std::make_pair(LS2Opt, &stats.two_opt),
      //  std::make_pair(LS1Point, &stats.one_point),
      std::make_pair(LSOrOpt2, &stats.or_opt2),
      std::make_pair(LSOrOpt3, &stats.or_opt3)
  };
  auto nl_size = static_cast<unsigned>(neighborhoods.size()); // nl_size ~ number of available neighborhoods
  std::vector<bool> available(neighborhoods.size(), true); // available[i] == true ~ neighborhood i is available
  // Iterate until there are available neighborhoods.
  while (nl_size > 0) {
    // Pick neighborhood index randomly among available neighborhoods.
    auto neighborhood_idx = RandomAmongAvailable(nl_size, available);
    // Find best neighbor within the picked neighborhood and if it is better, then assign the neighbor to pathRes.
    if ((*neighborhoods[neighborhood_idx].first)(sol, cost, *neighborhoods[neighborhood_idx].second)) {
      // If success, then set all neighborhoods to be available again.
      nl_size = static_cast<unsigned>(neighborhoods.size());
      std::fill(available.begin(), available.end(), true);
    } else {
      // If not success, then make the current neighborhood unavailable and decrease nl_size.
      available[neighborhood_idx] = false;
      --nl_size;
    }
    // If the time limit or cost goal are met, then break the loop and set interrupt to true.
    if (cond.IsMetTimeLimit() || cond.IsMetCostGoal(cost)) {
      interrupt = true;
      break;
    }
  }
  // Save stats.
  ++stats.vnd.counter;
  stats.vnd.imp_accum += cost - cost_orig;
}

void methods::Perturb(int param, Solution &sol, Param &cost, StatsLS &stats) {
  const auto cost_orig = cost;
  const auto n = static_cast<int>(sol.n());
  param = (param + 1 > n) ? static_cast<int>(n) - 1 : param;
  // First randomly choose p = 'param' different positions on the solution.
  std::vector<bool> throws(n, false);
  for (int i = 0; i < param; ++i) {
    int throw_i;
    do {
      throw_i = UniformIntDistribution<int>{0, n - 1}(RandGen());
    } while (throws[throw_i]);
    throws[throw_i] = true;
  }
  // Then split the path to (p + 1) strings :
  //     sol_strings[0]: < 0, 1, ... , throw(1) >,
  //     sol_strings[1]: < throw(1) + 1, ... , throw(2) >
  //     ...
  //     sol_strings[p - 1]: < throw(p - 1) + 1, ... , throw(p) >,
  //     sol_strings[p]: < throw(p) + 1, ... , n >
  std::vector<std::vector<int>> sol_strings;
  for (Index i = 0; i < n; ++i) {
    std::vector<int> sol_string;
    while (!throws[i] && i < n - 1) sol_string.emplace_back(i++);
    sol_string.emplace_back(i);
    sol_strings.push_back(sol_string);
  }
  // Create new path that starts with the first string.
  std::vector<Index> new_positions(sol_strings[0]);
  // Create roulette and shuffle it to get an order in which the rest of the strings will be connected.
  std::vector<Index> roulette = std::vector<Index>(sol_strings.size());
  for (Index i = 0; i < roulette.size(); ++i) roulette[i] = i;
  std::shuffle(roulette.begin() + 1, roulette.end(), RandGen());
  // Connect the strings to get the new path.
  for (int k = 1; k < sol_strings.size(); ++k) {
    // Pick a next string to be connected to the new path.
    auto &next_string = sol_strings[roulette[k]];
    // Flip a coin.
    auto side = UniformIntDistribution<int>{0, 1}(RandGen());
    if (side == 0) {
      // If side == 0, then connect the next string in ascending order.
      for (int i : next_string) {
        new_positions.push_back(i);
      }
    } else {
      // If side == 1, then connect the next string in descending order.
      for (int i = 0; i < next_string.size(); ++i) {
        new_positions.push_back(next_string[next_string.size() - i - 1]);
      }
    }
  }
  // Now get the path's vertices.
  std::vector<int> new_path(n);
  for (Index j = 0; j < n; ++j) {
    new_path[j] = sol[new_positions[j]];
  }
  // Update the resulting path.
  for (Index j = 0; j < n; ++j) {
    sol.set(j, new_path[j]);
  }
  sol.UpdateStructures();
  // Finally add the new cost of the path.
  cost = sol.ComputeCost();
  // Save stats.
  ++stats.counter;
  stats.imp_accum += cost - cost_orig;
}

void methods::SilvaRandomDoubleBridge(Solution &sol, Param &cost, StatsLS &stats) {
  constexpr int param_default = 4;
  const auto cost_orig = cost;
  const auto n = static_cast<int>(sol.n());
  auto param = (param_default + 1 > n) ? static_cast<int>(n) - 1 : param_default;
  // First randomly choose p = 'param' different positions on the solution.
  std::vector<bool> throws(n, false);
  for (int i = 0; i < param; ++i) {
    int throw_i;
    do {
      throw_i = UniformIntDistribution<int>{0, n - 1}(RandGen());
    } while (throws[throw_i]);
    throws[throw_i] = true;
  }
  // Then split the path to (p + 1) strings :
  //     sol_strings[0]: < 0, 1, ... , throw(1) >,
  //     sol_strings[1]: < throw(1) + 1, ... , throw(2) >
  //     ...
  //     sol_strings[p - 1]: < throw(p - 1) + 1, ... , throw(p) >,
  //     sol_strings[p]: < throw(p) + 1, ... , n >
  std::vector<std::vector<int>> sol_strings;
  for (Index i = 0; i < n; ++i) {
    std::vector<int> sol_string;
    while (!throws[i] && i < n - 1) {
      sol_string.emplace_back(i++);
    }
    sol_string.emplace_back(i);
    sol_strings.push_back(sol_string);
  }
  // Create new path.
  std::vector<Index> new_positions;
  std::array<int, 5> string_order = {0, 3, 2, 1, 4};
  for (int i : string_order) {
    if (sol_strings.size() >= i + 1 && !sol_strings[i].empty())
      new_positions.insert(new_positions.end(), sol_strings[i].begin(), sol_strings[i].end());
  }
  // Now get the path's vertices.
  std::vector<int> new_path(n);
  for (Index j = 0; j < n; ++j) {
    new_path[j] = sol[new_positions[j]];
  }
  // Update the resulting path.
  for (Index j = 0; j < n; ++j) {
    sol.set(j, new_path[j]);
  }
  sol.UpdateStructures();
  // Finally add the new cost of the path.
  cost = sol.ComputeCost();
  // Save stats.
  ++stats.counter;
  stats.imp_accum += cost - cost_orig;
}
