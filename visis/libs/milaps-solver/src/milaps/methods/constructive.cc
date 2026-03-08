/**
 * File:    constructive.cc
 *
 * Date:    07.08.2020
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "milaps/methods/constructive.h"

#include "milaps/log.h"

using namespace milaps;

void methods::Greedy(Solution &sol, Param &cost, StatsConstructive &stats) {
  // Get the neighbors.
  const auto &n = sol.n();
  const auto &neighbors = sol.neighbors();
  // Define candidate list.
  std::vector<bool> cl(n, true);
  // Set vertex 0 to the beginning of the path.
  sol.set(0, 0);
  // Make 0 restricted.
  cl[0] = false;
  // The main loop.
  for (Index i = 1; i < n; ++i) {
    // Get previous vertex.
    auto v_prev = sol[i - 1];
    // Define a candidate as undefined.
    Node v_candidate = kInvalidNode;
    // Go over possible candidates (the neighbors are ordered).
    for (Index neighbor_idx = 0; neighbor_idx < n - 1; ++neighbor_idx) {
      // Get the nearest neighbor of the last vertex in the path.
      const auto &v_current = neighbors[v_prev][neighbor_idx];
      // If it is not restricted choose it as the candidate.
      if (cl[v_current]) {
        v_candidate = v_current;
        break;
      }
    }
    // Set the candidate to the position.
    sol.set(i, v_candidate);
    // Make the candidate not available.
    cl[v_candidate] = false;
  }
  // Update path's structures.
  sol.UpdateStructures();
  // Return its cost.
  cost = sol.ComputeCost();
  // Update stats.
  ++stats.counter;
  stats.cost_accum += cost;
}

void methods::SilvaGreedyRand(const double &alpha, Solution &sol, Param &cost, StatsConstructive &stats) {
  // Get the neighbors.
  const auto &n = sol.n();
  const auto &neighbors = sol.neighbors();
  // Compute the size of Restricted Candidate List (RCL).
  unsigned rcl_size;
  {
    auto rcl_size_temp = alpha * static_cast<double>(n);
    if (rcl_size_temp < 1.0) {
      rcl_size = 1;
    } else {
      rcl_size = static_cast<unsigned>(rcl_size_temp);
    }
  }
  // Define restricted candidate list.
  std::vector<Node> rcl(rcl_size, -1);
  // Define candidate list.
  std::vector<bool> cl(n, true);
  // Set vertex 0 to the beginning of the path.
  sol.set(0, 0);
  // Make 0 restricted.
  cl[0] = false;
  // The main loop.
  for (Index i = 1; i < n; ++i) {
    // Get previous vertex.
    auto v_prev = sol[i - 1];
    // Define loop variable.
    unsigned rcl_idx = 0;
    // Fill the candidate list.
    for (unsigned neighbor_idx = 0; neighbor_idx < n - 1; ++neighbor_idx) {
      // Get the nearest neighbor of the last vertex in the path.
      auto v_current = neighbors[v_prev][neighbor_idx];
      // If it is available, then add it to the candidate list.
      if (cl[v_current]) {
        rcl[rcl_idx++] = v_current;
        // If the candidate list is full, then break.
        if (rcl_idx >= rcl_size) break;
      }
    }
    // Randomly select the candidate from the candidate list.
    auto v_candidate = rcl[UniformIntDistribution<Node>{0, static_cast<int>(rcl_idx) - 1}(RandGen())];
    // Set the candidate to the position.
    sol.set(i, v_candidate);
    // Make the candidate not available.
    cl[v_candidate] = false;
  }
  // Update path's structures.
  sol.UpdateStructures();
  // Return its cost.
  cost = sol.ComputeCost();
  // Update stats.
  ++stats.counter;
  stats.cost_accum += cost;
}

void methods::SantanaHybridGreedy( // params:
    const double &alpha, const std::vector<Node> &pattern_starts, const std::vector<Node> &pattern_successors,
    Solution &sol, Param &cost, StatsConstructive &stats) {
  // Get the neighbors.
  const auto &n = sol.n();
  const auto &neighbors = sol.neighbors();
  // Compute the size of Restricted Candidate List (RCL).
  unsigned rcl_size;
  {
    auto rcl_size_temp = alpha * static_cast<double>(n);
    if (rcl_size_temp < 1.0) {
      rcl_size = 1;
    } else {
      rcl_size = static_cast<unsigned>(rcl_size_temp);
    }
  }
  // Define restricted candidate list.
  std::vector<Node> rcl(rcl_size, -1);
  // Define candidate list.
  std::vector<bool> cl(n, false);
  for (int kI = 0; kI < pattern_successors.size(); ++kI) if (pattern_successors[kI] == kInvalidNode) cl[kI] = true;
  std::vector<bool> is_start(n, false);
  for (Node start : pattern_starts) cl[start] = (is_start[start] = true);
  // Set vertex 0 to the beginning of the path.
  Index i = 0;
  sol.set(i++, 0);
  if (is_start[0]) {
    auto succ = pattern_successors[0];
    while (succ != kMarkedNode) {
      sol.set(i++, succ);
      succ = pattern_successors[succ];
    }
  }
  // Make 0 restricted.
  cl[0] = false;
  // The main loop.
  while (i < n) {
    // Get previous vertex.
    auto v_prev = sol[i - 1];
    // Define loop variable.
    unsigned rcl_idx = 0;
    // Fill the candidate list.
    for (unsigned neighbor_idx = 0; neighbor_idx < n - 1; ++neighbor_idx) {
      // Get the nearest neighbor of the last vertex in the path.
      auto v_current = neighbors[v_prev][neighbor_idx];
      // If it is available, then add it to the candidate list.
      if (cl[v_current]) {
        rcl[rcl_idx++] = v_current;
        // If the candidate list is full, then break.
        if (rcl_idx >= rcl_size) break;
      }
    }
    // Randomly select the candidate from the candidate list.
    auto v_candidate = rcl[UniformIntDistribution<Node>{0, static_cast<int>(rcl_idx) - 1}(RandGen())];
    // Set the candidate to the position.
    sol.set(i++, v_candidate);
    if (is_start[v_candidate]) {
      auto succ = pattern_successors[v_candidate];
      while (succ != kMarkedNode) {
        sol.set(i++, succ);
        succ = pattern_successors[succ];
      }
    }
    // Make the candidate not available.
    cl[v_candidate] = false;
  }
  // Update path's structures.
  sol.UpdateStructures();
  // Return its cost.
  cost = sol.ComputeCost();
  // Update stats.
  ++stats.counter;
  stats.cost_accum += cost;
}

