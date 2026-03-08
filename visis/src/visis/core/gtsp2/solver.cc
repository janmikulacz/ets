/**
 * File:    solver.cc
 *
 * Date:    29.04.2021
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#include "visis/core/gtsp2/solver.h"

#include "trivis/trivis.h"

#include <iostream>
#include <algorithm>
#include <climits>
#include <cfloat>

#include <set>

using namespace visis;
using namespace visis::core;
using namespace visis::core::gtsp2;

using Clock = trivis::utils::SimpleClock;

void Solver::SetInput(
    int num_vertices,
    const std::vector<std::vector<double>> &vertex_vertex_cost,
    int num_sets,
    const std::vector<int> &vertex_to_set
) {

    n_ver_ = num_vertices;
    n_set_ = num_sets;

    // Copy edge costs.
    ver_ver_cost_ = std::vector<std::vector<Cost>>(n_ver_, std::vector<Cost>(n_ver_));
    for (int i = 0; i < n_ver_; ++i) {
        for (int j = 0; j < n_ver_; ++j) {
            ver_ver_cost_[i][j] = static_cast<Cost>(vertex_vertex_cost[i][j]);
        }
    }

    // Init sets.
    set_vertices_ = std::vector<std::vector<Ver>>(n_set_);

    // Init vertices.
    bfs_cost_ = std::vector<Cost>(n_ver_, kCostInvalid);
    bfs_prev_ver_ = std::vector<Ver>(n_ver_, kVerInvalid);
    set_id_ = vertex_to_set;

    // Fill sets_ and vertices.
    for (int id_ver = 0; id_ver < n_ver_; ++id_ver) {
        set_vertices_[set_id_[id_ver]].push_back(id_ver);
    }

}

Cost Solver::ComputeCost(const Tour &tour) const {
    auto cost = kCost0;
    for (const auto &it: tour.from) {
        cost += ver_ver_cost_[it.first][it.second];
    }
    return cost;
}

std::vector<int> Solver::TourToVertexIds(const Tour &tour) {
    gtsp2::Ver v_0 = gtsp2::kVerInvalid, v_curr;
    std::vector<gtsp2::Ver> succ(tour.is_ver.size());
    for (const auto &v : tour.from) {
        if (v_0 == gtsp2::kVerInvalid) v_curr = (v_0 = v.first);
        succ[v.first] = v.second;
    }
    std::vector<int> indices;
    do {
        indices.push_back(static_cast<int>(v_curr));
        v_curr = succ[v_curr];
    } while (v_curr != v_0);
    return indices;
}

template<typename T1, typename T2>
bool ComparePairsT2(
    const std::pair<T1, T2> &p1,
    const std::pair<T1, T2> &p2
) {
    return p1.second < p2.second;
}

void Solver::PrecomputeSetVertexCosts() {
    closest_ver_ = std::vector<std::vector<std::pair<Ver, Cost>>>(n_set_);
    set_ver_cost_ = std::vector<std::vector<Cost>>(n_set_, std::vector<Cost>(n_ver_));
    for (Ver s = 0; s < n_set_; ++s) {
        for (Ver v = 0; v < n_ver_; ++v) {
            if (set_id_[v] != s) {
                Cost min_cost = kCostMax;
                for (const auto &v_s: set_vertices_[s]) {
                    auto cost = std::min(ver_ver_cost_[v][v_s], ver_ver_cost_[v_s][v]);
                    if (cost < min_cost) min_cost = cost;
                }
                set_ver_cost_[s][v] = min_cost;
                closest_ver_[s].emplace_back(v, set_ver_cost_[s][v]);
            }
        }
        std::sort(closest_ver_[s].begin(), closest_ver_[s].end(), ComparePairsT2<Ver, Cost>);
    }
    InitHeuristics();
}

void Solver::InitHeuristics() {
    // Adding the cheapest insertion heuristic.
    heuristics_insertion_.emplace_back("cheapest", HeuristicType::kInsertionCheapest, -kLambda1, kCost0);
    // Adding all variants of unified insertion heuristic.
    for (Lambda lambda: {kLambda0, kLambda0d5, kLambda1 / kLambdaSqrt2, kLambda1, kLambdaSqrt2, kLambda2,
                         kLambdaMax}) {
        for (Cost my: {kCost0, kCost0d25, kCost0d75}) {
            heuristics_insertion_.emplace_back("unified", HeuristicType::kInsertionUnified, lambda, my);
        }
    }
    // Adding all variants of unified worst removal and distance removal heuristics.
    for (const auto &name_type: {
        std::make_pair("distance", HeuristicType::kRemovalCost),
        std::make_pair("worst", HeuristicType::kRemovalWorst)
    }) {
        for (Lambda lambda: {kLambda1 / kLambdaSqrt2, kLambda1, kLambdaSqrt2, kLambda2, kLambdaMax}) {
            heuristics_removal_.emplace_back(name_type.first, name_type.second, lambda, -kCost1);
        }
    }
    // Add segment removal heuristic.
    heuristics_removal_.emplace_back("segment", HeuristicType::kRemovalSegment, -kLambda1, -kCost1);
    // Pre-compute lambda weights.
    // randomly select k = {0...l - 1} according to the un-normalized probability mass function {lambda^0, lambda^1, ... lambda^(l-1)}
    for (const auto &h: trivis::utils::Concatenate(heuristics_insertion_, heuristics_removal_)) {
        if (lambda_weights_.count(h.lambda) == 0) {
            std::vector<Lambda> weights(n_set_);
            for (int i = 0; i < n_set_; ++i) {
                Lambda w = std::pow(h.lambda, static_cast<Lambda>(i));
                if (w == kLambdaInf) w = kLambdaMax;
                weights[i] = w;
            }
            lambda_weights_[h.lambda] = weights;
        }
    }
}

/*
 * Chooses a starting vertex v randomly.
 * Remaining vertices are added using the unified insertion heuristic with lambda = 1 and my = 0.75
 */
Tour Solver::CreateRandomInsertionTour() {
    // Create a new tour.
    Tour tour(n_ver_, n_set_);
    // Generate two random vertices from different sets.
    Ver v1 = RandomVertex();
    Ver v2 = RandomVertex();
    while (set_id_[v1] == set_id_[v2]) {
        v2 = RandomVertex();
    }
    // Create very simple tour just from the two random vertices.
    AddEdge(v1, v2, tour);
    AddEdge(v2, v1, tour);
    // Complete the tour to a full size.
    while (tour.from.size() < n_set_) {
        InsertionUnified(kLambda1, kCost0d75, tour);
    }
    return tour;
}

/*
 * Removes vertex v_i and edges (v_i-1, v_i), (v_i, v_i+1)
 * Adds edge (v_i-1.first, v_i+1.second)
 */
void Solver::RemoveVertex(
    Ver ver,
    Tour &tour
) const {
    auto it_from = tour.from.find(ver);
    Ver to = it_from->second;
    RemoveEdge(it_from->first, it_from->second, tour);
    auto it_to = tour.to.find(ver);
    Ver from = it_to->second;
    RemoveEdge(it_to->second, it_to->first, tour);
    AddEdge(from, to, tour);
    tour.is_ver[ver] = false;
    tour.set_ver[set_id_[ver]].erase(ver);
}

/*
 * Performs one step of unified insertion heuristics.
 * lambda = 0 ... nearest set insertion
 * lambda = 1 ... random set insertion
 * lambda = -1 ... cheapest insertion
 * lambda = DBL_MAX ... farthest set insertion
 * partialTour given must include at least 2 vertices_ and at most n_set_ - 1 vertices_
 */
void Solver::InsertionUnified(
    Lambda lambda,
    Cost my,
    Tour &tour
) {
    if (tour.from.size() < 2 || tour.from.empty()) {
        std::cout << "InsertionUnified: given tour is too short. Returning unchanged tour." << std::endl;
        return;
    } else if (tour.from.size() >= n_set_) {
        std::cout << "InsertionUnified: given tour is too long. Returning unchanged tour." << std::endl;
        return;
    }

    // Pick a set in P_V \ P_T.
    Idx set_idx;
    if (lambda == -kLambda1) {
        set_idx = SelectSetCheapest(tour);
    } else {
        set_idx = SelectSetUnified(tour, lambda);
    }
    // Find an edge (x, y) from E_T and vertex v from V_i that minimizes (1 + rand)(w(x,v) + w(v,y) - w(x,y))
    Cost min_cost = kCostMax;
    Ver min_e_from, min_e_to;
    Ver min_v;
    std::uniform_real_distribution<Cost> distribution(kCost0, my);
    for (const auto &it: tour.from) {
        Ver from = it.first, to = it.second;
        // Lower bound.
        Cost lb = set_ver_cost_[set_idx][from] + set_ver_cost_[set_idx][to] - ver_ver_cost_[from][to];
        if (lb < min_cost) {
            for (Ver v: set_vertices_[set_idx]) {
                Cost rand = distribution(generator);
                Cost cost = (kCost1 + rand) *
                    (ver_ver_cost_[from][v] + ver_ver_cost_[v][to] - ver_ver_cost_[from][to]);
                if (cost < min_cost) {
                    min_cost = cost;
                    min_e_from = from;
                    min_e_to = to;
                    min_v = v;
                }
            }
        }
    }
    // Delete the edge (x,y) from E_T
    RemoveEdge(min_e_from, min_e_to, tour);
    // add the edges (x,v), (v,y) to E_T
    AddEdge(min_e_from, min_v, tour);
    AddEdge(min_v, min_e_to, tour);
    // return T
}

/*
 * Removes a continuous segment of the tour of length N_r.
 */
void Solver::RemovalSegment(
    int n_r,
    Tour &tour
) {
    int l = static_cast<int>(tour.from.size());
    if (l < 3) {
        std::cout << "segmentRemoval: given tour is too short (<3 vertices_). Returning unchanged tour." << std::endl;
        return;
    } else if (n_r > (l - 2)) {
        std::cout << "segmentRemoval: N_r given is too large. Returning unchanged tour." << std::endl;
        return;
    }
    auto v_0 = RandomVertex(tour.from);

    // remove currentEdge and nextVertex N_r times
    Ver v_curr = v_0;
    for (int i = 0; i < n_r; ++i) {
        // find edge from previousVertex
        tour.is_ver[v_curr] = false;
        tour.set_ver[set_id_[v_curr]].erase(v_curr);
        auto it_from = tour.from.find(v_curr);
        auto it_to = tour.to.find(it_from->second);
        // find nextVertex
        v_curr = it_from->second;
        // erase both
        tour.from.erase(it_from);
        tour.to.erase(it_to);
    }
    // erase one remaining edge from the segment
    tour.is_ver[v_curr] = false;
    tour.set_ver[set_id_[v_curr]].erase(v_curr);
    auto it_from = tour.from.find(v_curr);
    auto it_to = tour.to.find(it_from->second);
    v_curr = it_from->second;
    tour.from.erase(it_from);
    tour.to.erase(it_to);
    // make tour closed again
    AddEdge(v_0, v_curr, tour);
    // tour.edges.emplace_back(first_vertex, nextVertex);
}

void Solver::RemovalCost(
    int n_r,
    Lambda lambda,
    Tour &tour
) {
    int l = static_cast<int>(tour.from.size());
    if (l < 3) {
        std::cout << "RemovalCost: given tour is too short (<3 vertices_). Returning unchanged tour." << std::endl;
    } else if (n_r > (l - 2)) {
        std::cout << "RemovalCost: N_r given is too large. Returning unchanged tour." << std::endl;
    } else {
        std::vector<Ver> ver_removed;
        // Randomly remove a vertex from T, add it to V_removed
        Ver vertex = RandomVertex(tour.from);
        RemoveVertex(vertex, tour);
        ver_removed.push_back(vertex);
        // Perform remaining N_r - 1 removals
        for (int i = 1; i < n_r; ++i) {
            // Uniformly randomly select v_seed from V_removed
            auto v_seed = RandomVertex(ver_removed);
            // for each v_j from V_T, compute r_j as r_j = min{w(v_seed, v_j), w(v_j, v_seed)}
            std::vector<Cost> removal_costs(n_ver_);
            // std::vector<Cost> removal_costs(tour.from.size());
            for (const auto &it: tour.from) {
                auto v = it.first;
                removal_costs[v] = std::min(ver_ver_cost_[v][v_seed], ver_ver_cost_[v_seed][v]);
            }
            Ver v_removed = RemovalFramework(removal_costs, lambda, tour);
            ver_removed.push_back(v_removed); // TODO: not original, but looks like it should be here
        }
    }
}

void Solver::RemovalWorst(
    int n_r,
    Lambda lambda,
    Tour &tour
) {
    int l = static_cast<int>(tour.from.size());
    if (l < 3) {
        std::cout << "RemovalWorst: given tour is too short (<3 vertices_). Returning unchanged tour." << std::endl;
    } else if (n_r > (l - 2)) {
        std::cout << "RemovalWorst: N_r given is too large. Returning unchanged tour." << std::endl;
    } else {
        // Calculate removal cost for all vertices.
        std::vector<Cost> removal_costs(n_ver_);
        for (const auto &it_from: tour.from) {
            Cost removal_cost = kCost0;
            removal_cost += ver_ver_cost_[it_from.first][it_from.second];
            auto it_to = tour.to.find(it_from.second);
            removal_cost += ver_ver_cost_[it_to->second][it_to->first];
            removal_cost -= ver_ver_cost_[it_to->second][it_from.second];
            removal_costs[it_from.first] = removal_cost;
        }
        for (int i = 0; i < n_r; ++i) {
            RemovalFramework(removal_costs, lambda, tour);
        }
    }
}

Ver Solver::RemovalFramework(
    const std::vector<Cost> &removal_costs,
    Lambda lambda,
    Tour &tour
) {
    // Randomly select k = {0, ..., l - 1} according to the un-normalized probability mass function {lambda^0, lambda^1, ... lambda^(l-1)}
    // Initialize costs.
    int l = static_cast<int>(tour.from.size());
    // Generate random k
    const auto &weights = lambda_weights_.find(lambda)->second;
    std::discrete_distribution<Idx> distribution(weights.cbegin(), weights.cbegin() + l);
    Idx k = distribution(generator); // generates random number from 0 to l-1, according to weights given

    std::vector<Ver> ver_from(tour.from.size());
    std::vector<Cost> removal_costs_vec(tour.from.size());
    int count = 0;
    for (const auto &it: tour.from) {
        ver_from[count] = it.first;
        removal_costs_vec[count] = removal_costs[it.first];
        ++count;
    }

    // Pick the vertex v_j from V_T  with the kth smallest value r_j
    Ver v = trivis::utils::SortBy(ver_from, removal_costs_vec)[k];
    // Remove v_j from tour, remove corresponding edges from and to v_j, add edge between disconnected vertices_
    RemoveVertex(v, tour);
    return v;
}

/*
 * Performs set selection for nearest, random or farthest insertion
 * lambda = 0 ... nearest insertion
 * lambda = 1 ... random insertion
 * lambda = DBL_MAX ... farthest insertion
 */
Idx Solver::SelectSetUnified(
    const Tour &tour,
    Lambda lambda
) {
    // get indices of sets_, that are not in partialTour; (P_V \ P_T)
    std::vector<std::pair<Idx, Cost>> unused_sets_dists;
    unused_sets_dists.reserve(n_set_);
    for (int s = 0; s < n_set_; ++s) {
        if (tour.set_ver[s].empty()) {
            for (const auto &vc: closest_ver_[s]) {
                if (tour.is_ver[vc.first]) {
                    unused_sets_dists.emplace_back(s, vc.second);
                    break;
                }
            }
        }
    }

    // randomly select k = {0...l - 1} according to the un-normalized probability mass function {lambda^0, lambda^1, ... lambda^(l-1)}
    int n_set_unused = static_cast<int>(unused_sets_dists.size());
    const auto &weights = lambda_weights_.find(lambda)->second;
    std::discrete_distribution<Idx> distribution(weights.cbegin(), weights.cbegin() + n_set_unused);
    // std::discrete_distribution<Idx> distribution(weights.begin(), weights.end());
    Idx k = distribution(generator); // generates random number from 0 to l-1, according to weights given

    // sort unused sets_ according to min_dist, take set at index k
    std::sort(unused_sets_dists.begin(), unused_sets_dists.end(), ComparePairsT2<Idx, Cost>);
    Idx id = unused_sets_dists[k].first;

    return id;
}

Idx Solver::SelectSetCheapest(const Tour &tour) {
    // get sets_, that are not in partialTour (P_V \ P_T)
    Cost min_cost = kCostMax;
    Idx min_set_id;
    for (int s = 0; s < n_set_; s++) {
        if (!tour.set_ver[s].empty()) continue;
        // pick the set V_i that contains the vertex v that minimizes the insertion cost w(v) + w(x,v) + w(v,y) - w(x,y)
        Cost min_cost_curr = kCostMax;
        for (const auto &v: tour.from) {
            Ver from = v.first, to = v.second;
            Cost lb = set_ver_cost_[s][from] + set_ver_cost_[s][to] - ver_ver_cost_[from][to];
            if (lb < min_cost) {
                for (Ver v_s: set_vertices_[s]) {
                    Cost cost = ver_ver_cost_[from][v_s] + ver_ver_cost_[v_s][to] - ver_ver_cost_[from][to];
                    if (cost < min_cost_curr) {
                        min_cost_curr = cost;
                    }
                }
                if (min_cost_curr < min_cost) {
                    min_cost = min_cost_curr;
                    min_set_id = s;
                }
            }
        }
    }
    return min_set_id;
}

/*
 * Returns an insertion heuristic from the insertion heuristics bank.
 * Heuristic is chosen randomly according to a standard roulette wheel mechanism.
 */
Heuristic &Solver::SelectInsertionHeuristic(Phase phase) {
    std::vector<Lambda> weights;
    for (const auto &h: heuristics_insertion_) {
        weights.emplace_back(h.weights.find(phase)->second);
    }
    std::discrete_distribution<Idx> distribution(weights.begin(), weights.end());
    Idx index = distribution(generator); // generates random number from 0 to l-1, according to weights given
    return heuristics_insertion_[index];
}

/*
 * Returns a removal heuristic from the removal heuristics bank.
 * Heuristic is chosen randomly according to a standard roulette wheel mechanism.
 */
Heuristic &Solver::SelectRemovalHeuristic(Phase phase) {
    std::vector<Lambda> weights;
    for (const auto &h: heuristics_removal_) {
        weights.emplace_back(h.weights.find(phase)->second);
    }
    std::discrete_distribution<Idx> distribution(weights.begin(), weights.end());
    Idx index = distribution(generator); // generates random number from 0 to l-1, according to weights given
    return heuristics_removal_[index];
}

void Solver::RemoveAndInsert(
    Phase phase,
    Tour &tour
) {

    Cost orig_cost = ComputeCost(tour);

    // Select a removal heuristic R and insertion heuristic I
    Heuristic &h_r = SelectRemovalHeuristic(phase);
    Heuristic &h_i = SelectInsertionHeuristic(phase);

    // Select the number of vertices_ to remove, N_r, uniformly randomly from {1,...,N_max}
    int n_max = n_set_ - 2;
    int n_r = RandomInt(1, std::max(n_max, 1));

    // Create a copy of current tour
    // Tour tour = current;

    // Remove N_r vertices_ from T_new using R
    if (h_r.type == HeuristicType::kRemovalCost) {
        RemovalCost(n_r, h_r.lambda, tour);
    } else if (h_r.type == HeuristicType::kRemovalWorst) {
        RemovalWorst(n_r, h_r.lambda, tour);
    } else if (h_r.type == HeuristicType::kRemovalSegment) {
        RemovalSegment(n_r, tour);
    }

    // std::cout << "Removed " << N_r << " vertices_, " << R.name << " removal heuristic, lambda = " << R.lambda << std::endl;

    // Insert N_r vertices_ into T_new using I
    while (tour.from.size() < n_set_) {
        InsertionUnified(h_i.lambda, h_i.my, tour);
    }

    // Update scores for insertion and removal heuristics
    Cost score = 100 * std::max(orig_cost - ComputeCost(tour), kCost0) / orig_cost;
    h_i.scores[phase] += score;
    h_i.counts[phase] += 1;
    h_r.scores[phase] += score;
    h_r.counts[phase] += 1;

    // std::cout << "Inserted " << N_r << " vertices_, " << I.name << " insertion heuristic, lambda = " << I.lambda << ", my = " << I.my << std::endl;
    // return tour;
}

void Solver::UpdateHeuristicsWeights(Lambda epsilon) {
    for (auto phase: {Phase::kEarly, Phase::kMid, Phase::kLate}) {
        for (auto &h: heuristics_insertion_) {
            if (h.counts[phase] > 0) {
                h.weights[phase] = epsilon * static_cast<Lambda>(h.scores[phase]) / static_cast<Lambda>(h.counts[phase])
                    + (1 - epsilon) * h.weights[phase];
            }
            h.scores[phase] = 0;
            h.counts[phase] = 0;
        }
        for (auto &h: heuristics_removal_) {
            if (h.counts[phase] > 0) {
                h.weights[phase] = epsilon * static_cast<Lambda>(h.scores[phase]) / static_cast<Lambda>(h.counts[phase])
                    + (1 - epsilon) * h.weights[phase];
            }
            h.scores[phase] = 0;
            h.counts[phase] = 0;
        }
    }

}

bool Solver::AcceptTrial(
    Cost cost_trial,
    Cost cost_curr,
    Lambda temperature
) {
    Lambda prob1 = std::exp(static_cast<Lambda>(cost_curr - cost_trial) / temperature);
    Lambda prob2 = kLambda1;
    Lambda prob = std::min(prob1, prob2);

    std::vector<Lambda> weights;
    weights.emplace_back(kLambda1 - prob); // prob of not accepting at position 0
    weights.emplace_back(prob); // prob of accepting at position 1

    std::discrete_distribution<Idx> distribution(weights.begin(), weights.end());
    Idx index = distribution(generator);

    return static_cast<bool>(index);
}

bool Solver::AcceptTrialNoParam(
    Cost cost_trial,
    Cost cost_curr,
    Lambda prob_accept
) {
    if (cost_trial < cost_curr) return true;

    std::vector<Lambda> weights;
    weights.emplace_back(1 - prob_accept); // prob of not accepting at position 0
    weights.emplace_back(prob_accept); // prob of accepting at position 1

    std::discrete_distribution<Idx> distribution(weights.begin(), weights.end());
    Idx index = distribution(generator);

    return static_cast<bool>(index);
}

/*
 * Optimizes the tour given, while keeping the set ordering fixed.
 * Optimization is achieved by performing BFS search.
 */
Tour Solver::ReOpt(const Tour &tour) {
    // find the smallest set, to start with
    int minSetId = 0;
    unsigned long minSetSize = LONG_MAX;
    for (Ver i = 0; i < n_set_; ++i) {
        if (set_vertices_[i].size() < minSetSize) {
            minSetSize = set_vertices_[i].size();
            minSetId = i;
        }
    }

    // reconstruct sets_ order from tour.edges
    int firstSetId = minSetId;
    int currentSetId = firstSetId;
    std::vector<int> sets_Ordering;
    for (int i = 0; i < n_set_; i++) {
        for (const auto &it: tour.from) {
            // for (auto &e:tour.edges) {
            if (set_id_[it.first] == currentSetId) {
                sets_Ordering.push_back(currentSetId);
                currentSetId = set_id_[it.second];
                break;
            }
        }
    }

    for (Ver v_id: set_vertices_[firstSetId]) {
        bfs_cost_[v_id] = kLambda0;
        // vertices_[v_id].bfs_weight = 0;
    }

    Tour bestTour = tour;
    for (Ver vStart: set_vertices_[firstSetId]) {
        int nextSetId;
        for (int i = 0; i < n_set_ - 1; i++) {
            if (i == 0) { // fill BFSWeights from start vertex to vertices_ in first set
                nextSetId = sets_Ordering[i + 1];
                for (Ver v_id: set_vertices_[nextSetId]) {
                    bfs_cost_[v_id] = ver_ver_cost_[vStart][v_id];
                    bfs_prev_ver_[v_id] = vStart;
                    // vertices_[v_id].bfs_weight = vertex_vertex_cost_[vStart][v_id];
                    // vertices_[v_id].bfs_prev_id = vStart;
                }
            } else { // fill BFSWeights from all vertices_ in i-th set to all vertices_ in i+1-th set
                currentSetId = sets_Ordering[i];
                nextSetId = sets_Ordering[i + 1];
                for (Ver v: set_vertices_[nextSetId]) {
                    bfs_cost_[v] = kCostMax;
                    // vertices_[v].bfs_weight = DBL_MAX;
                }
                for (Ver vFrom: set_vertices_[currentSetId]) {
                    for (Ver vTo: set_vertices_[nextSetId]) {
                        //double newWeight = vertices_[vFrom].bfs_weight + vertex_vertex_cost_[vFrom][vTo];
                        //if (newWeight < vertices_[vTo].bfs_weight) {
                        //    vertices_[vTo].bfs_weight = newWeight;
                        //    vertices_[vTo].bfs_prev_id = vFrom;
                        //}
                        Cost newWeight = bfs_cost_[vFrom] + ver_ver_cost_[vFrom][vTo];
                        if (newWeight < bfs_cost_[vTo]) {
                            bfs_cost_[vTo] = newWeight;
                            bfs_prev_ver_[vTo] = vFrom;
                        }
                    }
                }
            }
        }
        // Add weight of edge from vertices_ in last set to first element
        for (auto &v: set_vertices_[sets_Ordering[n_set_ - 1]]) {
            bfs_cost_[v] += ver_ver_cost_[v][vStart];
            // vertices_[v].bfs_weight += vertex_vertex_cost_[v][vStart];
        }
        // Reconstruct tour from last set to first
        std::vector<Ver> newTour_vec;
        Tour newTour(n_ver_, n_set_);
        double minWeight = kCostMax;
        Ver minVertex;
        for (auto &v: set_vertices_[sets_Ordering[n_set_ - 1]]) {
            if (bfs_cost_[v] < minWeight) {
                minWeight = bfs_cost_[v];
                minVertex = v;
            }
        }
        newTour_vec.insert(newTour_vec.begin(), minVertex);
        Ver nextVertex = minVertex;
        for (int i = n_set_ - 2; i >= 0; i--) {
            currentSetId = sets_Ordering[i];
            Ver currentVertex;
            for (auto &v: set_vertices_[currentSetId]) {
                if (v == bfs_prev_ver_[nextVertex]) {
                    currentVertex = v;
                }
            }
            newTour_vec.insert(newTour_vec.begin(), currentVertex);
            nextVertex = currentVertex;
        }
        //UpdateVerInv(newTour);
        // add edges to newTour
        for (int i = 0; i < newTour_vec.size(); i++) {
            int vFromId = newTour_vec[i];
            int vToId = newTour_vec[(i + 1) % newTour_vec.size()];
            AddEdge(vFromId, vToId, newTour);
            // newTour.to.push_back(vToId);
            // AddEdge(vFromId, vToId, newTour);
            //newTour.edges.emplace_back(vFromId, vToId);
        }

        if (ComputeCost(newTour) < ComputeCost(bestTour)) bestTour = newTour;
    }

    return bestTour;
}

/*
 * Optimizes the tour given by randomly changing set ordering.
 */
Tour Solver::MoveOpt(Tour tour, int n_move) {
    Tour bestTour = tour;
    for (int i = 0; i < n_move; i++) {
        // Randomly select vertex v in tour
        auto randV = RandomVertex(tour.from);
        // remove v, remove edges from and to v, add edge (from, to)
        RemoveVertex(randV, tour);

        int setId = set_id_[randV];
        Cost min_cost = kCostMax;
        // Edge eToRemove;
        Ver eToRemove_from, eToRemove_to;
        Ver uMin;
        for (auto &u: set_vertices_[setId]) {
            for (const auto &it: tour.from) {
                // for (auto &e:tour.edges) {
                Ver e_from = it.first, e_to = it.second;
                Cost cost = ver_ver_cost_[e_from][u] + ver_ver_cost_[u][e_to] - ver_ver_cost_[e_from][e_to];
                if (cost < min_cost) {
                    min_cost = cost;
                    eToRemove_from = e_from;
                    eToRemove_to = e_to;
                    uMin = u;
                }
            }
        }
        // Remove eToRemove
        RemoveEdge(eToRemove_from, eToRemove_to, tour);
        //std::vector<Edge>::iterator edgeIt;
        //edgeIt = std::find_if(tour.edges.begin(), tour.edges.end(), [&eToRemove](Edge const &e) {
        //    return (e.first == eToRemove.first) && (e.second == eToRemove.second);
        //});
        //tour.edges.erase(edgeIt);
        // Insert uMin and appropriate edges
        // AddVertex(uMin, kCost0, tour);
        //UpdateVerticesInv(tour);
        AddEdge(eToRemove_from, uMin, tour);
        AddEdge(uMin, eToRemove_to, tour);
        //tour.edges.emplace_back(eToRemove.first, uMin);
        //tour.edges.emplace_back(uMin, eToRemove.second);

        if (ComputeCost(tour) < ComputeCost(bestTour)) bestTour = tour;
    }

    return bestTour;
}

/*
 * Repeatedly performs moveOpt and reOpt, until there is no improvement.
 */

void Solver::OptCycle(
    Mode mode,
    int n_move,
    Tour &tour
) {
    Cost previousWeight = ComputeCost(tour);
    Cost newWeight = 0;
    while (newWeight < previousWeight) {
        previousWeight = ComputeCost(tour);
        if (mode != Mode::kFast) {
            tour = ReOpt(tour);
        }
        tour = MoveOpt(tour, n_move);
        newWeight = ComputeCost(tour);
        // std::cout << "previous weight: " << previousWeight << std::endl;
        // std::cout << "new weight     : " << newWeight << std::endl;
    }
}

/*
 * Solves GTSP and returns final tour, with indices shifted so that they are consistent with input data.
 */
Tour Solver::Solve(
    Mode mode,
    double max_time,
    Cost tour_budget
) {
    //std::cout << "Planning..." << std::endl;

    // Common parameters
    Lambda param_accept_percent = 0.05;
    Lambda param_epsilon = 0.5;
    //__useconds_t uDelay = 0; // delay after finding a better tour in warm trial; in useconds
    // Mode-specific parameters
    int param_cold_trials;
    int param_warm_trials;
    int param_iter;
    // if best tour wasn't improved for latestImprovement consecutive iterations, leave initial descent (mid phase)
    int param_latest_improvement;
    // if best tour wasn't improved for firstImprovement consecutive iterations and there was not an initial improvement, leave warm restart (late phase)
    int param_first_improvement;
    Lambda param_prob_accept;
    int n_max;
    int n_move;
    if (mode == Mode::kFast) {
        param_cold_trials = 3;
        param_warm_trials = 2;
        param_iter = 60 * n_set_;
        param_latest_improvement = param_iter / 4;
        param_first_improvement = param_iter / 6;
        param_prob_accept = static_cast<Lambda>(10.0 / param_iter);
        n_max = static_cast<int>(std::min(20.0, 0.1 * n_set_));
        n_move = n_max;
    } else if (mode == Mode::kMedium) {
        param_cold_trials = 5;
        param_warm_trials = 3;
        param_iter = 60 * n_set_;
        param_latest_improvement = param_iter / 2;
        param_first_improvement = param_iter / 4;
        param_prob_accept = static_cast<Lambda>(10.0 / param_iter);
        n_max = static_cast<int>(std::min(100.0, 0.3 * n_set_));
        n_move = n_max;
    } else if (mode == Mode::kSlow) {
        param_cold_trials = 10;
        param_warm_trials = 5;
        param_iter = 150 * n_set_;
        param_latest_improvement = param_iter / 3;
        param_first_improvement = param_iter / 6;
        param_prob_accept = static_cast<Lambda>(10.0 / param_iter);
        n_max = static_cast<int>(0.4 * n_set_);
        n_move = n_max;
    } else {
        // std::cout << "Invalid mode: " << mode << std::endl;
        return Tour(n_ver_, n_set_);
    }

    // Init planner counters, flags, variables
    int latest_improvement_cnt = 1;
    bool firstImprovementFlag = false;
    int cnt_warm_trials = 0;
    int cnt_cold_trials = 1;
    int cnt_iter = 0;

    auto timeStart = std::chrono::high_resolution_clock::now();
    Tour lowestT(n_ver_, n_set_); // best tour found overall

    // Precompute all necessary stuff
    PrecomputeSetVertexCosts();

    // Cold trials loop
    while (cnt_cold_trials <= param_cold_trials) {
        // build tour from scratch on a cold restart
        Tour bestT = CreateRandomInsertionTour(); // best tour in this trial
        if (lowestT.from.empty()) {
            lowestT = bestT;
        } else {
            if (ComputeCost(lowestT) > ComputeCost(bestT)) lowestT = bestT;
        }

        Phase phase = Phase::kEarly;

        // Update selection weights
        if (cnt_cold_trials == 1) {
            // InitHeuristics();
        } else {
            UpdateHeuristicsWeights(param_epsilon);
            // printWeights();
        }

        // Warm restarts loop
        while (cnt_warm_trials <= param_warm_trials) {
            int iterCount = 1;
            Tour currentT = bestT;
            Cost cost_best = ComputeCost(bestT);
            Cost cost_curr = ComputeCost(currentT);
            Cost cost_lowest = ComputeCost(lowestT);

            Lambda temperature = static_cast<Lambda>(1.442) * param_accept_percent * static_cast<Lambda>(cost_best);
            Lambda cooling_rate = std::pow(static_cast<Lambda>(0.0005 * cost_lowest / (param_accept_percent * cost_curr)), kLambda1 / static_cast<Lambda>(param_iter));

            // If warm restart, use lower temperature
            if (cnt_warm_trials > 0) {
                temperature *= std::pow(cooling_rate, static_cast<Lambda>(param_iter) / kLambda2);
                phase = Phase::kLate;
            }

            //
            while (latest_improvement_cnt
                <= (firstImprovementFlag ? param_latest_improvement : param_first_improvement)) {
                // Move to mid-phase after half iterations
                if ((iterCount > param_iter / 2) && (phase == Phase::kEarly)) {
                    phase = Phase::kMid;
                }

                Tour trial = currentT;
                RemoveAndInsert(phase, trial);

                // Decide whether to accept trial
                if (AcceptTrialNoParam(ComputeCost(trial), ComputeCost(currentT), param_prob_accept)
                    || AcceptTrial(ComputeCost(trial), ComputeCost(currentT), temperature)) {
                    if (mode == Mode::kSlow) OptCycle(mode, n_move, trial);
                    currentT = trial;
                }

                if (ComputeCost(currentT) < ComputeCost(bestT)) {
                    latest_improvement_cnt = 1;
                    firstImprovementFlag = true;
                    if ((cnt_cold_trials > 1) && (cnt_warm_trials > 1)) {
                        cnt_warm_trials++;
                    }
                    OptCycle(mode, n_move, currentT); // Locally reoptimize current tour

                    bestT = currentT;
                } else {
                    latest_improvement_cnt++;
                }

                // time limit and budget limit check
                auto t_now = std::chrono::high_resolution_clock::now();
                float timeFromStart = std::chrono::duration<float, std::milli>(t_now - timeStart).count();
                if ((timeFromStart / 1000 > max_time) || (ComputeCost(bestT) < tour_budget)) {
                    if (timeFromStart / 1000 > max_time) std::cout << "Max time exceeded" << std::endl;
                    if (ComputeCost(bestT) < tour_budget) std::cout << "Tour better than budget found" << std::endl;
                    if (ComputeCost(lowestT) > ComputeCost(bestT)) lowestT = bestT;
                    std::cout << "lowest weight: " << ComputeCost(lowestT) << std::endl;
                    return lowestT;
                }

//                std::cout << "timeFromStart: " << timeFromStart << " ms  coldTrialsCnt: " << coldTrialsCnt << "    warmTrialsCnt: " << warmTrialsCnt << "  phase: " << phase << "  iterCount: " << iterCount << "     temperature: " << temperature << " best weight: " << getTourWeight(bestT) << std::endl;

                // cool the temperature
                temperature *= cooling_rate;
                iterCount++;
                cnt_iter++;

            }

            cnt_warm_trials++;
            latest_improvement_cnt = 1;
            firstImprovementFlag = false;
        } // Warm trials loop

        if (ComputeCost(lowestT) > ComputeCost(bestT)) {
            lowestT = bestT;
        }
        cnt_warm_trials = 0;
        cnt_cold_trials++;
    } // Cold trials loop

    /*std::cout << "Best tour found: ";
    for (auto &v:lowestT.vertices_) {
        v.id += shiftSize;
        std::cout << v.id << " ";
    }
    std::cout << std::endl;
    std::cout << "Weight: " << getTourWeight(lowestT) << std::endl;*/

    // initialWeight = getTourWeight(lowestT);

    // for (auto v:lowest.vertices_) std::cout << v.id << " ";
    // std::cout << std::endl;
    //auto t_now = std::chrono::high_resolution_clock::now();
    //float timeFromStart = std::chrono::duration<float, std::milli>(t_now - timeStart).count();
    //std::cout << "Time: " << timeFromStart << " ms" << std::endl;

    return lowestT;
}

