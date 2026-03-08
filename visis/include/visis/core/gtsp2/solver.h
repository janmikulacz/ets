/**
 * File:    solver.h
 *
 * Date:    29.04.2021
 * Author:  Jan Mikula
 * E-mail:  jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_GTSP2_SOLVER_H_
#define VISIS_CORE_GTSP2_SOLVER_H_

#include "visis/core/gtsp2/structures.h"

namespace visis::core::gtsp2 {

class Solver {
public:

    Solver() = default;

    virtual ~Solver() = default;

    Solver(const Solver &) = default;

    Solver(Solver &&) noexcept = default;

    Solver &operator=(const Solver &) = default;

    Solver &operator=(Solver &&) noexcept = default;

    /**
     * Vertex IDs: 0, 1, ..., num_vertices - 1
     * Set IDs: 0, 1, ..., num_sets - 1
     *
     * @param num_vertices
     * @param vertex_vertex_cost: The value of vertex_vertex_cost[i][j] is the cost of travel between vertex i and j (i, j are vertex IDs).
     * @param num_sets
     * @param vertex_to_set: The value of vertex_to_set[i] is an ID of the set associated with vertex i (i is vertex ID).
     */
    void SetInput(
        int num_vertices,
        const std::vector<std::vector<double>> &vertex_vertex_cost,
        int num_sets,
        const std::vector<int> &vertex_to_set
    );

    Tour Solve(
        Mode mode,
        double max_time = std::numeric_limits<double>::max(),
        Cost tour_budget = 0
    );

    [[nodiscard]] Cost ComputeCost(const Tour &tour) const;

    static std::vector<int> TourToVertexIds(const Tour &tour);

private:

    void PrecomputeSetVertexCosts();

    void InitHeuristics();

    Tour CreateRandomInsertionTour();

    static void RemoveEdge(
        Ver from,
        Ver to,
        Tour &tour
    ) {
        tour.from.erase(from);
        tour.to.erase(to);
    }

    void AddEdge(
        Ver from,
        Ver to,
        Tour &tour
    ) const {
        tour.is_ver[from] = true;
        tour.is_ver[to] = true;
        tour.set_ver[set_id_[from]].insert(from);
        tour.set_ver[set_id_[to]].insert(to);
        tour.from.emplace(from, to);
        tour.to.emplace(to, from);
    }

    void RemoveVertex(
        Ver v,
        Tour &tour
    ) const;

    [[nodiscard]] Ver RandomVertex() {
        std::uniform_int_distribution<int> dist(0, static_cast<int>(n_ver_) - 1);
        return dist(generator);
    }

    [[nodiscard]] Ver RandomVertex(const std::vector<Ver> &vertices) {
        std::uniform_int_distribution<int> dist(0, static_cast<int>(vertices.size()) - 1);
        return vertices[dist(generator)];
    }

    [[nodiscard]] Ver RandomVertex(const std::unordered_map<Ver, Ver> &vertices) {
        std::uniform_int_distribution<int> dist(0, static_cast<int>(vertices.size()) - 1);
        return std::next(vertices.begin(), dist(generator))->first;
    }

    template<typename T>
    T RandomInt(
        T from,
        T to
    ) {
        return std::uniform_int_distribution<T>(from, to)(generator);
    }

    void InsertionUnified(
        Lambda lambda,
        Cost my,
        Tour &tour
    );

    void RemovalSegment(
        int n_r,
        Tour &tour
    );

    void RemovalCost(
        int n_r,
        Lambda lambda,
        Tour &tour
    );

    void RemovalWorst(
        int n_r,
        Lambda lambda,
        Tour &tour
    );

    Ver RemovalFramework(
        const std::vector<Cost> &removal_costs,
        Lambda lambda,
        Tour &tour
    );

    Idx SelectSetUnified(
        const Tour &tour,
        Lambda lambda
    );

    Idx SelectSetCheapest(const Tour &tour);

    Heuristic &SelectInsertionHeuristic(Phase phase);

    Heuristic &SelectRemovalHeuristic(Phase phase);

    void RemoveAndInsert(
        Phase phase,
        Tour &tour
    );

    void UpdateHeuristicsWeights(Lambda epsilon);

    bool AcceptTrial(
        Cost cost_trial,
        Cost cost_curr,
        Lambda temperature
    );

    bool AcceptTrialNoParam(
        Cost cost_trial,
        Cost cost_curr,
        Lambda prob_accept
    );

    Tour ReOpt(const Tour &tour);

    Tour MoveOpt(
        Tour tour,
        int n_move
    );

    void OptCycle(
        Mode mode,
        int n_move,
        Tour &tour
    );

    int n_ver_ = 0;

    std::vector<Ver> set_id_;

    std::vector<Cost> bfs_cost_;

    std::vector<Ver> bfs_prev_ver_;

    std::vector<std::vector<Ver>> set_vertices_;

    int n_set_ = 0;

    std::vector<std::vector<Cost>> ver_ver_cost_;

    std::vector<std::vector<Cost>> set_ver_cost_; // (set.id, vertex.id) -> minDistance

    std::vector<std::vector<std::pair<int, Cost>>> closest_ver_;

    std::unordered_map<Lambda, std::vector<Lambda>> lambda_weights_;

    std::vector<Heuristic> heuristics_insertion_;

    std::vector<Heuristic> heuristics_removal_;

    std::minstd_rand generator;

};

}

#endif //VISIS_CORE_GTSP2_SOLVER_H_
