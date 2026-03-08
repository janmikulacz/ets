/**
 * File:   cost.h
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_SEARCH_COST_H_
#define VISIS_CORE_SEARCH_COST_H_

#include "visis/core/coverage/coverage.h"
#include "visis/core/pathfinding/path_finder.h"
#include "visis/core/coverage/target_regions.h"
#include "visis/core/visibility/visibility_model.h"

namespace visis::core::search {

trivis::geom::FPoint AuxStart(
    const trivis::geom::FPoint &real_start,
    double init_angle
);

double TurningAngle(
    const trivis::geom::FPoint &p1,
    const trivis::geom::FPoint &p2,
    const trivis::geom::FPoint &p3
);

inline double AbsTurningAngle(
    const trivis::geom::FPoint &p1,
    const trivis::geom::FPoint &p2,
    const trivis::geom::FPoint &p3
) {
    return std::abs(TurningAngle(p1, p2, p3));
}

double SearchCost(
    const std::vector<Clipper2Lib::Paths64> &vis_regions,
    const std::vector<double> &accum_travel_times,
    const coverage::TargetRegions &target_regions,
    double *remaining_prob_ptr = nullptr
);

double SearchCostFast(
    const std::vector<Clipper2Lib::Paths64> &vis_regions,
    const std::vector<Clipper2Lib::Rect64> &vis_regions_bb,
    const std::vector<double> &accum_travel_times,
    const coverage::TargetRegions &target_regions,
    double *remaining_prob_ptr = nullptr
);

double DSearchCost(
    const std::vector<int> &cities_id_path,
    const coverage::Coverage &coverage,
    const coverage::TargetRegions &target_regions,
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double init_angle,
    double len_coeff,
    double ang_coeff,
    bool fast,
    double *travel_time_ptr = nullptr,
    double *remaining_prob_ptr = nullptr,
    bool debug = false
);

double CSearchCost(
    const std::vector<int> &cities_id_path,
    const coverage::Coverage &coverage,
    const coverage::TargetRegions &target_regions,
    const trivis::Trivis &vis,
    const visibility::VisibilityModel &vis_model,
    pathfinding::PathFinder &path_finder,
    double init_angle,
    double max_sensing_dist,
    double len_coeff,
    double ang_coeff,
    bool fast,
    double *travel_time_ptr = nullptr,
    double *remaining_prob_ptr = nullptr,
    bool debug = false
);

[[deprecated]] double DSearchCost(
    const std::vector<int> &cities_id_path,
    const coverage::Coverage &coverage,
    const coverage::TargetRegions &target_regions,
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double *time_of_travel_ptr = nullptr,
    double *remaining_weight_ptr = nullptr
);

[[deprecated]] double DSearchCostFast(
    const std::vector<int> &cities_id_path,
    const coverage::Coverage &coverage,
    const coverage::TargetRegions &target_regions,
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double *time_of_travel_ptr = nullptr,
    double *remaining_weight_ptr = nullptr
);

}

#endif //VISIS_CORE_SEARCH_COST_H_
