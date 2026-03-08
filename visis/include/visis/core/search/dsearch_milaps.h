/**
 * File:   dsearch_milaps.h
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_SEARCH_DSEARCH_MILAPS_H_
#define VISIS_CORE_SEARCH_DSEARCH_MILAPS_H_

#include "milaps/solver.h"

#include "visis/core/coverage/coverage.h"
#include "visis/core/pathfinding/path_finder.h"
#include "visis/core/search/regions_with_weights.h"
#include "visis/core/visibility/visibility_model.h"

namespace visis::core::search {

struct SolutionInfo {
    double runtime;
    std::vector<int> path;
};

milaps::Instance MakeMilapsInstanceWithCost(
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double cost_multiplier
);

void SetWeights(
    const RegionsWithWeights &regions_with_weights,
    double weight_multiplier,
    milaps::Instance &instance
);

std::vector<SolutionInfo> Milaps(
    const milaps::ProblemType &problem_type,
    const milaps::MethodType &method_type,
    const milaps::Instance &milaps_inst,
    const milaps::StoppingConditions &stopping_conditions
);

void RemoveCostsAndReinsertDepot(
    const std::vector<int> &indices,
    int depot_index,
    milaps::Instance &milaps_inst
);

void UpdateMilapsInstance(
    const std::vector<int> &indices_to_remove,
    const search::RegionsWithAreas &visibility_regions,
    double weight_multiplier,
    bool remove_empty,
    RegionsWithWeights &regions_with_weights,
    milaps::Instance &milaps_inst
);

void UpdateMilapsInstanceCont(
    const std::vector<int> &indices_to_remove,
    const search::RegionsWithAreas &visibility_regions,
    double weight_multiplier,
    bool remove_empty,
    const trivis::Trivis &vis,
    const visibility::VisibilityModel &vis_model,
    pathfinding::PathFinder &path_finder,
    double max_sensing_dist,
    RegionsWithWeights &regions_with_weights,
    milaps::Instance &milaps_inst
);

double ReplanningCountToStartPeriod(
    int count,
    int n,
    double period_multiplier = 1.0
);

std::vector<bool> ReplanningSchedule(
    int n,
    double period_start = 1.0,
    double period_multiplier = 1.0,
    int *count = nullptr
);

std::vector<SolutionInfo> MilapsWithReplanning(
    const milaps::ProblemType &problem_type,
    const milaps::MethodType &method_type,
    milaps::Instance milaps_inst,
    milaps::StoppingConditions stopping_conditions,
    const std::vector<bool> &replanning_schedule,
    search::RegionsWithWeights regions_with_weights,
    const search::RegionsWithAreas &visibility_regions,
    const trivis::Trivis &vis,
    const visibility::VisibilityModel &vis_model,
    pathfinding::PathFinder &path_finder,
    double max_sensing_dist,
    bool cont_policy,
    double weight_multiplier,
    bool remove_empty
);

}

#endif //VISIS_CORE_SEARCH_DSEARCH_MILAPS_H_
