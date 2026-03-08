/**
 * File:   dsearch_greedy.h
 *
 * Date:   21.09.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_SEARCH_DSEARCH_GREEDY_H_
#define VISIS_CORE_SEARCH_DSEARCH_GREEDY_H_

#include <functional>

#include "visis/core/coverage/target_regions.h"

#include "visis/core/pathfinding/path_finder.h"

#include "visis/drawing/drawing.h"

namespace visis::core::search {

struct Node {
    int region_id = -1;
    double weight = 0.0;
    double travel_time = 0.0;
    double utility = 0.0;
};

using Nodes = std::vector<Node>;
using RegionInfo = coverage::CoverageRegionInfo;
using RegionsInfo = coverage::CoverageRegionsInfo;
using Buckets = coverage::Buckets<coverage::WeightedCoverageBucket>;
using UtilityFunction = std::function<double(double, double, double, double, double)>;
using TimeOfTravelFunction = std::function<double(int, int)>;
using ExpandNodesFunction = std::function<Nodes(int, RegionsInfo &, const Buckets &)>;

std::optional<UtilityFunction> GetUtilityFunction(std::string utility_fun_name);

struct UtilityGreedStats {
    int solution_length = 0;
    double solution_cost = 0.0;
    double solution_utility = std::numeric_limits<double>::lowest();
    double solution_travel_time = 0.0;
    int cnt_init_recursions = 0;
    int cnt_expansions = 0;
    int cnt_total_nodes = 0;
    double avg_branching_factor = 0.0;
    double avg_max_depth = 0.0;
};

std::optional<std::vector<int>> UtilityGreedy(
    int first_region_id,
    RegionsInfo cov_regions_info,
    Buckets coverage_buckets,
    const UtilityFunction &utility_fun,
    const TimeOfTravelFunction &time_of_travel_fun,
    bool remove_empty,
    const std::optional<double> &time_limit = std::nullopt,
    UtilityGreedStats *stats_ptr = nullptr
);

std::optional<std::vector<int>> UtilityGreedyLookahead(
    int first_region_id,
    RegionsInfo cov_regions_info,
    Buckets coverage_buckets,
    const UtilityFunction &utility_fun,
    const ExpandNodesFunction &expand_fun,
    bool remove_empty,
    const std::optional<double> &time_limit = std::nullopt,
    const std::optional<int> &max_depth = std::nullopt,
    const std::optional<double> &max_depth_scalar = std::nullopt,
    UtilityGreedStats *stats_ptr = nullptr,
    bool debug_mode = false
);

Nodes FindNonDominatedChildren(
    int id,
    RegionsInfo &regions_info,
    const Buckets &buckets,
    const TimeOfTravelFunction &time_of_travel_fun
);

Nodes FindAllChildren(
    int id,
    RegionsInfo &regions_info,
    const Buckets &buckets,
    const TimeOfTravelFunction &time_of_travel_fun
);

inline std::optional<std::vector<int>> UtilityGreedySarmiento(
    int first_region_id,
    RegionsInfo cov_regions_info,
    Buckets coverage_buckets,
    const UtilityFunction &utility_fun,
    const TimeOfTravelFunction &time_of_travel_fun,
    bool remove_empty,
    const std::optional<double> &time_limit = std::nullopt,
    const std::optional<int> &max_depth = std::nullopt,
    const std::optional<double> &max_depth_scalar = std::nullopt,
    bool expand_all = false,
    UtilityGreedStats *stats_ptr = nullptr,
    bool debug_mode = false
) {
    auto expand_fun = [&time_of_travel_fun, expand_all](
        int id,
        RegionsInfo &regions_info,
        const Buckets &buckets
    ) {
        if (expand_all) {
            return FindAllChildren(id, regions_info, buckets, time_of_travel_fun);
        } else {
            return FindNonDominatedChildren(id, regions_info, buckets, time_of_travel_fun);
        }
    };
    return UtilityGreedyLookahead(first_region_id, std::move(cov_regions_info), std::move(coverage_buckets), utility_fun, expand_fun, remove_empty, time_limit, max_depth, max_depth_scalar, stats_ptr, debug_mode);
}

}

#endif //VISIS_CORE_SEARCH_DSEARCH_GREEDY_H_
