/**
 * File:   dsearch_greedy.cc
 *
 * Date:   21.09.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/search/dsearch_greedy.h"

#include <queue>

#include "visis/drawing/drawing.h"

#include "trivis/utils/simple_clock.h"

#include <boost/geometry.hpp>
#include <boost/geometry/geometries/register/point.hpp>

#include <visis/log/log.h>

#include <iomanip>

using namespace visis;
using namespace visis::core;
using namespace visis::core::search;

using namespace trivis;

using Clock = trivis::utils::SimpleClock;

std::optional<UtilityFunction> search::GetUtilityFunction(std::string utility_fun_name) {
    bool add_big_u = false;
    if (!utility_fun_name.empty() && utility_fun_name.substr(0, 1) == "U") {
        add_big_u = true;
        utility_fun_name = utility_fun_name.substr(1); // Remove the "U" prefix.
    }
    bool minimize = false;
    if (!utility_fun_name.empty() && utility_fun_name.substr(0, 1) == "-") {
        minimize = true;
        utility_fun_name = utility_fun_name.substr(1); // Remove the "-" prefix.
    }
    if (!utility_fun_name.empty() && utility_fun_name.substr(0, 1) == "+") {
        utility_fun_name = utility_fun_name.substr(1); // Remove the "+" prefix.
    }
    auto suffix = (!utility_fun_name.empty()) ? utility_fun_name.substr(utility_fun_name.size() - 1) : "";
    bool tp = (suffix == "2" || suffix == "3");
    bool ti = (suffix == "3");
    if (suffix == "1" || suffix == "2" || suffix == "3") {
        utility_fun_name = utility_fun_name.substr(0, utility_fun_name.size() - 1); // Remove the suffix.
    }
    UtilityFunction utility_fun;
    if (utility_fun_name == "w") {
        return [add_big_u, minimize](double parent_utility, double initial_time, double parent_visit_time, double travel_time, double weight) {
            return (add_big_u ? parent_utility : 0.0) + (minimize ? -1.0 : 1.0) * weight;
        };
    }
    if (utility_fun_name == "t") {
        return [add_big_u, minimize, tp, ti](double parent_utility, double initial_time, double parent_visit_time, double travel_time, double weight) {
            return (add_big_u ? parent_utility : 0.0) + (minimize ? -1.0 : 1.0) * ((ti ? initial_time : 0.0) + (tp ? parent_visit_time : 0.0) + travel_time);
        };
    }
    if (utility_fun_name == "w*t") {
        return [add_big_u, minimize, tp, ti](double parent_utility, double initial_time, double parent_visit_time, double travel_time, double weight) {
            return (add_big_u ? parent_utility : 0.0) + (minimize ? -1.0 : 1.0) * weight * ((ti ? initial_time : 0.0) + (tp ? parent_visit_time : 0.0) + travel_time);
        };
    }
    if (utility_fun_name == "w/t") {
        return [add_big_u, minimize, tp, ti](double parent_utility, double initial_time, double parent_visit_time, double travel_time, double weight) {
            return (add_big_u ? parent_utility : 0.0) + (minimize ? -1.0 : 1.0) * weight / ((ti ? initial_time : 0.0) + (tp ? parent_visit_time : 0.0) + travel_time);
        };
    }
    LOGF_ERR("Unknown utility function: " << utility_fun_name);
    return std::nullopt;
}

std::optional<std::vector<int>> search::UtilityGreedy(
    int first_region_id,
    RegionsInfo cov_regions_info,
    Buckets coverage_buckets,
    const UtilityFunction &utility_fun,
    const std::function<double(int, int)> &time_of_travel_fun,
    bool remove_empty,
    const std::optional<double> &time_limit,
    UtilityGreedStats *stats_ptr
) {
    trivis::utils::SimpleClock clock;

    // Insert the first region.
    std::vector<int> path = {first_region_id};
    auto region_to_push_it = cov_regions_info.find(first_region_id);
    if (region_to_push_it == cov_regions_info.end()) {
        LOGF_ERR("Region " << first_region_id << " not found in the coverage regions info.");
        return path;
    }
    ClipOffCoverageRegion(region_to_push_it, cov_regions_info, coverage_buckets, remove_empty); // Warning: invalidates region_to_push_it.
    double path_back_visit_time = 0.0;
    double path_back_utility = 0.0;
    double solution_cost = 0.0;
    int cnt_expansions = 0;
    int cnt_total_nodes = 0;

    // Now insert the rest based on the utility value.
    while (!cov_regions_info.empty()) {
        ++cnt_expansions;

        // Find which residual region has the biggest utility.
        double best_utility = std::numeric_limits<double>::lowest();
        double best_travel_time = 0.0;
        double best_weight = 0.0;
        auto best_region_it = cov_regions_info.end();
        for (auto it = cov_regions_info.begin(); it != cov_regions_info.end(); ++it) {
            ++cnt_total_nodes;
            auto &region_info = it->second;
            double travel_time = time_of_travel_fun(path.back(), region_info.id);
            if (!region_info.value.has_value()) {
                region_info.value = TotalWeight(region_info, coverage_buckets);
            }
            double weight = region_info.value.value();
            double utility = utility_fun(path_back_utility, path_back_visit_time, 0, travel_time, weight);
            if (utility > best_utility) {
                best_utility = utility;
                best_region_it = it;
                best_travel_time = travel_time;
                best_weight = weight;
            }
        }

        if (best_region_it == cov_regions_info.end()) {
            LOGF_WRN("No region was selected. This should not happen.");
            break;
        }

        int best_region_id = best_region_it->first;

        // Update the residual regions by clipping away the best region.
        path.push_back(best_region_id);
        ClipOffCoverageRegion(best_region_it, cov_regions_info, coverage_buckets, remove_empty); // Warning: invalidates best_region_it!
        path_back_visit_time += best_travel_time;
        path_back_utility = best_utility;
        solution_cost += best_weight * path_back_visit_time;

        if (time_limit.has_value() && time_limit.value() < clock.TimeInSeconds()) {
            return std::nullopt;
        }
    }

    if (stats_ptr) {
        stats_ptr->solution_length = static_cast<int>(path.size());
        stats_ptr->solution_cost = solution_cost;
        stats_ptr->solution_utility = path_back_utility;
        stats_ptr->solution_travel_time = path_back_visit_time;
        stats_ptr->cnt_init_recursions = cnt_expansions;
        stats_ptr->cnt_expansions = cnt_expansions;
        stats_ptr->cnt_total_nodes = cnt_total_nodes;
        stats_ptr->avg_branching_factor = static_cast<double>(cnt_total_nodes) / static_cast<double>(cnt_expansions);
        stats_ptr->avg_max_depth = 1.0;
    }

    // Return the path.
    return path;
}

inline double Log(double x, double base) {
    return std::log(x) / std::log(base);
}

inline int MaxDepth(double n, double avg_branching_factor, double scalar) {
    return static_cast<int>(std::ceil(scalar * Log(n, avg_branching_factor)));
}

inline int MaxDepth(
    double n,
    double avg_branching_factor,
    const std::optional<double> &scalar,
    const std::optional<int> &max_depth
) {
    return max_depth.value_or(MaxDepth(n, avg_branching_factor, scalar.value_or(1.0)));
}

inline int MaxDepth(
    int n,
    int n_remaining,
    double avg_branching_factor,
    const std::optional<double> &scalar,
    const std::optional<int> &max_depth
) {
    return std::max(1, std::min(n_remaining, MaxDepth(static_cast<double>(n), avg_branching_factor, scalar, max_depth)));
}

void UtilityGreedyLookaheadRecursive(
    int depth,
    int n_regions,
    int n_remaining,
    const std::optional<int> &max_depth,
    const std::optional<double> &max_depth_scalar,
    Node parent,
    std::vector<int> parent_path,
    RegionsInfo cov_regions_info,
    Buckets coverage_buckets,
    double initial_time,
    double travel_time,
    double solution_cost,
    const UtilityFunction &utility_fun,
    const ExpandNodesFunction &expand_fun,
    bool remove_empty,
    const std::optional<double> &time_limit,
    const trivis::utils::SimpleClock &clock,
    int &cnt_expansions_in_out,
    int &cnt_total_nodes_in_out,
    int &sum_max_depth_in_out,
    double &best_utility_in_out,
    Node &node_out,
    std::vector<int> &path_out,
    RegionsInfo &cov_regions_info_out,
    Buckets &coverage_buckets_out,
    double &total_travel_time_out,
    double &solution_cost_out
) {
    int max_depth_final = MaxDepth(n_regions, n_remaining, static_cast<double>(cnt_total_nodes_in_out) / static_cast<double>(cnt_expansions_in_out), max_depth_scalar, max_depth);
    sum_max_depth_in_out += max_depth_final;
    if (time_limit.has_value() && time_limit.value() < clock.TimeInSeconds()) {
        return;
    }
    if (depth >= max_depth_final || cov_regions_info.empty()) {
        if (parent.utility > best_utility_in_out) {
            best_utility_in_out = parent.utility;
            node_out = parent;
            path_out = std::move(parent_path);
            cov_regions_info_out = std::move(cov_regions_info);
            coverage_buckets_out = std::move(coverage_buckets);
            total_travel_time_out = initial_time + travel_time;
            solution_cost_out = solution_cost;
        }
        return;
    }
    auto children = expand_fun(parent.region_id, cov_regions_info, coverage_buckets);
    int n_children = static_cast<int>(children.size());
    cnt_expansions_in_out += 1;
    cnt_total_nodes_in_out += n_children;
    for (int i = 0; i < static_cast<int>(children.size()); ++i) {
        auto &child = children[i];
        child.utility = utility_fun(parent.utility, initial_time, travel_time, child.travel_time, child.weight);
        std::vector<int> child_path;
        RegionsInfo child_cov_regions_info;
        Buckets child_coverage_buckets;
        if (i < n_children - 1) { // Copy the parent path, coverage regions info, and coverage buckets.
            child_path = parent_path;
            child_cov_regions_info = cov_regions_info;
            child_coverage_buckets = coverage_buckets;
        } else { // Move the parent path, coverage regions info, and coverage buckets for the last child.
            child_path = std::move(parent_path);
            child_cov_regions_info = std::move(cov_regions_info);
            child_coverage_buckets = std::move(coverage_buckets);
        }
        child_path.push_back(child.region_id);
        auto child_it = child_cov_regions_info.find(child.region_id);
        if (child_it == child_cov_regions_info.end()) {
            LOGF_ERR("Region " << child.region_id << " not found in the coverage regions info.");
            continue;
        }
        ClipOffCoverageRegion(child_it, child_cov_regions_info, child_coverage_buckets, remove_empty); // Warning: invalidates child_it.
        double child_travel_time = travel_time + child.travel_time;
        double child_solution_cost = solution_cost + child.weight * (initial_time + child_travel_time);
        UtilityGreedyLookaheadRecursive(
            depth + 1,
            n_regions,
            n_remaining,
            max_depth,
            max_depth_scalar,
            child,
            std::move(child_path),
            std::move(child_cov_regions_info),
            std::move(child_coverage_buckets),
            initial_time,
            child_travel_time,
            child_solution_cost,
            utility_fun,
            expand_fun,
            remove_empty,
            time_limit,
            clock,
            cnt_expansions_in_out,
            cnt_total_nodes_in_out,
            sum_max_depth_in_out,
            best_utility_in_out,
            node_out,
            path_out,
            cov_regions_info_out,
            coverage_buckets_out,
            total_travel_time_out,
            solution_cost_out
        );
    }
}

std::optional<std::vector<int>> search::UtilityGreedyLookahead(
    int first_region_id,
    RegionsInfo cov_regions_info,
    Buckets coverage_buckets,
    const UtilityFunction &utility_fun,
    const ExpandNodesFunction &expand_fun,
    bool remove_empty,
    const std::optional<double> &time_limit,
    const std::optional<int> &max_depth,
    const std::optional<double> &max_depth_scalar,
    UtilityGreedStats *stats_ptr,
    bool debug_mode
) {
    trivis::utils::SimpleClock clock;

    int n_regions = static_cast<int>(cov_regions_info.size());

    // Insert the first region.
    Node node = {.region_id=first_region_id, .weight=0.0, .travel_time=0.0, .utility=0.0};
    auto node_it = cov_regions_info.find(node.region_id);
    if (node_it == cov_regions_info.end()) {
        LOGF_ERR("Region " << node.region_id << " not found in the coverage regions info.");
        return {};
    }
    std::vector<int> path;
    path.push_back(first_region_id);
    ClipOffCoverageRegion(node_it, cov_regions_info, coverage_buckets, remove_empty); // Warning: invalidates node_it.
    double total_travel_time = 0.0;
    double solution_utility = 0.0;
    double solution_cost = 0.0;

    // Insert the rest based on the utility value while looking ahead.
    int cnt_init_recursions = 0;
    int cnt_expansions = 0;
    int cnt_total_nodes = 0;
    int sum_max_depth = 0;
    while (!cov_regions_info.empty()) {
        int n_remaining = static_cast<int>(cov_regions_info.size());
        double utility = std::numeric_limits<double>::lowest();
        ++cnt_init_recursions;
        UtilityGreedyLookaheadRecursive(
            0,
            n_regions,
            n_remaining,
            max_depth,
            max_depth_scalar,
            node,
            std::move(path),
            std::move(cov_regions_info),
            std::move(coverage_buckets),
            total_travel_time,
            0.0,
            solution_cost,
            utility_fun,
            expand_fun,
            remove_empty,
            time_limit,
            clock,
            cnt_expansions,
            cnt_total_nodes,
            sum_max_depth,
            utility,
            node,
            path,
            cov_regions_info,
            coverage_buckets,
            total_travel_time,
            solution_cost
        );
        if (time_limit.has_value() && time_limit.value() < clock.TimeInSeconds()) {
            return std::nullopt;
        }
        solution_utility += node.utility;
        node.utility = 0.0;
    }

    if (stats_ptr) {
        stats_ptr->solution_length = static_cast<int>(path.size());
        stats_ptr->solution_cost = solution_cost;
        stats_ptr->solution_utility = solution_utility;
        stats_ptr->solution_travel_time = total_travel_time;
        stats_ptr->cnt_init_recursions = cnt_init_recursions;
        stats_ptr->cnt_expansions = cnt_expansions;
        stats_ptr->cnt_total_nodes = cnt_total_nodes;
        stats_ptr->avg_branching_factor = static_cast<double>(cnt_total_nodes) / static_cast<double>(cnt_expansions);
        stats_ptr->avg_max_depth = static_cast<double>(sum_max_depth) / static_cast<double>(cnt_total_nodes);
    }

    // Return the path.
    return path;
}

BOOST_GEOMETRY_REGISTER_POINT_2D(Node, double, boost::geometry::cs::cartesian, travel_time, weight)

using ConvexHullPoints = boost::geometry::model::multi_point<Node>;
using ConvexHullPolygon = boost::geometry::model::polygon<Node>;

void DrawConvexHull(
    const ConvexHullPoints &points,
    const ConvexHullPolygon &hull,
    const std::string &filename
) {
    double t_min = std::numeric_limits<double>::max();
    double t_max = std::numeric_limits<double>::lowest();
    double w_min = std::numeric_limits<double>::max();
    double w_max = std::numeric_limits<double>::lowest();
    for (const auto &point: points) {
        if (point.travel_time < t_min) t_min = point.travel_time;
        if (point.travel_time > t_max) t_max = point.travel_time;
        if (point.weight < w_min) w_min = point.weight;
        if (point.weight > w_max) w_max = point.weight;
    }
    auto drawer = drawing::MakeMapDrawer({.x_min=0.0, .x_max=1.0, .y_min=0.0, .y_max=1.0}, 0.0025);
    drawer.OpenImage();
    drawer.DrawPlane();
    for (const auto &point: points) {
        auto geom_point = geom::MakePoint((point.travel_time - t_min) / (t_max - t_min), (point.weight - w_min) / (w_max - w_min));
        if (point.region_id >= 0) {
            drawer.DrawPoint(geom_point, 0.005, drawing::kColorRed);
        }
    }
    for (int i = 0; i < static_cast<int>(hull.outer().size()) - 1; ++i) {
        const auto &point1 = hull.outer()[i];
        const auto &point2 = hull.outer()[(i + 1) % hull.outer().size()];
        auto geom_point1 = geom::MakePoint((point1.travel_time - t_min) / (t_max - t_min), (point1.weight - w_min) / (w_max - w_min));
        auto geom_point2 = geom::MakePoint((point2.travel_time - t_min) / (t_max - t_min), (point2.weight - w_min) / (w_max - w_min));
        drawer.DrawLine(geom_point1, geom_point2, 0.005, drawing::kColorBlack);
        if (point1.region_id >= 0) {
            drawer.DrawPoint(geom_point1, 0.010, drawing::kColorBlack);
            drawer.DrawPoint(geom_point1, 0.005, drawing::kColorRed);
        }
    }
    drawer.SaveToPng(filename);
    drawer.Close();
}

// int conv_hull_id = 0;

Nodes search::FindNonDominatedChildren(
    int id,
    RegionsInfo &regions_info,
    const Buckets &buckets,
    const std::function<double(int, int)> &time_of_travel_fun
) {
    int n_regions = static_cast<int>(regions_info.size());
    ConvexHullPoints convex_hull_points;
    convex_hull_points.reserve(n_regions + 2); // -1 for the current region, +3 for the three additional points
    double t_min = std::numeric_limits<double>::max();
    double t_max = std::numeric_limits<double>::lowest();
    double w_min = std::numeric_limits<double>::max();
    double w_max = std::numeric_limits<double>::lowest();
    for (auto &[_, region_other_info]: regions_info) {
        if (!region_other_info.value.has_value()) {
            region_other_info.value = TotalWeight(region_other_info, buckets);
        }
        double time = time_of_travel_fun(id, region_other_info.id);
        double weight = region_other_info.value.value();
        convex_hull_points.push_back({.region_id=region_other_info.id, .weight=weight, .travel_time=time});
        if (time < t_min) t_min = time;
        if (time > t_max) t_max = time;
        if (weight < w_min) w_min = weight;
        if (weight > w_max) w_max = weight;
    }
    if (convex_hull_points.size() <= 1) {
        if (convex_hull_points.empty()) {
            LOGF_WRN("No children found for the region " << id << ".");
            return {};
        }
        return {convex_hull_points.front()}; // One point is always on the convex hull.
    }

    double t_offset = (t_max - t_min) / 10.0;
    double w_offset = (w_max - w_min) / 10.0;
    convex_hull_points.push_back({.region_id=-1, .weight=w_min - w_offset, .travel_time=t_min});
    convex_hull_points.push_back({.region_id=-2, .weight=w_max, .travel_time=t_max + t_offset});
    convex_hull_points.push_back({.region_id=-3, .weight=w_min - w_offset, .travel_time=t_max + t_offset});
    ConvexHullPolygon hull;
    boost::geometry::convex_hull(convex_hull_points, hull);
    int n_hull = static_cast<int>(hull.outer().size());
    Nodes children;
    children.reserve(n_hull - 3);
    for (int hull_point_id = 0; hull_point_id < n_hull - 3; ++hull_point_id) {
        const auto &hull_point = hull.outer()[hull_point_id];
        if (hull_point.region_id >= 0) {
            children.push_back(hull_point);
        }
    }
    // DrawConvexHull(convex_hull_points, hull, "convex_hull_" + std::to_string(conv_hull_id++) + ".png");
    return children;
}

Nodes search::FindAllChildren(
    int id,
    RegionsInfo &regions_info,
    const Buckets &buckets,
    const std::function<double(int, int)> &time_of_travel_fun
) {
    Nodes children;
    children.reserve(regions_info.size());
    for (auto &[_, region_other_info]: regions_info) {
        if (!region_other_info.value.has_value()) {
            region_other_info.value = TotalWeight(region_other_info, buckets);
        }
        double time = time_of_travel_fun(id, region_other_info.id);
        double weight = region_other_info.value.value();
        children.push_back({.region_id=region_other_info.id, .weight=weight, .travel_time=time});
    }
    return children;
}
