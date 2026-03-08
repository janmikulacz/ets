/**
 * File:   dsearch_milaps.cc
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/search/dsearch_milaps.h"
#include "visis/core/search/cost.h"

#include "visis/core/clipping/fast_clipping.h"

#include "trivis/utils/simple_clock.h"

using Clock = trivis::utils::SimpleClock;

using namespace visis;
using namespace visis::core;
using namespace visis::core::search;

milaps::Instance search::MakeMilapsInstanceWithCost(
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double cost_multiplier
) {
    assert(path_finder.has_vis_graph_cities());
    milaps::Instance instance;
    instance.n = static_cast<int>(path_finder.cities().size());
    auto max_dist = std::numeric_limits<double>::lowest();
    std::vector<std::vector<double>> dists(instance.n, std::vector<double>(instance.n, 0.0));
    for (int i = 0; i < instance.n; ++i) {
        for (int j = i + 1; j < instance.n; ++j) {
            double dist = path_finder.ShortestPathCities(vis, i, j);
            dists[i][j] = dist;
            max_dist = std::max(max_dist, dist);
        }
    }
    instance.c2 = std::vector<std::vector<milaps::Param>>(instance.n, std::vector<milaps::Param>(instance.n, milaps::Param(0)));
    for (int i = 0; i < instance.n; ++i) {
        for (int j = i + 1; j < instance.n; ++j) {
            auto cost = static_cast<milaps::Param>((dists[i][j] / max_dist) * cost_multiplier);
            instance.c2[i][j] = cost;
            instance.c2[j][i] = cost;
        }
    }
    return instance;
}

void search::SetWeights(
    const RegionsWithWeights &regions_with_weights,
    double weight_multiplier,
    milaps::Instance &instance
) {
    int n_regions = static_cast<int>(regions_with_weights.regions().size());
    assert(instance.n == n_regions);
    double max_weight = 0.0;
    auto region_weights = std::vector<double>(n_regions, 0.0);
    for (int i = 0; i < n_regions; ++i) {
        const auto &region = regions_with_weights.regions()[i];
        assert(region.is_weight_valid());
        region_weights[i] = region.weight();
        max_weight = std::max(max_weight, region.weight());
    }
    instance.w1 = std::vector<milaps::Param>(instance.n, milaps::Param(0));
    for (int i = 1; i < instance.n; ++i) {
        instance.w1[i] = static_cast<milaps::Param>((region_weights[i] / max_weight) * weight_multiplier);
    }
}

std::vector<SolutionInfo> search::Milaps(
    const milaps::ProblemType &problem_type,
    const milaps::MethodType &method_type,
    const milaps::Instance &milaps_inst,
    const milaps::StoppingConditions &stopping_conditions
) {
    milaps::Statistics stats;
    stats.collect_best_solutions = true;
    milaps::Solver::Solve(problem_type, method_type, milaps_inst, stopping_conditions, &stats);
    std::vector<search::SolutionInfo> solutions;
    solutions.reserve(stats.best_solutions.size());
    for (const auto &sol: stats.best_solutions) {
        solutions.push_back(SolutionInfo{
            .runtime=sol.runtime,
            .path=sol.solution
        });
    }
    return solutions;
}

// Indices must be in ascending order.
void search::RemoveCostsAndReinsertDepot(
    const std::vector<int> &indices,
    int depot_index,
    milaps::Instance &milaps_inst
) {
    milaps_inst.n -= static_cast<int>(indices.size()) - 1;
    auto &matrix = milaps_inst.c2;
    auto depot_row = matrix[depot_index];
    for (auto it = indices.rbegin(); it != indices.rend(); ++it) {
        matrix.erase(matrix.begin() + *it);
        depot_row.erase(depot_row.begin() + *it);
    }
    for (auto it = indices.rbegin(); it != indices.rend(); ++it) {
        for (auto &row: matrix) {
            row.erase(row.begin() + *it);
        }
    }
    depot_row.insert(depot_row.begin(), milaps::Param(0));
    for (int row_id = 0; row_id < matrix.size(); ++row_id) {
        auto &row = matrix[row_id];
        row.insert(row.begin(), depot_row[row_id]);
    }
    matrix.insert(matrix.begin(), depot_row);
}

void search::UpdateMilapsInstance(
    const std::vector<int> &clip_off_indices,
    const search::RegionsWithAreas &visibility_regions,
    double weight_multiplier,
    bool remove_empty,
    RegionsWithWeights &regions_with_weights,
    milaps::Instance &milaps_inst
) {
    int depot_id = clip_off_indices.back();
    int depot_orig_id = regions_with_weights.ids()[depot_id];
    Clipper2Lib::Paths64 clip;
    for (int i: clip_off_indices) {
        int original_id = regions_with_weights.ids()[i];
        const auto &vis_region = visibility_regions[original_id];
        clip.insert(clip.end(), vis_region.region().begin(), vis_region.region().end());
    }
    clip = Clipper2Lib::Union(clip, Clipper2Lib::FillRule::NonZero);
    auto removed_indices = regions_with_weights.ClipOff(clip_off_indices, clip, Clipper2Lib::GetBounds(clip), remove_empty);
    regions_with_weights.AddDepot(depot_orig_id);
    search::RemoveCostsAndReinsertDepot(removed_indices, depot_id, milaps_inst);
    search::SetWeights(regions_with_weights, weight_multiplier, milaps_inst);
}

//        trivis::geom::FPoints points_path;
//        path_finder.ShortestPathCities(vis, city_id_i_prev, city_id_i, &points_path);
//        int n_points_path = static_cast<int>(points_path.size());
//        double travel_time = 0.0;
//        for (int p_prev = 0, p = 1; p < n_points_path; p_prev = p++) {
//            const auto &point_prev_prev = *point_prev_prev_ptr;
//            const auto &point_prev = points_path[p_prev];
//            const auto &point = points_path[p];
//            if (use_ang) {
//                double ang = AbsTurningAngle(point_prev_prev, point_prev, point);
//                travel_time += ang_coeff * ang;
//            }
//            auto samples = trivis::geom::SampleSegment2D(point_prev, point, max_sensing_dist, true, true);
//            int n_samples = static_cast<int>(samples.size());
//            for (int s_prev = 0, s = 1; s < n_samples; s_prev = s++) {
//                const auto &sample_prev = samples[s_prev];
//                const auto &sample = samples[s];
//                if (use_len) {
//                    double len = sample_prev.DistanceTo(sample);
//                    travel_time += len_coeff * len;
//                }
//                if (s == n_samples - 1 && p == n_points_path - 1) {
//                    break;
//                }
//                auto vis_region = vis_model.VisibilityRegion(vis, sample);
//                if (!vis_region) {
//                    LOGF_WRN("Could not compute the visibility region from the sample point " << sample << ".");
//                    continue;
//                }
//                if (vis_model.sample_arc_edges_angle().has_value()) {
//                    vis_region->SampleArcEdges(vis_model.sample_arc_edges_angle().value());
//                }
//                vis_regions.push_back({trivis::utils::ToClipper(vis_region->ToPolygon(), vis.limits())});
//                if (fast) {
//                    vis_regions_bb.push_back(Clipper2Lib::GetBounds(vis_regions.back()));
//                }
//                if (debug) {
//                    const auto &q = sample;
//                    if (s == n_samples - 1) {
//                        drawer->DrawPoint(q, 0.5, dr::kColorBlue);
//                    } else {
//                        drawer->DrawPoint(q, 0.5, dr::kColorLightBlue);
//                    }
//                    drawer->DrawText("t=" + std::to_string(accum_travel_times.back() + travel_time), q, 0.3, dr::kColorRed);
//                }
//                accum_travel_times.push_back(accum_travel_times.back() + travel_time);
//                travel_time = 0.0;
//            }
//            point_prev_prev_ptr = &point_prev;
//        }

void search::UpdateMilapsInstanceCont(
    const std::vector<int> &clip_off_indices,
    const search::RegionsWithAreas &visibility_regions,
    double weight_multiplier,
    bool remove_empty,
    const trivis::Trivis &vis,
    const visibility::VisibilityModel &vis_model,
    pathfinding::PathFinder &path_finder,
    double max_sensing_dist,
    RegionsWithWeights &regions_with_weights,
    milaps::Instance &milaps_inst
) {

    int depot_id = clip_off_indices.back();
    int depot_orig_id = regions_with_weights.ids()[depot_id];
    Clipper2Lib::Paths64 clip;
    for (int j_prev = 0, j = 0; j < clip_off_indices.size(); j_prev = j++) {
        int i = clip_off_indices[j];
        int original_id = regions_with_weights.ids()[i];
        const auto &vis_region = visibility_regions[original_id];
        if (i == 0) {
            clip.insert(clip.end(), vis_region.region().begin(), vis_region.region().end());
        } else {
            Clipper2Lib::Paths64 clips_j;
            int i_prev = clip_off_indices[j_prev];
            int original_id_prev = regions_with_weights.ids()[i_prev];
            trivis::geom::FPoints points_path;
            path_finder.ShortestPathCities(vis, original_id_prev, original_id, &points_path);
            int n_points_path = static_cast<int>(points_path.size());
            for (int p_prev = 0, p = 1; p < n_points_path; p_prev = p++) {
                const auto &point_prev = points_path[p_prev];
                const auto &point = points_path[p];
                auto samples = trivis::geom::SampleSegment2D(point_prev, point, max_sensing_dist, true, true);
                int n_samples = static_cast<int>(samples.size());
                for (int s_prev = 0, s = 1; s < n_samples; s_prev = s++) {
                    const auto &sample_prev = samples[s_prev];
                    const auto &sample = samples[s];
                    if (s == n_samples - 1 && p == n_points_path - 1) {
                        break;
                    }
                    auto vis_region_s = vis_model.VisibilityRegion(vis, sample);
                    if (!vis_region_s) {
                        LOGF_WRN("Could not compute the visibility region from the sample point " << sample << ".");
                        continue;
                    }
                    if (vis_model.sample_arc_edges_angle().has_value()) {
                        vis_region_s->SampleArcEdges(vis_model.sample_arc_edges_angle().value());
                    }
                    clips_j.push_back(trivis::utils::ToClipper(vis_region_s->ToPolygon(), vis.limits()));
                }
            }
            clips_j.insert(clips_j.end(), vis_region.region().begin(), vis_region.region().end());
            clips_j = Clipper2Lib::Union(clips_j, Clipper2Lib::FillRule::NonZero);
            clip.insert(clip.end(), clips_j.begin(), clips_j.end());
        }
    }
    clip = Clipper2Lib::Union(clip, Clipper2Lib::FillRule::NonZero);
    auto removed_indices = regions_with_weights.ClipOff(clip_off_indices, clip, Clipper2Lib::GetBounds(clip), remove_empty);
    regions_with_weights.AddDepot(depot_orig_id);
    search::RemoveCostsAndReinsertDepot(removed_indices, depot_id, milaps_inst);
    search::SetWeights(regions_with_weights, weight_multiplier, milaps_inst);
}

double search::ReplanningCountToStartPeriod(
    int count,
    int n,
    double period_multiplier
) {
    assert(count < n);
    double period_start = 0.0;
    for (int i = 0; i < count + 1; ++i) {
        period_start += std::pow(period_multiplier, i);
    }
    period_start = static_cast<double>(n) / period_start;
    return period_start;
}

std::vector<bool> search::ReplanningSchedule(
    int n,
    double period_start,
    double period_multiplier,
    int *count
) {
    std::vector<bool> schedule(n, false);
    double next = 0.0;
    double period = period_start;
    if (count) *count = 0;
    while (true) {
        next += period;
        int i = static_cast<int>(std::round(next));
        if (i >= n) break;
        if (count && !schedule[i]) *count += 1;
        schedule[i] = true;
        period *= period_multiplier;
    }
    return schedule;
}

std::vector<SolutionInfo> search::MilapsWithReplanning(
    const milaps::ProblemType &problem_type,
    const milaps::MethodType &method_type,
    milaps::Instance milaps_inst,
    milaps::StoppingConditions stopping_conditions,
    const std::vector<bool> &replanning_schedule,
    search::RegionsWithWeights regions_with_weights,
    const RegionsWithAreas &visibility_regions,
    const trivis::Trivis &vis,
    const visibility::VisibilityModel &vis_model,
    pathfinding::PathFinder &path_finder,
    double max_sensing_dist,
    bool cont_policy,
    double weight_multiplier,
    bool remove_empty
) {
    Clock clock;
    int n = static_cast<int>(replanning_schedule.size());
    assert(n == milaps_inst.n);
    std::vector<SolutionInfo> solutions;
    solutions.reserve(n);
    std::vector<int> clip_off_indices;
    clip_off_indices.reserve(n);
    std::vector<int> solution_prefix;
    solution_prefix.reserve(n);
    std::unique_ptr<milaps::Solution> sol;
    for (int i = 0, seq_id = 0; i < n && (!sol || seq_id < sol->n()); ++i, ++seq_id) {
        if (i == 0) {
            solution_prefix.push_back(regions_with_weights.ids().front());
        } else {
            solution_prefix.push_back(regions_with_weights.ids()[sol->sequence()[seq_id]]);
            clip_off_indices.push_back(sol->sequence()[seq_id]);
        }
        if (i == 0 || replanning_schedule[i]) {
            // Update the Milaps instance unless it is the first iteration.
            if (i > 0) {
                if (cont_policy) {
                    UpdateMilapsInstanceCont(clip_off_indices, visibility_regions, weight_multiplier, remove_empty, vis, vis_model, path_finder, max_sensing_dist,
                                             regions_with_weights, milaps_inst);
                } else {
                    UpdateMilapsInstance(clip_off_indices, visibility_regions, weight_multiplier, remove_empty,
                                         regions_with_weights, milaps_inst);
                }
            }
            assert(milaps::Solver().CheckData(problem_type, milaps_inst));
            // Solve the problem.
            if (i == 0) {
                milaps::Statistics stats;
                stats.collect_best_solutions = true;
                double time_init = clock.TimeInSeconds();
                stopping_conditions.ResetTimer();
                sol = milaps::Solver::Solve(problem_type, method_type, milaps_inst, stopping_conditions, &stats);
                for (int j = 0; j < stats.best_solutions.size() - 1; ++j) {
                    const auto &sol_j = stats.best_solutions[j];
                    solutions.push_back(SolutionInfo{
                        .runtime=time_init + sol_j.runtime,
                        .path=sol_j.solution
                    });
                }
            } else {
                stopping_conditions.ResetTimer();
                sol = milaps::Solver::Solve(problem_type, method_type, milaps_inst, stopping_conditions);
            }
            // Compose and save the complete solution.
            auto complete_path = solution_prefix;
            for (int j = 1; j < sol->n(); ++j) {
                complete_path.push_back(regions_with_weights.ids()[sol->sequence()[j]]);
            }
            solutions.push_back(SolutionInfo{
                .runtime=clock.TimeInSeconds(),
                .path=complete_path
            });
            // Start a new iteration.
            seq_id = 0;
            clip_off_indices.clear();
            clip_off_indices.push_back(sol->sequence()[seq_id]);
        }
    }
    return solutions;
}
