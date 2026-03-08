/**
 * File:   cost.cc
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/search/cost.h"

#include "visis/core/clipping/fast_clipping.h"
#include "visis/log/log.h"
#include "visis/drawing/drawing.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::search;

namespace dr = visis::drawing;

trivis::geom::FPoint search::AuxStart(
    const trivis::geom::FPoint &real_start,
    double init_angle
) {
    return trivis::geom::MakePoint(
        real_start.x - std::cos(init_angle),
        real_start.y - std::sin(init_angle)
    );
}

double search::TurningAngle(
    const trivis::geom::FPoint &p1,
    const trivis::geom::FPoint &p2,
    const trivis::geom::FPoint &p3
) {
    auto v1 = p2 - p1;
    auto v2 = p3 - p2;
    auto dot = v1.x * v2.x + v1.y * v2.y;
    auto det = v1.x * v2.y - v1.y * v2.x;
    return std::atan2(det, dot);
}

void ClipOff(
    const Clipper2Lib::Paths64 &clip,
    std::vector<Clipper2Lib::Paths64> &subjects,
    std::vector<bool> &is_empty
) {
    for (int i = 0; i < subjects.size(); ++i) {
        if (is_empty[i]) {
            continue;
        }
        auto &subj = subjects[i];
        subj = Clipper2Lib::Difference(subj, clip, Clipper2Lib::FillRule::NonZero);
        if (subj.empty() || Clipper2Lib::Area(subj) <= 0.0) {
            is_empty[i] = true;
        }
    }
}

void ClipOffFast(
    const Clipper2Lib::Paths64 &clip,
    const Clipper2Lib::Rect64 &clip_bb,
    std::vector<Clipper2Lib::Paths64> &subjects,
    std::vector<Clipper2Lib::Rect64> &subjects_bb,
    std::vector<bool> &is_empty
) {
    for (int i = 0; i < subjects.size(); ++i) {
        if (is_empty[i]) {
            continue;
        }
        auto &subj = subjects[i];
        auto &subj_bb = subjects_bb[i];
        clipping::FastDifference(subj, subj_bb, clip, clip_bb);
        if (subj.empty() || Clipper2Lib::Area(subj) <= 0.0) {
            is_empty[i] = true;
        }
    }
}

double Probability(
    const coverage::TargetRegions &target_regions,
    const std::vector<Clipper2Lib::Paths64> &weight_regions,
    const std::vector<bool> &is_weight_region_empty
) {
    double prob = 0.0;
    for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
        if (is_weight_region_empty[j]) {
            continue;
        }
        prob += Clipper2Lib::Area(weight_regions[j]) * target_regions.weights()[j];
    }
    prob /= target_regions.total_weight_c();
    return prob;
}

double IntersectionProbability(
    const Clipper2Lib::Paths64 &vis_region,
    const coverage::TargetRegions &target_regions,
    const std::vector<Clipper2Lib::Paths64> &weight_regions,
    const std::vector<bool> &is_weight_region_empty
) {
    double prob = 0.0;
    for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
        if (is_weight_region_empty[j]) {
            continue;
        }
        const auto &weight_region = weight_regions[j];
        auto intersection = Clipper2Lib::Intersect(weight_region, vis_region, Clipper2Lib::FillRule::NonZero);
        prob += Clipper2Lib::Area(intersection) * target_regions.weights()[j];
    }
    prob /= target_regions.total_weight_c();
    return prob;
}

double IntersectionProbabilityFast(
    const Clipper2Lib::Paths64 &vis_region,
    const Clipper2Lib::Rect64 &vis_region_bb,
    const coverage::TargetRegions &target_regions,
    const std::vector<Clipper2Lib::Paths64> &weight_regions,
    const std::vector<Clipper2Lib::Rect64> &weight_regions_bb,
    const std::vector<bool> &is_weight_region_empty
) {
    double prob = 0.0;
    for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
        if (is_weight_region_empty[j]) {
            continue;
        }
        const auto &weight_region = weight_regions[j];
        const auto &weight_region_bb = weight_regions_bb[j];
        auto intersection = clipping::FastIntersection(weight_region, weight_region_bb, vis_region, vis_region_bb);
        prob += Clipper2Lib::Area(intersection) * target_regions.weights()[j];
    }
    prob /= target_regions.total_weight_c();
    return prob;
}

double search::SearchCost(
    const std::vector<Clipper2Lib::Paths64> &vis_regions,
    const std::vector<double> &accum_travel_times,
    const coverage::TargetRegions &target_regions,
    double *remaining_prob_ptr
) {
    assert(vis_regions.size() == accum_travel_times.size());
    int n = static_cast<int>(vis_regions.size());
    double cost = 0.0;
    auto weight_regions = target_regions.weighted_regions_c();
    std::vector<bool> is_weight_region_empty(weight_regions.size(), false);
    if (n > 0) {
        for (int i = 0; i < n; ++i) {
            const auto &vis_region = vis_regions[i];
            double accum_time = accum_travel_times[i];
            double prob = IntersectionProbability(vis_region, target_regions, weight_regions, is_weight_region_empty);
            cost += accum_time * prob;
            ClipOff(vis_region, weight_regions, is_weight_region_empty);
        }
    }
    if (remaining_prob_ptr) {
        *remaining_prob_ptr = Probability(target_regions, weight_regions, is_weight_region_empty);
    }
    return cost;
}

double search::SearchCostFast(
    const std::vector<Clipper2Lib::Paths64> &vis_regions,
    const std::vector<Clipper2Lib::Rect64> &vis_regions_bb,
    const std::vector<double> &accum_travel_times,
    const coverage::TargetRegions &target_regions,
    double *remaining_prob_ptr
) {
    assert(vis_regions.size() == accum_travel_times.size());
    int n = static_cast<int>(vis_regions.size());
    double cost = 0.0;
    auto weight_regions = target_regions.weighted_regions_c();
    auto weight_regions_bb = target_regions.weighted_regions_c_bbs();
    std::vector<bool> is_weight_region_empty(weight_regions.size(), false);
    if (n > 0) {
        for (int i = 0; i < n; ++i) {
            const auto &vis_region = vis_regions[i];
            const auto &vis_region_bb = vis_regions_bb[i];
            double accum_time = accum_travel_times[i];
            double prob = IntersectionProbabilityFast(vis_region, vis_region_bb, target_regions, weight_regions, weight_regions_bb, is_weight_region_empty);
            cost += accum_time * prob;
            ClipOffFast(vis_region, vis_region_bb, weight_regions, weight_regions_bb, is_weight_region_empty);
        }
    }
    if (remaining_prob_ptr) {
        *remaining_prob_ptr = Probability(target_regions, weight_regions, is_weight_region_empty);
    }
    return cost;
}

double search::DSearchCost(
    const std::vector<int> &cities_id_path,
    const coverage::Coverage &coverage,
    const coverage::TargetRegions &target_regions,
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double init_angle,
    double len_coeff,
    double ang_coeff,
    bool fast,
    double *travel_time_ptr,
    double *remaining_prob_ptr,
    bool debug
) {
    std::optional<dr::MapDrawer> drawer;
    assert(!cities_id_path.empty());
    auto aux_start = AuxStart(coverage[cities_id_path.front()].orig.seed, init_angle);
    if (debug) {
        assert(vis.has_map());
        drawer = dr::MakeMapDrawer(vis.map());
        drawer->OpenPDF("dsearch_cost_debug.pdf");
        drawer->DrawMap();
        drawer->DrawPoint(aux_start, 0.25, dr::kColorGreen);
    }
    bool use_ang = ang_coeff > 0.0;
    bool use_len = len_coeff > 0.0;
    int n = static_cast<int>(cities_id_path.size());
    std::vector<Clipper2Lib::Paths64> vis_regions;
    vis_regions.reserve(n);
    std::vector<Clipper2Lib::Rect64> vis_regions_bb;
    if (fast) {
        vis_regions_bb.reserve(n);
    }
    std::vector<double> accum_travel_times;
    accum_travel_times.reserve(n);
    vis_regions.push_back(coverage[cities_id_path.front()].approx.clippers);
    if (fast) {
        vis_regions_bb.push_back(coverage[cities_id_path.front()].approx.bbox);
    }
    accum_travel_times.push_back(0.0);
    const auto *point_prev_prev_ptr = &aux_start;
    trivis::geom::FPoint aux_point;
    for (int i_prev = 0, i = 1; i < n; i_prev = i++) {
        int city_id_i_prev = cities_id_path[i_prev];
        int city_id_i = cities_id_path[i];
        trivis::geom::FPoints points_path;
        path_finder.ShortestPathCities(vis, city_id_i_prev, city_id_i, &points_path);
        double travel_time = 0.0;
        for (int p_prev = 0, p = 1; p < static_cast<int>(points_path.size()); p_prev = p++) {
            const auto &point_prev_prev = *point_prev_prev_ptr;
            const auto &point_prev = points_path[p_prev];
            const auto &point = points_path[p];
            if (use_ang) {
                double ang = AbsTurningAngle(point_prev_prev, point_prev, point);
                travel_time += ang_coeff * ang;
            }
            if (use_len) {
                double len = point_prev.DistanceTo(point);
                travel_time += len_coeff * len;
            }
            if (debug) {
                drawer->DrawLine(point_prev, point, 0.1, dr::kColorBlue);
                if (p_prev == 0) {
                    drawer->DrawPoint(point_prev, 0.6, dr::kColorDeepSkyBlue);
                }
                drawer->DrawPoint(point, 0.5, dr::kColorBlue);
                auto midpoint = (point_prev + point) / 2.0;
                double len = point_prev.DistanceTo(point);
                double ang = TurningAngle(point_prev_prev, point_prev, point);
                // ang = ang * 180.0 / M_PI;
                drawer->DrawText("len=" + std::to_string(len), midpoint, 0.3, dr::kColorRed);
                drawer->DrawText("ang=" + std::to_string(ang), point_prev, 0.3, dr::kColorRed);
                drawer->DrawText("t=" + std::to_string(accum_travel_times.back() + travel_time), point - trivis::geom::MakePoint(0.0, 1.0), 0.3, dr::kColorRed);
            }
            point_prev_prev_ptr = &point_prev;
        }
        aux_point = *point_prev_prev_ptr;
        point_prev_prev_ptr = &aux_point;
        vis_regions.push_back(coverage[city_id_i].approx.clippers);
        if (fast) {
            vis_regions_bb.push_back(coverage[city_id_i].approx.bbox);
        }
        accum_travel_times.push_back(accum_travel_times.back() + travel_time);
    }
    if (travel_time_ptr) {
        *travel_time_ptr = accum_travel_times.back();
    }
    if (debug) {
        drawer->Close();
    }
    if (fast) {
        return SearchCostFast(vis_regions, vis_regions_bb, accum_travel_times, target_regions, remaining_prob_ptr);
    } else {
        return SearchCost(vis_regions, accum_travel_times, target_regions, remaining_prob_ptr);
    }
}

double search::CSearchCost(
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
    double *travel_time_ptr,
    double *remaining_prob_ptr,
    bool debug
) {
    std::optional<dr::MapDrawer> drawer;
    assert(!cities_id_path.empty());
    auto aux_start = AuxStart(coverage[cities_id_path.front()].orig.seed, init_angle);
    if (debug) {
        assert(vis.has_map());
        drawer = dr::MakeMapDrawer(vis.map());
        drawer->OpenPDF("csearch_cost_debug.pdf");
        drawer->DrawMap();
        drawer->DrawPoint(aux_start, 0.25, dr::kColorGreen);
    }
    bool use_ang = ang_coeff > 0.0;
    bool use_len = len_coeff > 0.0;
    int n = static_cast<int>(cities_id_path.size());
    std::vector<Clipper2Lib::Paths64> vis_regions;
    vis_regions.reserve(n);
    std::vector<Clipper2Lib::Rect64> vis_regions_bb;
    if (fast) {
        vis_regions_bb.reserve(n);
    }
    std::vector<double> accum_travel_times;
    accum_travel_times.reserve(n);
    vis_regions.push_back(coverage[cities_id_path.front()].approx.clippers);
    if (fast) {
        vis_regions_bb.push_back(coverage[cities_id_path.front()].approx.bbox);
    }
    accum_travel_times.push_back(0.0);
    if (debug) {
        const auto &q = coverage[cities_id_path.front()].orig.seed;
        drawer->DrawPoint(q, 0.5, dr::kColorGreen);
        drawer->DrawText("t=" + std::to_string(accum_travel_times.back()), q, 0.3, dr::kColorRed);
    }
    const auto *point_prev_prev_ptr = &aux_start;
    trivis::geom::FPoint aux_point;
    for (int i_prev = 0, i = 1; i < n; i_prev = i++) {
        int city_id_i_prev = cities_id_path[i_prev];
        int city_id_i = cities_id_path[i];
        trivis::geom::FPoints points_path;
        path_finder.ShortestPathCities(vis, city_id_i_prev, city_id_i, &points_path);
        int n_points_path = static_cast<int>(points_path.size());
        double travel_time = 0.0;
        for (int p_prev = 0, p = 1; p < n_points_path; p_prev = p++) {
            const auto &point_prev_prev = *point_prev_prev_ptr;
            const auto &point_prev = points_path[p_prev];
            const auto &point = points_path[p];
            if (use_ang) {
                double ang = AbsTurningAngle(point_prev_prev, point_prev, point);
                travel_time += ang_coeff * ang;
            }
            auto samples = trivis::geom::SampleSegment2D(point_prev, point, max_sensing_dist, true, true);
            int n_samples = static_cast<int>(samples.size());
            for (int s_prev = 0, s = 1; s < n_samples; s_prev = s++) {
                const auto &sample_prev = samples[s_prev];
                const auto &sample = samples[s];
                if (use_len) {
                    double len = sample_prev.DistanceTo(sample);
                    travel_time += len_coeff * len;
                }
                if (s == n_samples - 1 && p == n_points_path - 1) {
                    break;
                }
                auto vis_region = vis_model.VisibilityRegion(vis, sample);
                if (!vis_region) {
                    LOGF_WRN("Could not compute the visibility region from the sample point " << sample << ".");
                    continue;
                }
                if (vis_model.sample_arc_edges_angle().has_value()) {
                    vis_region->SampleArcEdges(vis_model.sample_arc_edges_angle().value());
                }
                vis_regions.push_back({trivis::utils::ToClipper(vis_region->ToPolygon(), vis.limits())});
                if (fast) {
                    vis_regions_bb.push_back(Clipper2Lib::GetBounds(vis_regions.back()));
                }
                if (debug) {
                    const auto &q = sample;
                    if (s == n_samples - 1) {
                        drawer->DrawPoint(q, 0.5, dr::kColorBlue);
                    } else {
                        drawer->DrawPoint(q, 0.5, dr::kColorLightBlue);
                    }
                    drawer->DrawText("t=" + std::to_string(accum_travel_times.back() + travel_time), q, 0.3, dr::kColorRed);
                }
                accum_travel_times.push_back(accum_travel_times.back() + travel_time);
                travel_time = 0.0;
            }
            point_prev_prev_ptr = &point_prev;
        }
        aux_point = *point_prev_prev_ptr;
        point_prev_prev_ptr = &aux_point;
        vis_regions.push_back(coverage[city_id_i].approx.clippers);
        if (fast) {
            vis_regions_bb.push_back(coverage[city_id_i].approx.bbox);
        }
        if (debug) {
            const auto &q = coverage[city_id_i].orig.seed;
            drawer->DrawPoint(q, 0.6, dr::kColorDeepSkyBlue);
            drawer->DrawText("t=" + std::to_string(accum_travel_times.back() + travel_time), q, 0.3, dr::kColorRed);
        }
        accum_travel_times.push_back(accum_travel_times.back() + travel_time);
    }
    if (travel_time_ptr) {
        *travel_time_ptr = accum_travel_times.back();
    }
    if (debug) {
        drawer->Close();
    }
    if (fast) {
        return SearchCostFast(vis_regions, vis_regions_bb, accum_travel_times, target_regions, remaining_prob_ptr);
    } else {
        return SearchCost(vis_regions, accum_travel_times, target_regions, remaining_prob_ptr);
    }
}

double search::DSearchCost(
    const std::vector<int> &cities_id_path,
    const coverage::Coverage &coverage,
    const coverage::TargetRegions &target_regions,
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double *time_of_travel_ptr,
    double *remaining_weight_ptr
) {
    double cost = 0.0;
    double total_time_of_travel = 0.0;
    auto weight_regions = target_regions.weighted_regions_c();
    std::vector<bool> is_weight_region_empty(weight_regions.size(), false);
    if (!cities_id_path.empty()) {
        // Subtract the first region.
        for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
            auto &weight_region = weight_regions[j];
            const auto &coverage_region = coverage[cities_id_path.front()].approx.clippers;
            weight_region = Clipper2Lib::Difference(weight_region, coverage_region, Clipper2Lib::FillRule::NonZero);
            if (weight_region.empty() || Clipper2Lib::Area(weight_region) <= 0.0) {
                is_weight_region_empty[j] = true;
            }
        }
        // Compute the cost.
        int n_path = static_cast<int>(cities_id_path.size());
        for (int i_prev = 0, i = 1; i < n_path; i_prev = i++) {
            int city_id_i_prev = cities_id_path[i_prev];
            int city_id_i = cities_id_path[i];
            double time_of_travel = path_finder.ShortestPathCities(vis, city_id_i_prev, city_id_i);
            total_time_of_travel += time_of_travel;
            const auto &coverage_region = coverage[city_id_i].approx.clippers;
            double weight = 0.0;
            for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
                if (is_weight_region_empty[j]) {
                    continue;
                }
                const auto &weight_region = weight_regions[j];
                auto intersection = Clipper2Lib::Intersect(weight_region, coverage_region, Clipper2Lib::FillRule::NonZero);
                weight += Clipper2Lib::Area(intersection) * target_regions.weights()[j];
            }
            weight /= target_regions.total_weight_c();
            cost += total_time_of_travel * weight;
            for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
                if (is_weight_region_empty[j]) {
                    continue;
                }
                auto &weight_region = weight_regions[j];
                weight_region = Clipper2Lib::Difference(weight_region, coverage_region, Clipper2Lib::FillRule::NonZero);
                if (weight_region.empty() || Clipper2Lib::Area(weight_region) <= 0.0) {
                    is_weight_region_empty[j] = true;
                }
            }
        }
    }
    // Optionally return the total time of travel.
    if (time_of_travel_ptr) {
        *time_of_travel_ptr = total_time_of_travel;
    }
    // Optionally return the remaining weight.
    if (remaining_weight_ptr) {
        double remaining_weight = 0.0;
        for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
            if (is_weight_region_empty[j]) {
                continue;
            }
            remaining_weight += Clipper2Lib::Area(weight_regions[j]) * target_regions.weights()[j];
        }
        remaining_weight /= target_regions.total_weight_c();
        *remaining_weight_ptr = remaining_weight;
    }
    // Return the cost.
    return cost;
}

double search::DSearchCostFast(
    const std::vector<int> &cities_id_path,
    const coverage::Coverage &coverage,
    const coverage::TargetRegions &target_regions,
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    double *time_of_travel_ptr,
    double *remaining_weight_ptr
) {
    double cost = 0.0;
    double total_time_of_travel = 0.0;
    auto weight_regions = target_regions.weighted_regions_c();
    auto weight_regions_bb = target_regions.weighted_regions_c_bbs();
    std::vector<bool> is_weight_region_empty(weight_regions.size(), false);
    if (!cities_id_path.empty()) {
        // Subtract the first region.
        for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
            auto &weight_region = weight_regions[j];
            auto &bb = weight_regions_bb[j];
            const auto &coverage_region = coverage[cities_id_path.front()].approx.clippers;
            const auto &coverage_bb = coverage[cities_id_path.front()].approx.bbox;
            clipping::FastDifference(weight_region, bb, coverage_region, coverage_bb);
            if (weight_region.empty() || Clipper2Lib::Area(weight_region) <= 0.0) {
                is_weight_region_empty[j] = true;
            }
        }
        // Compute the cost.
        int n_path = static_cast<int>(cities_id_path.size());
        for (int i_prev = 0, i = 1; i < n_path; i_prev = i++) {
            int city_id_i_prev = cities_id_path[i_prev];
            int city_id_i = cities_id_path[i];
            double time_of_travel = path_finder.ShortestPathCities(vis, city_id_i_prev, city_id_i);
            total_time_of_travel += time_of_travel;
            const auto &coverage_region = coverage[city_id_i].approx.clippers;
            const auto &coverage_bb = coverage[city_id_i].approx.bbox;
            double weight = 0.0;
            for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
                if (is_weight_region_empty[j]) {
                    continue;
                }
                const auto &weight_region = weight_regions[j];
                const auto &bb = weight_regions_bb[j];
                auto intersection = clipping::FastIntersection(weight_region, bb, coverage_region, coverage_bb);
                weight += Clipper2Lib::Area(intersection) * target_regions.weights()[j];
            }
            weight /= target_regions.total_weight_c();
            cost += total_time_of_travel * weight;
            for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
                if (is_weight_region_empty[j]) {
                    continue;
                }
                auto &weight_region = weight_regions[j];
                auto &bb = weight_regions_bb[j];
                clipping::FastDifference(weight_region, bb, coverage_region, coverage_bb);
                if (weight_region.empty() || Clipper2Lib::Area(weight_region) <= 0.0) {
                    is_weight_region_empty[j] = true;
                }
            }
        }
    }
    // Optionally return the total time of travel.
    if (time_of_travel_ptr) {
        *time_of_travel_ptr = total_time_of_travel;
    }
    // Optionally return the remaining weight.
    if (remaining_weight_ptr) {
        double remaining_weight = 0.0;
        for (int j = 0; j < target_regions.n_weighted_regions(); ++j) {
            if (is_weight_region_empty[j]) {
                continue;
            }
            remaining_weight += Clipper2Lib::Area(weight_regions[j]) * target_regions.weights()[j];
        }
        remaining_weight /= target_regions.total_weight_c();
        *remaining_weight_ptr = remaining_weight;
    }
    // Return the cost.
    return cost;
}
