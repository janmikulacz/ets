/**
 * File:   weight_regions.cc
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/search/regions_with_weights.h"

#include "visis/core/clipping/fast_clipping.h"
#include "visis/core/search/voronoi.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::search;

void RegionWithArea::SetRegion(
    Clipper2Lib::Paths64 region
) {
    _bb = Clipper2Lib::GetBounds(region);
    _region = std::move(region);
    _is_area_valid = false;
}

void RegionWithArea::ClipOff(
    const Clipper2Lib::Paths64 &clip,
    const Clipper2Lib::Rect64 &clip_bb
) {
    bool possibly_changed = clipping::FastDifference(_region, _bb, clip, clip_bb);
    if (possibly_changed) {
        _is_area_valid = false;
    }
}

void RegionWithArea::ComputeArea() {
    _area = Clipper2Lib::Area(_region);
    _is_area_valid = true;
}

RegionsWithAreas search::VisibilityRegionsWithAreas(
    const coverage::Coverage &coverage
) {
    int n_regions = static_cast<int>(coverage.size());
    RegionsWithAreas out_regions;
    out_regions.reserve(n_regions);
    for (int i = 0; i < n_regions; ++i) {
        out_regions.emplace_back(coverage[i].orig.seed, Clipper2Lib::Paths64{coverage[i].approx.clipper});
    }
    return out_regions;
}

RegionsWithAreas search::VoronoiRegionsWithAreas(
    RegionsWithAreas visibility_regions,
    const trivis::geom::FLimits &lim,
    const std::optional<double> &inflate_delta
) {
    // Init weight regions as visibility regions.
    int n_regions = static_cast<int>(visibility_regions.size());
    // Create an order based on the area of the regions.
    std::vector<int> ordered_ids(n_regions);
    std::iota(ordered_ids.begin(), ordered_ids.end(), 0);
    std::sort(ordered_ids.begin(), ordered_ids.end(), [&visibility_regions](int i1, int i2) {
        return visibility_regions[i1].area() < visibility_regions[i2].area();
    });
    // Compute the Voronoi weight regions.
    auto out_regions = std::move(visibility_regions);
    for (int i = 0; i < n_regions; ++i) {
        auto &reg_i = out_regions[ordered_ids[i]];
        for (int j = i + 1; j < n_regions; ++j) {
            auto &reg_j = out_regions[ordered_ids[j]];
            auto intersection = clipping::FastIntersection(reg_i.region(), reg_i.bb(), reg_j.region(), reg_j.bb());
            if (intersection.empty()) {
                continue;
            }
            auto intersection_bb = Clipper2Lib::GetBounds(intersection);
            auto voronoi_polygons = trivis::utils::ToClipper(search::VoronoiDiagram({reg_i.seed(), reg_j.seed()}, lim), lim);
            auto voronoi_intersection_i = clipping::FastIntersection({voronoi_polygons[0]}, Clipper2Lib::GetBounds(voronoi_polygons[0]), intersection, intersection_bb);
            auto voronoi_intersection_j = clipping::FastIntersection({voronoi_polygons[1]}, Clipper2Lib::GetBounds(voronoi_polygons[1]), intersection, intersection_bb);
            reg_i.ClipOff(voronoi_intersection_j, Clipper2Lib::GetBounds(voronoi_intersection_j));
            reg_j.ClipOff(voronoi_intersection_i, Clipper2Lib::GetBounds(voronoi_intersection_i));
        }
    }
    if (inflate_delta.has_value()) {
        // Remove artefacts.
        auto delta = static_cast<double>(trivis::utils::ToClipper(inflate_delta.value(), lim));
        for (int i = 0; i < n_regions; ++i) {
            auto &reg_i = out_regions[i];
            auto new_region = Clipper2Lib::Union(reg_i.region(), Clipper2Lib::FillRule::NonZero);
            reg_i.SetRegion(Clipper2Lib::InflatePaths(new_region, delta, Clipper2Lib::JoinType::Miter, Clipper2Lib::EndType::Polygon));
        }
    }
    return out_regions;
}

RegionsWithAreas search::DisjointRegionsWithWeights(
    const std::vector<int> &ordered_ids,
    RegionsWithAreas visibility_regions,
    const trivis::geom::FLimits &lim,
    const std::optional<double> &inflate_delta
) {
    int n_regions = static_cast<int>(visibility_regions.size());
    assert(n_regions == static_cast<int>(ordered_ids.size()));
    auto out_regions = std::move(visibility_regions);
    for (int i = 0; i < n_regions; ++i) {
        const auto &reg_i = out_regions[ordered_ids[i]];
        for (int j = i + 1; j < n_regions; ++j) {
            auto &reg_j = out_regions[ordered_ids[j]];
            reg_j.ClipOff(reg_i.region(), reg_i.bb());
        }
    }
    if (inflate_delta.has_value()) {
        // Remove artefacts.
        auto delta = static_cast<double>(trivis::utils::ToClipper(inflate_delta.value(), lim));
        for (int i = 0; i < n_regions; ++i) {
            auto &reg_i = out_regions[i];
            auto new_region = Clipper2Lib::Union(reg_i.region(), Clipper2Lib::FillRule::NonZero);
            reg_i.SetRegion(Clipper2Lib::InflatePaths(new_region, delta, Clipper2Lib::JoinType::Miter, Clipper2Lib::EndType::Polygon));
        }
    }
    for (int i = 0; i < n_regions; ++i) {
        out_regions[i].ComputeArea();
    }
    return out_regions;
}

RegionsWithAreas search::FairSplitDisjointRegionsWithWeights(
    const std::vector<int> &ordered_ids,
    RegionsWithAreas visibility_regions,
    const trivis::geom::FLimits &lim,
    const std::optional<double> &inflate_delta
) {
    int n_regions = static_cast<int>(visibility_regions.size());
    assert(n_regions == static_cast<int>(ordered_ids.size()));
    std::vector<bool> is_tabu(n_regions, false);
    auto out_regions = std::move(visibility_regions);
    // Compute the Voronoi weight regions.
    for (int i = 0; i < n_regions; ++i) {
        auto &reg_i = out_regions[ordered_ids[i]];
        for (int j = i + 1; j < n_regions; ++j) {
            auto &reg_j = out_regions[ordered_ids[j]];
            auto intersection = clipping::FastIntersection(reg_i.region(), reg_i.bb(), reg_j.region(), reg_j.bb());
            if (intersection.empty()) {
                continue;
            }
            auto intersection_bb = Clipper2Lib::GetBounds(intersection);
            auto voronoi_polygons = trivis::utils::ToClipper(search::VoronoiDiagram({reg_i.seed(), reg_j.seed()}, lim), lim);
            auto voronoi_intersection_i = clipping::FastIntersection({voronoi_polygons[0]}, Clipper2Lib::GetBounds(voronoi_polygons[0]), intersection, intersection_bb);
            auto voronoi_intersection_j = clipping::FastIntersection({voronoi_polygons[1]}, Clipper2Lib::GetBounds(voronoi_polygons[1]), intersection, intersection_bb);
            reg_i.ClipOff(voronoi_intersection_j, Clipper2Lib::GetBounds(voronoi_intersection_j));
            reg_j.ClipOff(voronoi_intersection_i, Clipper2Lib::GetBounds(voronoi_intersection_i));
        }
    }
    if (inflate_delta.has_value()) {
        // Remove artefacts.
        auto delta = static_cast<double>(trivis::utils::ToClipper(inflate_delta.value(), lim));
        for (int i = 0; i < n_regions; ++i) {
            auto &reg_i = out_regions[i];
            auto new_region = Clipper2Lib::Union(reg_i.region(), Clipper2Lib::FillRule::NonZero);
            reg_i.SetRegion(Clipper2Lib::InflatePaths(new_region, delta, Clipper2Lib::JoinType::Miter, Clipper2Lib::EndType::Polygon));
        }
    }
    for (int i = 0; i < n_regions; ++i) {
        out_regions[i].ComputeArea();
    }
    return out_regions;
}

RegionWithWeight::RegionWithWeight(
    const RegionWithArea &region,
    const coverage::TargetRegions &target_regions
) {
    for (int i = 0; i < target_regions.n_weighted_regions(); ++i) {
        const auto &weighted_target_region = target_regions.weighted_regions_c()[i];
        const auto &weighted_target_region_bb = target_regions.weighted_regions_c_bbs()[i];
        auto intersection = clipping::FastIntersection(region.region(), region.bb(), weighted_target_region, weighted_target_region_bb);
        if (intersection.empty()) {
            continue;
        }
        double weight = target_regions.weights()[i];
        _regions.emplace_back(region.seed(), std::move(intersection));
        _weights.push_back(weight);
    }
}

void RegionWithWeight::ClipOff(
    const RegionsWithAreas &clip
) {
    for (auto &region: _regions) {
        for (const auto &clip_region: clip) {
            region.ClipOff(clip_region.region(), clip_region.bb());
        }
        if (!region.is_area_valid()) {
            _is_weight_valid = false;
        }
    }
}

void RegionWithWeight::ClipOff(
    const Clipper2Lib::Paths64 &clip,
    const Clipper2Lib::Rect64 &clip_bb
) {
    for (auto &region: _regions) {
        region.ClipOff(clip, clip_bb);
        if (!region.is_area_valid()) {
            _is_weight_valid = false;
        }
    }
}

void RegionWithWeight::RemoveEmptyRegions(
    double remove_area
) {
    std::vector<int> to_remove;
    for (int i = 0; i < static_cast<int>(_regions.size()); ++i) {
        auto &region = _regions[i];
        if (region.region().empty()) {
            to_remove.push_back(i);
            continue;
        }
        if (!region.is_area_valid()) {
            region.ComputeArea();
        }
        if (region.area() <= remove_area) {
            to_remove.push_back(i);
        }
    }
    if (!to_remove.empty()) {
        _is_weight_valid = false;
    }
    for (int i = static_cast<int>(to_remove.size()) - 1; i >= 0; --i) {
        _regions.erase(_regions.begin() + to_remove[i]);
        _weights.erase(_weights.begin() + to_remove[i]);
    }
}

void RegionWithWeight::ComputeWeight() {
    _weight = 0.0;
    for (int i = 0; i < static_cast<int>(_regions.size()); ++i) {
        auto &region = _regions[i];
        if (!region.is_area_valid()) {
            region.ComputeArea();
        }
        _weight += _weights[i] * region.area();
    }
    _is_weight_valid = true;
}

RegionsWithWeights::RegionsWithWeights(
    const RegionsWithAreas &regions,
    const coverage::TargetRegions &target_regions
) : _ids(regions.size()) {
    std::iota(_ids.begin(), _ids.end(), 0);
    _regions.reserve(regions.size());
    for (const auto &region: regions) {
        _regions.emplace_back(region, target_regions);
        _regions.back().RemoveEmptyRegions();
        _regions.back().ComputeWeight();
    }
}

void RegionsWithWeights::AddDepot(
    int depot_id
) {
    _ids.insert(_ids.begin(), depot_id);
    auto depot_region = RegionWithWeight{};
    depot_region.ComputeWeight();
    assert(depot_region.weight() == 0.0);
    _regions.insert(_regions.begin(), depot_region);
}

std::vector<int> RegionsWithWeights::ClipOff(
    const std::vector<int> &clip_indices,
    const Clipper2Lib::Paths64 &clip_region,
    const Clipper2Lib::Rect64 &clip_bb,
    bool remove_empty
) {
    std::vector<bool> will_be_removed(_regions.size(), false);
    for (int idx: clip_indices) {
        will_be_removed[idx] = true;
    }
    std::vector<int> to_remove;
    for (int idx = 0; idx < static_cast<int>(_regions.size()); ++idx) {
        if (will_be_removed[idx]) {
            to_remove.push_back(idx);
            continue;
        }
        auto &region = _regions[idx];
        region.ClipOff(clip_region, clip_bb);
        if (region.is_weight_valid()) {
            continue;
        }
        region.RemoveEmptyRegions();
        if (remove_empty && region.regions().empty()) {
            to_remove.push_back(idx);
        }
        region.ComputeWeight();
    }
    for (int i = static_cast<int>(to_remove.size()) - 1; i >= 0; --i) {
        _regions.erase(_regions.begin() + to_remove[i]);
        _ids.erase(_ids.begin() + to_remove[i]);
    }
    return to_remove;
}

void RegionsWithWeights::ClipOffFromOthers(
    int id,
    const std::vector<bool> &is_tabu
) {
    const auto &clip = _regions[id].regions();
    for (int idx = 0; idx < static_cast<int>(_regions.size()); ++idx) {
        if (idx == id || is_tabu[idx]) {
            continue;
        }
        auto &region = _regions[idx];
        region.ClipOff(clip);
        if (region.is_weight_valid()) {
            continue;
        }
        region.RemoveEmptyRegions();
        region.ComputeWeight();
    }
}

std::vector<int> search::DisjointMaxWeightOrder(
    RegionsWithWeights regions_with_weights
) {
    int n = static_cast<int>(regions_with_weights.ids().size());
    std::vector<int> ordered_ids(n);
    std::vector<bool> is_tabu(n, false);
    for (int i = 0; i < n; ++i) {
        double max_weight = -std::numeric_limits<double>::infinity();
        int max_id = -1;
        for (int j = 0; j < n; ++j) {
            if (is_tabu[j]) {
                continue;
            }
            double weight = regions_with_weights.regions()[j].weight();
            if (weight > max_weight) {
                max_weight = weight;
                max_id = j;
            }
        }
        is_tabu[max_id] = true;
        regions_with_weights.ClipOffFromOthers(max_id, is_tabu);
        ordered_ids[i] = max_id;
    }
    return ordered_ids;
}