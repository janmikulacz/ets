/**
 * File:   buckets.cc
 *
 * Date:   21.09.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/coverage/buckets.h"

#include "visis/log/log.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::coverage;

std::pair<bool, bool> RegionWithInfo::ClipOff(const RegionWithInfo &clip) {
    if (!clip.bb().Intersects(_bb)) {
        return {false, false};
    }
    auto bb_intersection1 = Clipper2Lib::RectClip(_bb, clip.get());
    if (bb_intersection1.empty()) {
        return {false, false};
    }
    auto bb_intersection1_bb = Clipper2Lib::GetBounds(bb_intersection1);
    auto bb_intersection2 = Clipper2Lib::RectClip(bb_intersection1_bb, _region);
    if (bb_intersection2.empty()) {
        return {false, false};
    }
    Clipper2Lib::Paths64 diff = Clipper2Lib::Difference(_region, bb_intersection1, Clipper2Lib::FillRule::NonZero);
    if (diff.empty()) {
        *this = RegionWithInfo();
        return {true, true};
    }
    auto diff_with_info = RegionWithInfo(std::move(diff));
    if (diff_with_info.area() <= 0.0) {
        *this = RegionWithInfo();
        return {true, true};
    }
    bool changed = (diff_with_info.area() != _area);
    *this = std::move(diff_with_info);
    return {changed, false};
}

bool TargetCoverageBucket::AddRegion(
    int region_id,
    const RegionWithInfo &region,
    const TargetBucket &target_bucket
) {
    const auto &bucket_region = target_bucket.region();
    auto bb_intersection = Clipper2Lib::RectClip(bucket_region.bb(), region.get());
    if (bb_intersection.empty()) {
        return false;
    }
    auto bb_intersection2 = Clipper2Lib::RectClip(region.bb(), bucket_region.get());
    if (bb_intersection2.empty()) {
        return false;
    }
    auto intersection = Clipper2Lib::Intersect(bb_intersection, bb_intersection2, Clipper2Lib::FillRule::NonZero);
    if (intersection.empty()) {
        return false;
    }
    auto intersection_with_info = RegionWithInfo(std::move(intersection));
    if (intersection_with_info.area() <= 0.0) {
        return false;
    }
    _regions.emplace(region_id, std::move(intersection_with_info));
    return true;
}

std::pair<std::vector<int>, std::vector<int>> TargetCoverageBucket::ClipOff(int region_id) {
    const auto region_it = _regions.find(region_id);
    if (region_it == _regions.end()) {
        // Region not found.
        return {};
    }
    const auto &region = region_it->second;
    std::vector<int> changed_ids;
    std::vector<int> removed_ids;
    for (auto &[region_other_id, region_other]: _regions) {
        if (region_other_id == region_id) {
            removed_ids.push_back(region_other_id);
            continue;
        }
        auto [changed, reduced_to_empty] = region_other.ClipOff(region);
        if (changed) {
            changed_ids.push_back(region_other_id);
        }
        if (reduced_to_empty) {
            removed_ids.push_back(region_other_id);
        }
    }
    for (int removed_id: removed_ids) {
        _regions.erase(removed_id);
    }
    return {changed_ids, removed_ids};
}

bool WeightedCoverageBucket::AddRegion(
    int region_id,
    const RegionWithInfo &region,
    const WeightedBucket &weighted_bucket
) {
    std::unordered_map<int, WeightedRegion> sub_regions;
    for (int sub_region_id = 0; sub_region_id < weighted_bucket.regions().size(); ++sub_region_id) {
        const auto &bucket_weighted_region = weighted_bucket.regions()[sub_region_id];
        const auto &weight = bucket_weighted_region.weight();
        const auto &bucket_region = bucket_weighted_region.region();
        auto bb_intersection = Clipper2Lib::RectClip(bucket_region.bb(), region.get());
        if (bb_intersection.empty()) {
            continue;
        }
        auto bb_intersection2 = Clipper2Lib::RectClip(region.bb(), bucket_region.get());
        if (bb_intersection2.empty()) {
            continue;
        }
        auto intersection = Clipper2Lib::Intersect(bb_intersection, bb_intersection2, Clipper2Lib::FillRule::NonZero);
        if (intersection.empty()) {
            continue;
        }
        auto intersection_with_info = RegionWithInfo(std::move(intersection));
        if (intersection_with_info.area() <= 0.0) {
            continue;
        }
        sub_regions.emplace(sub_region_id, WeightedRegion(weight, std::move(intersection_with_info)));
    }
    if (sub_regions.empty()) {
        return false;
    }
    _regions.emplace(region_id, std::move(sub_regions));
    return true;
}

std::pair<std::vector<int>, std::vector<int>> WeightedCoverageBucket::ClipOff(int region_id) {
    const auto region_it = _regions.find(region_id);
    if (region_it == _regions.end()) {
        // Region not found.
        return {};
    }
    std::vector<int> removed_ids;
    std::vector<int> changed_ids;
    for (auto &[region_other_id, region_other]: _regions) {
        if (region_other_id == region_id) {
            removed_ids.push_back(region_other_id);
            continue;
        }
        bool region_other_changed = false;
        std::vector<int> removed_sub_ids;
        for (const auto &[sub_region_id, sub_region]: region_it->second) {
            auto sub_region_other_it = region_other.find(sub_region_id);
            if (sub_region_other_it == region_other.end()) {
                continue;
            }
            auto [changed, reduced_to_empty] = sub_region_other_it->second.ClipOff(sub_region.region());
            if (changed) {
                region_other_changed = true;
            }
            if (reduced_to_empty) {
                removed_sub_ids.push_back(sub_region_id);
            }
        }
        for (int sub_id: removed_sub_ids) {
            region_other.erase(sub_id);
        }
        if (region_other_changed) {
            changed_ids.push_back(region_other_id);
        }
        if (region_other.empty()) {
            removed_ids.push_back(region_other_id);
        }
    }
    for (int removed_id: removed_ids) {
        _regions.erase(removed_id);
    }
    return {changed_ids, removed_ids};
}

double coverage::TotalArea(
    const CoverageRegionInfo &region_info,
    const Buckets <TargetCoverageBucket> &coverage_buckets
) {
    double area = 0.0;
    for (int bucket_id: region_info.bucket_ids) {
        const auto &bucket = coverage_buckets[bucket_id];
        auto it = bucket.regions().find(region_info.id);
        if (it == bucket.regions().end()) {
            LOGF_WRN("Region " << region_info.id << " was not found in bucket " << bucket_id << ". This should not happen.");
            continue;
        }
        area += it->second.area();
    }
    return area;
}

double coverage::TotalWeight(
    const CoverageRegionInfo &region_info,
    const Buckets <WeightedCoverageBucket> &coverage_buckets
) {
    double weight = 0.0;
    for (int bucket_id: region_info.bucket_ids) {
        const auto &bucket = coverage_buckets[bucket_id];
        auto it = bucket.regions().find(region_info.id);
        if (it == bucket.regions().end()) {
            LOGF_WRN("Region " << region_info.id << " was not found in bucket " << bucket_id << ". This should not happen.");
            continue;
        }
        for (const auto &[subregion_id, subregion]: it->second) {
            weight += subregion.weight() * subregion.region().area();
        }
    }
    return weight;
}
