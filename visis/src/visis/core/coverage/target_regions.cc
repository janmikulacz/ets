/**
 * File:   target_regions.cc
 *
 * Date:   17.09.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/coverage/target_regions.h"

#include "visis/log/log.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::coverage;

bool TargetRegions::SetMap(
    trivis::geom::PolyMap map
) {
    _map = std::move(map);
    _map_c = trivis::utils::ToClipper(_map);
    _map_c_bb = Clipper2Lib::GetBounds(_map_c);
    _map_c_area = Clipper2Lib::Area(_map_c);
    _has_map = true;
    return true;
}

bool TargetRegions::SetTargetRegions(
    double min_coverage_ratio,
    std::optional<std::vector<trivis::geom::FPolygons>> target_regions
) {
    if (!_has_map) {
        LOGF_ERR("Cannot set target regions without a map.");
        return false;
    }
    Clipper2Lib::Clipper64 clipper;
    std::vector<trivis::geom::FPolygons> target_regions_processed;
    if (target_regions.has_value()) {
        // Ensure that the target regions are subset of the map.
        for (const auto &region: target_regions.value()) {
            clipper.AddSubject(trivis::utils::ToClipper(region, _map.limits()));
            clipper.AddClip(_map_c);
            Clipper2Lib::Paths64 region_c;
            clipper.Execute(Clipper2Lib::ClipType::Intersection, Clipper2Lib::FillRule::NonZero, region_c);
            clipper.Clear();
            if (!region_c.empty()) {
                target_regions_processed.push_back(trivis::utils::FromClipper(region_c, _map.limits()));
            }
        }
    } else {
        // Set target regions to the map itself.
        trivis::geom::FPolygons reg;
        reg.push_back(_map.border());
        for (const auto &hole: _map.holes()) {
            reg.push_back(hole);
        }
        target_regions_processed.push_back(std::move(reg));
    }
    // Unionize the target regions.
    Clipper2Lib::Paths64 target_regions_processed_c;
    for (const auto &region: target_regions_processed) {
        clipper.AddSubject(trivis::utils::ToClipper(region, _map.limits()));
    }
    clipper.Execute(Clipper2Lib::ClipType::Union, Clipper2Lib::FillRule::NonZero, target_regions_processed_c);
    clipper.Clear();
    // Set the target regions.
    _min_coverage_ratio = min_coverage_ratio;
    _target_regions = std::move(target_regions_processed);
    _target_regions_c = std::move(target_regions_processed_c);
    _target_regions_c_bb = Clipper2Lib::GetBounds(_target_regions_c);
    _target_regions_c_area = Clipper2Lib::Area(_target_regions_c);
    _has_target_regions = true;
    return true;
}

bool TargetRegions::SetWeightedRegions(
    bool normalize_weights,
    std::optional<std::vector<trivis::geom::FPolygons>> weighted_regions,
    std::optional<std::vector<double>> weights
) {
    if (!_has_target_regions) {
        LOGF_ERR("Cannot set weighted regions without target regions.");
        return false;
    }
    if (weighted_regions.has_value() != weights.has_value()) {
        LOGF_ERR("Weighted regions and weights must be set together.");
        return false;
    }
    if (weighted_regions.has_value() && weighted_regions.value().size() != weights.value().size()) {
        LOGF_ERR("Weighted regions and weights must have the same size.");
        return false;
    }
    Clipper2Lib::Clipper64 clipper;
    std::vector<trivis::geom::FPolygons> weighted_regions_processed;
    std::vector<double> weights_processed;
    if (weighted_regions.has_value()) {
        // Ensure that the weighted regions are subset of the target regions.
        for (int i = 0; i < weighted_regions.value().size(); ++i) {
            const auto &region = weighted_regions.value()[i];
            clipper.AddSubject(trivis::utils::ToClipper(region, _map.limits()));
            clipper.AddClip(_target_regions_c);
            Clipper2Lib::Paths64 region_c;
            clipper.Execute(Clipper2Lib::ClipType::Intersection, Clipper2Lib::FillRule::NonZero, region_c);
            clipper.Clear();
            if (!region_c.empty()) {
                weighted_regions_processed.push_back(trivis::utils::FromClipper(region_c, _map.limits()));
                weights_processed.push_back(weights.value()[i]);
            }
        }
    } else {
        // Set weighted regions to the target regions.
        weighted_regions_processed = _target_regions;
        weights_processed = std::vector<double>(weighted_regions_processed.size(), 1.0);
    }
    // Unionize the weighted regions.
    std::vector<Clipper2Lib::Paths64> weighted_regions_processed_c;
    weighted_regions_processed.reserve(weighted_regions_processed.size());
    std::vector<Clipper2Lib::Rect64> weighted_regions_processed_c_bbs;
    weighted_regions_processed.reserve(weighted_regions_processed.size());
    std::vector<double> weighted_regions_processed_c_areas;
    weighted_regions_processed.reserve(weighted_regions_processed.size());
    for (const auto &region: weighted_regions_processed) {
        clipper.AddSubject(trivis::utils::ToClipper(region, _map.limits()));
        Clipper2Lib::Paths64 region_c;
        clipper.Execute(Clipper2Lib::ClipType::Union, Clipper2Lib::FillRule::NonZero, region_c);
        clipper.Clear();
        weighted_regions_processed_c_bbs.push_back(Clipper2Lib::GetBounds(region_c));
        weighted_regions_processed_c_areas.push_back(Clipper2Lib::Area(region_c));
        weighted_regions_processed_c.push_back(std::move(region_c));
    }
    // Set the weighted regions.
    _n_weighted_regions = static_cast<int>(weighted_regions_processed.size());
    _weighted_regions = std::move(weighted_regions_processed);
    _weighted_regions_c = std::move(weighted_regions_processed_c);
    _weighted_regions_c_bbs = std::move(weighted_regions_processed_c_bbs);
    _weighted_regions_c_areas = std::move(weighted_regions_processed_c_areas);
    _weights = std::move(weights_processed);
    _total_weight_c = 0.0;
    for (int i = 0; i < _n_weighted_regions; ++i) {
        _total_weight_c += _weights[i] * _weighted_regions_c_areas[i];
    }
    if (normalize_weights) {
        _weights_normalizer_c = _total_weight_c;
        for (int i = 0; i < _n_weighted_regions; ++i) {
            _weights[i] /= _weights_normalizer_c;
        }
        _total_weight_c = 1.0;
    } else {
        _weights_normalizer_c = 1.0;
    }
    _has_weighted_regions = true;
    return true;
}

long TargetRegions::ComputeBucketSize(
    std::optional<double> bucket_size,
    std::optional<double> bucket_ratio
) const {
    if (!_has_map) {
        LOGF_ERR("Cannot compute bucket size without a map.");
        return -1;
    }
    if (bucket_size.has_value() == bucket_ratio.has_value()) {
        LOGF_ERR("Either bucket size or bucket ratio must be set.");
        return -1;
    }
    if (bucket_size.has_value()) {
        return trivis::utils::ToClipper(bucket_size.value(), _map.limits());
    }
    if (bucket_ratio.value() <= 0.0 || bucket_ratio.value() > 1.0) {
        LOGF_ERR("Bucket ratio must be in the range (0, 1].");
        return -1;
    }
    return static_cast<long>(std::ceil(static_cast<double>(std::max(_map_c_bb.Width(), _map_c_bb.Height())) * bucket_ratio.value()));
}

bool TargetRegions::BucketizeTargetRegions(
    long bucket_size
) {
    if (bucket_size <= 0) {
        LOGF_ERR("Bucket size must be positive.");
        return false;
    }
    if (!_has_target_regions) {
        LOGF_ERR("Cannot bucketize target regions without target regions.");
        return false;
    }

    _target_buckets = Buckets<TargetBucket>(bucket_size, _map_c_bb);
    for (int id: _target_buckets.GetBucketIDsFromRect(_target_regions_c_bb)) {
        auto &bucket = _target_buckets[id];
        auto intersection = Clipper2Lib::RectClip(bucket.rect(), _target_regions_c);
        if (intersection.empty()) {
            continue;
        }
        bucket.SetRegion(RegionWithInfo(std::move(intersection)));
    }
    _has_target_buckets = true;
    return true;
}

bool TargetRegions::BucketizeWeightedRegions(
    long bucket_size
) {
    if (bucket_size <= 0) {
        LOGF_ERR("Bucket size must be positive.");
        return false;
    }
    if (!_has_weighted_regions) {
        LOGF_ERR("Cannot bucketize weighted regions without weighted regions.");
        return false;
    }
    _weighted_buckets = Buckets<WeightedBucket>(bucket_size, _map_c_bb);
    for (int i = 0; i < _n_weighted_regions; ++i) {
        const auto &weighted_region = _weighted_regions_c[i];
        double weight = _weights[i];
        for (int id: _weighted_buckets.GetBucketIDsFromRect(_weighted_regions_c_bbs[i])) {
            auto &bucket = _weighted_buckets[id];
            auto intersection = Clipper2Lib::RectClip(bucket.rect(), weighted_region);
            if (intersection.empty()) {
                continue;
            }
            bucket.AddRegion(WeightedRegion(weight, RegionWithInfo(std::move(intersection))));
        }
    }
    _has_weighted_buckets = true;
    return true;
}
