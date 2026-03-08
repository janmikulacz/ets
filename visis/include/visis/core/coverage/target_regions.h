/**
 * File:   target_regions.h
 *
 * Date:   17.09.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_COVERAGE_TARGET_REGIONS_H_
#define VISIS_CORE_COVERAGE_TARGET_REGIONS_H_

#include "visis/core/coverage/buckets.h"

namespace visis::core::coverage {

class TargetRegions {
public:

    bool SetMap(trivis::geom::PolyMap map);

    bool SetTargetRegions(
        double min_coverage_ratio,
        std::optional<std::vector<trivis::geom::FPolygons>> target_regions = std::nullopt
    );

    bool SetWeightedRegions(
        bool normalize_weights = true,
        std::optional<std::vector<trivis::geom::FPolygons>> weighted_regions = std::nullopt,
        std::optional<std::vector<double>> weights = std::nullopt
    );

    [[nodiscard]] long ComputeBucketSize(
        std::optional<double> bucket_size = std::nullopt,
        std::optional<double> bucket_ratio = std::nullopt
    ) const;

    bool BucketizeTargetRegions(long bucket_size);

    bool BucketizeWeightedRegions(long bucket_size);

    [[nodiscard]] const auto &map() const { return _map; }

    [[nodiscard]] const auto &map_c() const { return _map_c; }

    [[nodiscard]] const auto &map_c_bb() const { return _map_c_bb; }

    [[nodiscard]] double map_c_area() const { return _map_c_area; }

    [[nodiscard]] bool has_map() const { return _has_map; }

    [[nodiscard]] double min_coverage_ratio() const { return _min_coverage_ratio; }

    [[nodiscard]] const auto &target_regions() const { return _target_regions; }

    [[nodiscard]] const auto &target_regions_c() const { return _target_regions_c; }

    [[nodiscard]] const auto &target_regions_c_bb() const { return _target_regions_c_bb; }

    [[nodiscard]] double target_regions_c_area() const { return _target_regions_c_area; }

    [[nodiscard]] bool has_target_regions() const { return _has_target_regions; }

    [[nodiscard]] int n_weighted_regions() const { return _n_weighted_regions; }

    [[nodiscard]] const auto &weighted_regions() const { return _weighted_regions; }

    [[nodiscard]] const auto &weighted_regions_c() const { return _weighted_regions_c; }

    [[nodiscard]] const auto &weighted_regions_c_bbs() const { return _weighted_regions_c_bbs; }

    [[nodiscard]] const auto &weighted_regions_c_areas() const { return _weighted_regions_c_areas; }

    [[nodiscard]] const auto &weights() const { return _weights; }

    [[nodiscard]] double weights_normalizer_c() const { return _weights_normalizer_c; }

    [[nodiscard]] double total_weight_c() const { return _total_weight_c; }

    [[nodiscard]] bool has_weighted_regions() const { return _has_weighted_regions; }

    [[nodiscard]] const auto &target_buckets() const { return _target_buckets; }

    [[nodiscard]] bool has_target_buckets() const { return _has_target_buckets; }

    [[nodiscard]] const auto &weighted_buckets() const { return _weighted_buckets; }

    [[nodiscard]] bool has_weighted_buckets() const { return _has_weighted_buckets; }

private:

    trivis::geom::PolyMap _map;
    Clipper2Lib::Paths64 _map_c;
    Clipper2Lib::Rect64 _map_c_bb;
    double _map_c_area = 0.0;
    bool _has_map = false;

    double _min_coverage_ratio = 0.0;
    std::vector<trivis::geom::FPolygons> _target_regions;
    Clipper2Lib::Paths64 _target_regions_c;
    Clipper2Lib::Rect64 _target_regions_c_bb;
    double _target_regions_c_area = 0.0;
    bool _has_target_regions = false;

    int _n_weighted_regions = 0;
    std::vector<trivis::geom::FPolygons> _weighted_regions;
    std::vector<Clipper2Lib::Paths64> _weighted_regions_c;
    std::vector<Clipper2Lib::Rect64> _weighted_regions_c_bbs;
    std::vector<double> _weighted_regions_c_areas;
    std::vector<double> _weights;
    double _weights_normalizer_c = 0.0;
    double _total_weight_c = 0.0;
    bool _has_weighted_regions = false;

    Buckets<TargetBucket> _target_buckets;
    bool _has_target_buckets = false;

    Buckets<WeightedBucket> _weighted_buckets;
    bool _has_weighted_buckets = false;

};

}

#endif //VISIS_CORE_COVERAGE_TARGET_REGIONS_H_
