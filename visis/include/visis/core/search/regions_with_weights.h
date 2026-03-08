/**
 * File:   weight_regions.h
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_SEARCH_WEIGHT_REGIONS_H_
#define VISIS_CORE_SEARCH_WEIGHT_REGIONS_H_

#include <utility>

#include "visis/core/coverage/coverage.h"
#include "visis/core/coverage/target_regions.h"

namespace visis::core::search {

class RegionWithArea {
public:
    RegionWithArea(trivis::geom::FPoint seed, Clipper2Lib::Paths64 region)
        : _seed(std::move(seed)), _bb(Clipper2Lib::GetBounds(region)), _region(std::move(region)) {}
    RegionWithArea(const RegionWithArea &) = default;
    RegionWithArea(RegionWithArea &&) = default;
    RegionWithArea &operator=(const RegionWithArea &) = default;
    RegionWithArea &operator=(RegionWithArea &&) = default;
    ~RegionWithArea() = default;
    void SetRegion(Clipper2Lib::Paths64 region);
    void ClipOff(const Clipper2Lib::Paths64 &clip, const Clipper2Lib::Rect64 &clip_bb);
    void ComputeArea();
    [[nodiscard]] bool is_area_valid() const { return _is_area_valid; }
    [[nodiscard]] double area() const { return _area; }
    [[nodiscard]] const auto &seed() const { return _seed; }
    [[nodiscard]] const auto &bb() const { return _bb; }
    [[nodiscard]] const auto &region() const { return _region; }
private:
    bool _is_area_valid = false;
    double _area = std::numeric_limits<double>::quiet_NaN();
    trivis::geom::FPoint _seed;
    Clipper2Lib::Rect64 _bb;
    Clipper2Lib::Paths64 _region;
};

using RegionsWithAreas = std::vector<RegionWithArea>;

RegionsWithAreas VisibilityRegionsWithAreas(
    const coverage::Coverage &coverage
);

RegionsWithAreas VoronoiRegionsWithAreas(
    RegionsWithAreas visibility_regions,
    const trivis::geom::FLimits &lim,
    const std::optional<double> &inflate_delta
);

RegionsWithAreas DisjointRegionsWithWeights(
    const std::vector<int> &ordered_ids,
    RegionsWithAreas visibility_regions,
    const trivis::geom::FLimits &lim,
    const std::optional<double> &inflate_delta
);

RegionsWithAreas FairSplitDisjointRegionsWithWeights(
    const std::vector<int> &ordered_ids,
    RegionsWithAreas visibility_regions,
    const trivis::geom::FLimits &lim,
    const std::optional<double> &inflate_delta
);

class RegionWithWeight {
public:
    RegionWithWeight() = default;
    RegionWithWeight(const RegionWithArea &region, const coverage::TargetRegions &target_regions);
    RegionWithWeight(const RegionWithWeight &) = default;
    RegionWithWeight(RegionWithWeight &&) = default;
    RegionWithWeight &operator=(const RegionWithWeight &) = default;
    RegionWithWeight &operator=(RegionWithWeight &&) = default;
    ~RegionWithWeight() = default;
    void ClipOff(const RegionsWithAreas &clip);
    void ClipOff(const Clipper2Lib::Paths64 &clip, const Clipper2Lib::Rect64 &clip_bb);
    void RemoveEmptyRegions(double remove_area = 0.0);
    void ComputeWeight();
    [[nodiscard]] bool is_weight_valid() const { return _is_weight_valid; }
    [[nodiscard]] double weight() const { return _weight; }
    [[nodiscard]] const auto &regions() const { return _regions; }
    [[nodiscard]] const auto &weights() const { return _weights; }
private:
    bool _is_weight_valid = false;
    double _weight = std::numeric_limits<double>::quiet_NaN();
    std::vector<RegionWithArea> _regions;
    std::vector<double> _weights;
};

class RegionsWithWeights {
public:
    RegionsWithWeights(const RegionsWithAreas &regions, const coverage::TargetRegions &target_regions);
    RegionsWithWeights(const RegionsWithWeights &) = default;
    RegionsWithWeights(RegionsWithWeights &&) = default;
    RegionsWithWeights &operator=(const RegionsWithWeights &) = default;
    RegionsWithWeights &operator=(RegionsWithWeights &&) = default;
    ~RegionsWithWeights() = default;
    void AddDepot(int depot_id);
    std::vector<int> ClipOff(const std::vector<int> &clip_indices, const Clipper2Lib::Paths64 &clip_region, const Clipper2Lib::Rect64 &clip_bb, bool remove_empty);
    void ClipOffFromOthers(int id, const std::vector<bool> &is_tabu);
    [[nodiscard]] const auto &ids() const { return _ids; }
    [[nodiscard]] const auto &regions() const { return _regions; }
private:
    std::vector<int> _ids;
    std::vector<RegionWithWeight> _regions;
};

std::vector<int> DisjointMaxWeightOrder(
    RegionsWithWeights regions_with_weights
);

}

#endif //VISIS_CORE_SEARCH_WEIGHT_REGIONS_H_
