/**
 * File:   buckets.h
 *
 * Date:   21.09.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_COVERAGE_BUCKETS_H_
#define VISIS_CORE_COVERAGE_BUCKETS_H_

#include <unordered_set>

#include "visis/core/coverage/coverage.h"

namespace visis::core::coverage {

template<typename BucketType>
class Buckets {

public:

    Buckets() = default;

    Buckets(
        long bucket_size,
        const Clipper2Lib::Rect64 &lim
    ) : _bucket_size(bucket_size),
        _lim(lim) {
        _max_row = static_cast<int>(lim.Width() / bucket_size);
        if (lim.Width() % bucket_size != 0) {
            _max_row += 1;
        }
        _max_col = static_cast<int>(lim.Height() / bucket_size);
        if (lim.Height() % bucket_size != 0) {
            _max_col += 1;
        }
        _buckets.resize(_max_row * _max_col);
        for (int row = 0; row < _max_row; ++row) {
            for (int col = 0; col < _max_col; ++col) {
                int id = GetBucketIDFromRowCol(row, col);
                Clipper2Lib::Rect64 rect(lim.left + row * bucket_size, lim.top + col * bucket_size, lim.left + (row + 1) * bucket_size, lim.top + (col + 1) * bucket_size);
                _buckets[id] = BucketType{id, row, col, rect};
            }
        }
    }

    [[nodiscard]] int GetBucketIDFromRowCol(int row, int col) const {
        return row * _max_col + col;
    }

    [[nodiscard]] std::pair<int, int> GetBucketRowColFromID(int id) const {
        return {id / _max_col, id % _max_col};
    }

    [[nodiscard]] std::pair<int, int> GetBucketRowColFromXY(int x, int y) const {
        int row = static_cast<int>(x / _bucket_size);
        int col = static_cast<int>(y / _bucket_size);
        return {std::max(0, std::min(row, _max_row - 1)), std::max(0, std::min(col, _max_col - 1))};
    }

    [[nodiscard]] int GetBucketIDFromXY(int x, int y) const {
        auto [row, col] = GetBucketRowColFromXY(x, y);
        return GetBucketIDFromRowCol(row, col);
    }

    [[nodiscard]] std::vector<int> GetBucketIDsFromRect(const Clipper2Lib::Rect64 &rect) const {
        std::vector<int> ids;
        auto [row1, col1] = GetBucketRowColFromXY(rect.left, rect.top);
        auto [row2, col2] = GetBucketRowColFromXY(rect.right, rect.bottom);
        for (int row = row1; row <= row2; ++row) {
            for (int col = col1; col <= col2; ++col) {
                ids.push_back(GetBucketIDFromRowCol(row, col));
            }
        }
        return ids;
    }

    [[nodiscard]] int max_row() const { return _max_row; }

    [[nodiscard]] int max_col() const { return _max_col; }

    [[nodiscard]] long bucket_size() const { return _bucket_size; }

    [[nodiscard]] const Clipper2Lib::Rect64 &lim() const { return _lim; }

    [[nodiscard]] const auto &get_const() const { return _buckets; }

    [[nodiscard]] auto &get() { return _buckets; }

    [[nodiscard]] const BucketType &operator[](int id) const { return _buckets[id]; }

    [[nodiscard]] BucketType &operator[](int id) { return _buckets[id]; }

    [[nodiscard]] auto begin() { return _buckets.begin(); }

    [[nodiscard]] auto end() { return _buckets.end(); }

    [[nodiscard]] auto begin() const { return _buckets.begin(); }

    [[nodiscard]] auto end() const { return _buckets.end(); }

    [[nodiscard]] auto size() const { return _buckets.size(); }

    [[nodiscard]] bool empty() const { return _buckets.empty(); }

private:

    int _max_row = -1;
    int _max_col = -1;
    long _bucket_size = -1;
    Clipper2Lib::Rect64 _lim;
    std::vector <BucketType> _buckets;

};

class Bucket {
public:
    Bucket() = default;

    Bucket(int id, int row, int col, Clipper2Lib::Rect64 rect) : _id(id), _row(row), _col(col), _rect(rect) {}

    [[nodiscard]] int id() const { return _id; }

    [[nodiscard]] int row() const { return _row; }

    [[nodiscard]] int col() const { return _col; }

    [[nodiscard]] const Clipper2Lib::Rect64 &rect() const { return _rect; }

private:
    int _id = -1;
    int _row = -1;
    int _col = -1;
    Clipper2Lib::Rect64 _rect;
};

class RegionWithInfo {
public:
    RegionWithInfo() = default;

    explicit RegionWithInfo(Clipper2Lib::Paths64 region) : _area(Clipper2Lib::Area(region)), _bb(Clipper2Lib::GetBounds(region)), _region(std::move(region)) {}

    std::pair<bool, bool> ClipOff(const RegionWithInfo &clip);

    [[nodiscard]] double area() const { return _area; }

    [[nodiscard]] const auto &bb() const { return _bb; }

    [[nodiscard]] const auto &get() const { return _region; }

private:
    double _area = 0.0;
    Clipper2Lib::Rect64 _bb;
    Clipper2Lib::Paths64 _region;
};

class TargetBucket : public Bucket {
public:
    TargetBucket() = default;

    TargetBucket(int id, int row, int col, Clipper2Lib::Rect64 rect) : Bucket(id, row, col, rect) {}

    void SetRegion(RegionWithInfo region) { _region = std::move(region); }

    [[nodiscard]] const auto &region() const { return _region; }

private:
    RegionWithInfo _region;
};

class TargetCoverageBucket : public Bucket {
public:
    TargetCoverageBucket() = default;

    TargetCoverageBucket(int id, int row, int col, Clipper2Lib::Rect64 rect) : Bucket(id, row, col, rect) {}

    bool AddRegion(int region_id, const RegionWithInfo &region, const TargetBucket &target_bucket);

    std::pair<std::vector<int>, std::vector<int>> ClipOff(int region_id);

    [[nodiscard]] const auto &regions() const { return _regions; }

private:
    std::unordered_map<int, RegionWithInfo> _regions;
};

class WeightedRegion {
public:
    WeightedRegion() = default;

    WeightedRegion(double weight, RegionWithInfo region) : _weight(weight), _region(std::move(region)) {}

    auto ClipOff(const RegionWithInfo &clip) { return _region.ClipOff(clip); }

    [[nodiscard]] double weight() const { return _weight; }

    [[nodiscard]] const auto &region() const { return _region; }

private:
    double _weight = 0.0;
    RegionWithInfo _region;
};

class WeightedBucket : public Bucket {
public:
    WeightedBucket() = default;

    WeightedBucket(int id, int row, int col, Clipper2Lib::Rect64 rect) : Bucket(id, row, col, rect) {}

    void AddRegion(WeightedRegion region) {
        _total_weight += region.region().area() * region.weight();
        _regions.push_back(std::move(region));
    }

    [[nodiscard]] const auto &regions() const { return _regions; }

    [[nodiscard]] double total_weight() const { return _total_weight; }

private:
    double _total_weight = 0.0;
    std::vector <WeightedRegion> _regions;
};

class WeightedCoverageBucket : public Bucket {
public:
    WeightedCoverageBucket() = default;

    WeightedCoverageBucket(int id, int row, int col, Clipper2Lib::Rect64 rect) : Bucket(id, row, col, rect) {}

    bool AddRegion(int region_id, const RegionWithInfo &region, const WeightedBucket &weighted_bucket);

    std::pair <std::vector<int>, std::vector<int>> ClipOff(int region_id);

    [[nodiscard]] const auto &regions() const { return _regions; }

private:
    std::unordered_map<int, std::unordered_map<int, WeightedRegion>> _regions;
};

struct CoverageRegionInfo {
    int id = -1;
    bool is_anchor = false;
    std::optional<double> value = std::nullopt;
    std::unordered_set<int> bucket_ids;
};

using CoverageRegionsInfo = std::unordered_map<int, CoverageRegionInfo>;

double TotalArea(
    const CoverageRegionInfo &region_info,
    const Buckets<TargetCoverageBucket> &coverage_buckets
);

double TotalWeight(
    const CoverageRegionInfo &region_info,
    const Buckets<WeightedCoverageBucket> &coverage_buckets
);

template<typename CoverageBucketType, typename BucketType>
std::pair <CoverageRegionsInfo, Buckets<CoverageBucketType>> ConstructCoverageBuckets(
    const Coverage &coverage,
    const Buckets<BucketType> &target_buckets
) {
    CoverageRegionsInfo cov_regions_info;
    Buckets<CoverageBucketType> coverage_buckets(target_buckets.bucket_size(), target_buckets.lim());
    int n_regions = static_cast<int>(coverage.size());
    for (int region_id = 0; region_id < n_regions; ++region_id) {
        CoverageRegionInfo cov_region_info;
        const auto &cov_region = coverage[region_id];
        cov_region_info.id = region_id;
        cov_region_info.is_anchor = cov_region.is_anchor_0 || cov_region.is_anchor_n;
        auto cov_region_with_info = RegionWithInfo(Clipper2Lib::Paths64{cov_region.approx.clipper});
        auto bucket_ids = coverage_buckets.GetBucketIDsFromRect(cov_region_with_info.bb());
        for (int bucket_id: bucket_ids) {
            auto &coverage_bucket = coverage_buckets[bucket_id];
            const auto &target_bucket = target_buckets[bucket_id];
            bool added = coverage_bucket.AddRegion(region_id, cov_region_with_info, target_bucket);
            if (!added) {
                continue;
            }
            cov_region_info.bucket_ids.insert(bucket_id);
        }
        if (cov_region_info.bucket_ids.empty() && !cov_region_info.is_anchor) {
            continue;
        }
        cov_regions_info.emplace(region_id, std::move(cov_region_info));
    }
    return std::make_pair(std::move(cov_regions_info), std::move(coverage_buckets));
}

template<typename CoverageBucketType>
void ClipOffCoverageRegion(
    CoverageRegionsInfo::iterator clip_it,
    CoverageRegionsInfo &cov_regions_info,
    Buckets<CoverageBucketType> &coverage_buckets,
    bool remove_empty
) {
    std::unordered_set<int> all_changed_ids;
    auto &clip = clip_it->second;
    for (int bucket_id: clip.bucket_ids) {
        auto &bucket = coverage_buckets[bucket_id];
        auto [changed_ids, removed_ids] = bucket.ClipOff(clip.id);
        all_changed_ids.insert(changed_ids.begin(), changed_ids.end());
        if (removed_ids.empty()) { // at least the selected region should be returned, otherwise it was not found
            continue;
        }
        for (int id: removed_ids) {
            if (id == clip.id) {
                continue; // skip the selected region (it will be completely removed later)
            }
            auto region_it = cov_regions_info.find(id);
            if (region_it == cov_regions_info.end()) {
                continue;
            }
            auto &region_info = region_it->second;
            region_info.bucket_ids.erase(bucket_id);
            if (remove_empty && region_info.bucket_ids.empty()) {
                all_changed_ids.erase(id);
                cov_regions_info.erase(region_it); // remove the region if it has no more buckets
            }
        }
    }
    all_changed_ids.erase(clip.id);
    cov_regions_info.erase(clip_it);
    for (int id: all_changed_ids) {
        auto region_it = cov_regions_info.find(id);
        if (region_it == cov_regions_info.end()) {
            continue;
        }
        auto &region_info = region_it->second;
        region_info.value.reset();
    }
}

}

#endif //VISIS_CORE_COVERAGE_BUCKETS_H_
