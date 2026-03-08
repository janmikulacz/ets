/**
 * File:   filter_coverage.cc
 *
 * Date:   24.01.2023
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/coverage/filter_coverage.h"

#include <unordered_set>

#include "trivis/trivis.h"

#include "visis/log/log.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::coverage;

using Clock = trivis::utils::SimpleClock;

std::vector<int> coverage::FilterCoverage(
    const Coverage &coverage,
    const TargetRegions &target_regions,
    FilteringStatistics *stat_out,
    Clipper2Lib::Paths64 *uncovered_region_out
) {

    Clock clock;

    std::vector<int> filtered_ids;

    // Construct the structures for the filtering (coverage regions info and buckets).
    clock.Restart();
    int n_regions = static_cast<int>(coverage.size());
    auto [cov_regions_info, coverage_buckets] = ConstructCoverageBuckets<TargetCoverageBucket>(coverage, target_regions.target_buckets());
    double time_bucketing_coverage = clock.TimeInSeconds();

    // Perform the filtering.
    clock.Restart();
    double uncovered_ratio = 1.0;
    double uncovered_ratio_goal = 1.0 - target_regions.min_coverage_ratio();
    auto uncovered_region = target_regions.target_regions_c();
    while (uncovered_ratio > uncovered_ratio_goal && !cov_regions_info.empty()) {
        // Find which residual region has the biggest area.
        double best_area = 0.0;
        auto best_region_it = cov_regions_info.end();
        for (auto it = cov_regions_info.begin(); it != cov_regions_info.end(); ++it) {
            auto &region_info = it->second;
            if (!region_info.value.has_value()) {
                region_info.value = TotalArea(region_info, coverage_buckets);
            }
            double area = region_info.value.value();
            if (area <= 0.0) {
                LOGF_WRN("Region " << region_info.id << " has non-positive area. This should not happen.");
                continue;
            }
            if (region_info.is_anchor || area > best_area) {
                best_area = area;
                best_region_it = it;
                if (region_info.is_anchor) {
                    break; // if the region is an anchor, select it immediately
                }
            }
        }

        if (best_region_it == cov_regions_info.end()) {
            LOGF_WRN("No region was selected. This should not happen.");
            break;
        }

        int best_region_id = best_region_it->first;

        // Update the residual regions by clipping away the best region.
        ClipOffCoverageRegion(best_region_it, cov_regions_info, coverage_buckets, true); // Warning: invalidates best_region_it!

        // Update the uncovered region and ratio.
        uncovered_region = Clipper2Lib::Difference(uncovered_region, {coverage[best_region_id].approx.clipper}, Clipper2Lib::FillRule::NonZero);
        uncovered_ratio = Clipper2Lib::Area(uncovered_region) / target_regions.target_regions_c_area();

        // Record the selected region.
        filtered_ids.push_back(best_region_id);
    }
    double time_filtering = clock.TimeInSeconds();

    // Record statistics.
    if (stat_out) {
        int regions_n_buckets_sum = 0;
        for (int region_id = 0; region_id < n_regions; ++region_id) {
            auto &region_info = cov_regions_info[region_id];
            regions_n_buckets_sum += static_cast<int>(region_info.bucket_ids.size());
        }
        stat_out->n_prior_filtering = n_regions;
        stat_out->n_after_filtering = static_cast<int>(filtered_ids.size());
        stat_out->n_filtered = stat_out->n_prior_filtering - stat_out->n_after_filtering;
        stat_out->regions_n_buckets_avg = static_cast<double>(regions_n_buckets_sum) / stat_out->n_prior_filtering;
        stat_out->buckets_n_regions_avg = static_cast<double>(regions_n_buckets_sum) / static_cast<int>(coverage_buckets.size());
        stat_out->covered_ratio = 1.0 - uncovered_ratio;
        stat_out->left_to_cover = std::max(0.0, target_regions.min_coverage_ratio() - stat_out->covered_ratio);
        stat_out->time_bucketing_coverage = time_bucketing_coverage;
        stat_out->time_bucketing_coverage_avg = stat_out->time_bucketing_coverage / stat_out->n_prior_filtering;
        stat_out->time_filtering = time_filtering;
        stat_out->time_filtering_avg = stat_out->time_filtering / stat_out->n_after_filtering;
    }

    if (uncovered_region_out) {
        *uncovered_region_out = std::move(uncovered_region);
    }

    return filtered_ids;
}
