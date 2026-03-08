/**
 * File:   filter_coverage.h
 *
 * Date:   24.01.2023
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_COVERAGE_FILTER_COVERAGE_H_
#define VISIS_CORE_COVERAGE_FILTER_COVERAGE_H_

#include "visis/core/coverage/target_regions.h"

namespace visis::core::coverage {

struct FilteringStatistics {
    int n_prior_filtering = 0;
    int n_after_filtering = 0;
    int n_filtered = 0;
    double regions_n_buckets_avg = 0.0;
    double buckets_n_regions_avg = 0.0;
    double covered_ratio = 0.0;
    double left_to_cover = 0.0;
    double time_bucketing_coverage = 0.0;
    double time_bucketing_coverage_avg = 0.0;
    double time_filtering = 0.0;
    double time_filtering_avg = 0.0;
};

std::vector<int> FilterCoverage(
    const Coverage &coverage,
    const TargetRegions &target_regions,
    FilteringStatistics *stat_out = nullptr,
    Clipper2Lib::Paths64 *uncovered_region_out = nullptr
);

}

#endif //VISIS_CORE_COVERAGE_FILTER_COVERAGE_H_
