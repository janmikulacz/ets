/**
 * File:   max_convex_subset.h
 *
 * Date:   07.04.2022
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_COVERAGE_MAX_CONVEX_SUBSET_H_
#define VISIS_CORE_COVERAGE_MAX_CONVEX_SUBSET_H_

#include <functional>

#include "visis/core/coverage/approx_vis_region.h"

namespace visis::core::coverage {

[[nodiscard]] std::vector<int> ReflexVertices(
    const trivis::RadialVisibilityRegion &vis_reg,
    double eps
);

[[nodiscard]] trivis::RadialVisibilityRegion IntersectionWithLeftHalfPlane(
    const trivis::RadialVisibilityRegion &vis_reg,
    const trivis::geom::FPoint &a,
    const trivis::geom::FPoint &b,
    double eps
);

[[nodiscard]] trivis::RadialVisibilityRegion Kernel(
    const trivis::RadialVisibilityRegion &vis_reg,
    const std::vector<int> &reflex_vertices,
    double min_edge_length,
    double eps
);

void OrderReflexVertices(
    const trivis::RadialVisibilityRegion &vis_reg,
    const trivis::RadialVisibilityRegion &kernel,
    std::vector<int> &reflex_vertices,
    std::vector<int> &closest_kernel_edges,
    double eps
);

inline double Area(
    const trivis::RadialVisibilityRegion &vis_reg
) {
    return vis_reg.Area();
}

[[nodiscard]] trivis::RadialVisibilityRegion MaxConvexSubset(
    const trivis::RadialVisibilityRegion &vis_reg,
    double min_edge_length,
    double eps,
    const std::function<double(const trivis::RadialVisibilityRegion &)> &metrics1 = Area,
    const std::optional<std::function<double(const trivis::RadialVisibilityRegion &)>> &metrics2 = std::nullopt
);

}

#endif //VISIS_CORE_COVERAGE_MAX_CONVEX_SUBSET_H_
