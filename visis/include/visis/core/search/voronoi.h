/**
 * File:   voronoi.h
 *
 * Date:   07.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_SEARCH_VORONOI_H_
#define VISIS_CORE_SEARCH_VORONOI_H_

#include <optional>

#include "trivis/geom/geom_types.h"

#include "visis/core/coverage/coverage.h"

namespace visis::core::search {

trivis::geom::FPolygons VoronoiDiagram(
    const trivis::geom::FPoints &points,
    const trivis::geom::FLimits &lim
);

}

#endif //VISIS_CORE_SEARCH_VORONOI_H_
