/**
 * File:   neighborhood_sampling.h
 *
 * Date:   29.03.2023
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_TSPN_NEIGHBORHOOD_SAMPLING_H_
#define VISIS_CORE_TSPN_NEIGHBORHOOD_SAMPLING_H_

#include "trivis/trivis.h"

#include "visis/drawing/drawing.h"

namespace visis::core::tspn {

trivis::geom::FPoints SampleNeighborhoodBoundaryWithoutObstacles(
    const trivis::RadialVisibilityRegion &neighborhood,
    double max_sample_dist
);

}

#endif //VISIS_CORE_TSPN_NEIGHBORHOOD_SAMPLING_H_
