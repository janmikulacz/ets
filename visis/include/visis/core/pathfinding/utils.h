/**
 * File:   utils.h
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_PATHFINDING_UTILS_H_
#define VISIS_CORE_PATHFINDING_UTILS_H_

#include "visis/core/pathfinding/path_finder.h"

namespace visis::core::pathfinding {

void ConvertPathToPoints(
    const std::vector<int> &cities_id_path,
    const trivis::Trivis &vis,
    pathfinding::PathFinder &path_finder,
    std::vector<int> &cities_reflex_id_path,
    std::vector<bool> &cities_reflex_id_path_is_city,
    trivis::geom::FPoints &cities_reflex_point_path
);

}

#endif //VISIS_CORE_PATHFINDING_UTILS_H_
