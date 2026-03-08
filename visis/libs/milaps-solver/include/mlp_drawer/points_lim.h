/**
 * File:   points_lim.h
 *
 * Date:   23.06.2021
 * Author: Jan Mikula
 * E-mail: mr.janmikula@gmail.com
 *
 */

#ifndef GEOM_POINTS_LIM_H_
#define GEOM_POINTS_LIM_H_

#include <limits>

#include "geom/geom.h"

namespace mlp {

struct PointsLim {
    static constexpr double kDoubleMin = -std::numeric_limits<double>::max();
    static constexpr double kDoubleMax =  std::numeric_limits<double>::max();
    double x_min, x_max, y_min, y_max;
    explicit PointsLim(const geom::Points<double> &points) :
        x_min(kDoubleMax), x_max(kDoubleMin), y_min(kDoubleMax), y_max(kDoubleMin) {
        for (const auto &p : points) {
            if (p.x < x_min) x_min = p.x;
            if (p.x > x_max) x_max = p.x;
            if (p.y < y_min) y_min = p.y;
            if (p.y > y_max) y_max = p.y;
        }
    }
};

}

#endif //GEOM_POINTS_LIM_H_
