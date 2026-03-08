/**
 * File:   mlp_drawer.h
 *
 * Date:   23.06.2021
 * Author: Jan Mikula
 * E-mail: mr.janmikula@gmail.com
 *
 */

#ifndef MLP_MLP_DRAWER_H_
#define MLP_MLP_DRAWER_H_

#include <utility>

#include "cairo_geom_drawer/cairo_geom_drawer.h"
#include "mlp_drawer/points_lim.h"
#include "mlp/drawing.h"

namespace mlp {

namespace draw = cairo_geom_drawer;

class MlpDrawer : private draw::CairoGeomDrawer {
public:

    explicit MlpDrawer(
        const std::string &output_path_prefix,
        const geom::Points<double> &inst_points,
        double res = draw::kDefaultRes,
        double frame_width = 0.05
    );

    void DrawMlp(const DrawingStruct &ds);

private:

    PointsLim lim_;
    double x_rel_max_;
    double frame_width_;
    geom::Points<double> inst_points_;
    std::string output_path_prefix_;

    explicit MlpDrawer(
        std::string output_path_prefix,
        geom::Points<double> inst_points,
        double res,
        double frame_width,
        const PointsLim &lim
    );

    void DrawInstance();

    void DrawSolution(
        const std::vector<int> &sol,
        double width = 1.0,
        draw::RGB color = draw::kColorBlack
    );
};

}

#endif //MLP_MLP_DRAWER_H_
