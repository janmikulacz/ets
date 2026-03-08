/**
 * File:   mlp_drawer.cc
 *
 * Date:   24.06.2021
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "mlp_drawer/mlp_drawer.h"

#include <sstream>
#include <utility>

mlp::MlpDrawer::MlpDrawer(
    const std::string &output_path_prefix,
    const geom::Points<double> &inst_points,
    double res,
    double frame_width
) : MlpDrawer(output_path_prefix, inst_points, res, frame_width, PointsLim(inst_points)) {
    // do nothing here
}

void mlp::MlpDrawer::DrawMlp(const mlp::DrawingStruct &ds) {
    OpenImage();
    DrawPlane();
    if (ds.solutions.size() > 0) {
        if (ds.solutions[0].sol) {
            DrawSolution(*ds.solutions[0].sol, 0.010, draw::kColorDeepSkyBlue);
        }
        if (ds.solutions[0].cost) {
            std::stringstream ss;
            ss << *ds.solutions[0].cost;
            DrawText(ss.str(), geom::MakePoint(0.05 * x_rel_max_, -frame_width_ / 1.5), frame_width_ / 2.0, draw::kColorDeepSkyBlue);
        }
    }
    if (ds.solutions.size() > 1) {
        if (ds.solutions[1].sol) {
            DrawSolution(*ds.solutions[1].sol, 0.005, draw::kColorRed);
        }
        if (ds.solutions[1].cost) {
            std::stringstream ss;
            ss << *ds.solutions[1].cost;
            DrawText(ss.str(), geom::MakePoint(0.95 * x_rel_max_, -frame_width_ / 1.5), frame_width_ / 2.0, draw::kColorRed);
        }
    }
    DrawInstance();
    std::stringstream ss;
    ss << ds.id;
    DrawText(ss.str(), geom::MakePoint(0.5 * x_rel_max_, -frame_width_ / 1.5), frame_width_ / 2.0, draw::kColorBlack);
    SaveToPng(output_path_prefix_ + ds.id + ".png");
}

mlp::MlpDrawer::MlpDrawer(
    std::string output_path_prefix,
    geom::Points<double> inst_points,
    double res, double frame_width,
    const mlp::PointsLim &lim
) : draw::CairoGeomDrawer(
    (lim.x_max - lim.x_min) + 2.0 * frame_width * std::max(lim.x_max - lim.x_min, lim.y_max - lim.y_min),
    (lim.y_max - lim.y_min) + 2.0 * frame_width * std::max(lim.x_max - lim.x_min, lim.y_max - lim.y_min),
    res,
    lim.x_min + frame_width * std::max(lim.x_max - lim.x_min, lim.y_max - lim.y_min),
    lim.y_min + frame_width * std::max(lim.x_max - lim.x_min, lim.y_max - lim.y_min)
),
    lim_(lim),
    x_rel_max_(std::min((lim.x_max - lim.x_min) / (lim.y_max - lim.y_min), 1.0)),
    frame_width_(frame_width),
    inst_points_(std::move(inst_points)),
    output_path_prefix_(std::move(output_path_prefix)) {
    // do nothing here
}

void mlp::MlpDrawer::DrawInstance() {
    for (int i = 0; i < inst_points_.size(); ++i) {
        const auto &p = inst_points_[i];
        DrawPoint(p, 0.010, draw::kColorBlack);
        DrawPoint(p, 0.008, i == 0 ? draw::kColorLimeGreen : draw::kColorBlue);
    }
}

void mlp::MlpDrawer::DrawSolution(
    const std::vector<int> &sol,
    double width,
    const cairo_geom_drawer::RGB color
) {
    double w2 = width - 0.002;
    for (int i = 0; i < sol.size() - 1; ++i) {
        const auto &p0 = inst_points_[sol[i]];
        const auto &p1 = inst_points_[sol[i + 1]];
        DrawLine(p0, p1, width, draw::kColorBlack);
        if (w2 > 0.0) {
            DrawLine(p0, p1, width - 0.002, color);
        }
    }
}