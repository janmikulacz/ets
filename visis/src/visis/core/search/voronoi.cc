/**
 * File:   voronoi.cc
 *
 * Date:   07.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/search/voronoi.h"

#include "boost/polygon/voronoi.hpp"

#include "trivis/utils/clipper_geom.h"
#include "trivis/geom/intersections.h"

#include <cassert>

#include "visis/drawing/drawing.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::search;

namespace poly = boost::polygon;

namespace dr = visis::drawing;

inline bool CanConvertToInt(long x) {
    return x >= std::numeric_limits<int>::min() && x <= std::numeric_limits<int>::max();
}

std::vector<poly::point_data<double>> ClipInfiniteEdge(
    const poly::voronoi_diagram<double>::edge_type &edge,
    const std::vector<poly::point_data<int>> &input_points,
    const poly::rectangle_data<int> &bb
) {
    std::vector<poly::point_data<double>> clipped_edge;
    const auto &cell1 = *edge.cell();
    const auto &cell2 = *edge.twin()->cell();
    const auto &p1 = input_points[cell1.source_index()];
    const auto &p2 = input_points[cell2.source_index()];
    auto origin = poly::point_data<double>(static_cast<double>(p1.x() + p2.x()) * 0.5, static_cast<double>(p1.y() + p2.y()) * 0.5);
    auto direction = poly::point_data<double>(static_cast<double>(p1.y() - p2.y()), static_cast<double>(p2.x() - p1.x()));
    auto side = std::max(xh(bb) - xl(bb), yh(bb) - yl(bb));
    double coefficient = side / std::max(std::abs(direction.x()), std::abs(direction.y()));
    if (edge.vertex0() == nullptr) {
        clipped_edge.emplace_back(origin.x() - direction.x() * coefficient, origin.y() - direction.y() * coefficient);
    } else {
        clipped_edge.emplace_back(edge.vertex0()->x(), edge.vertex0()->y());
    }
    if (edge.vertex1() == nullptr) {
        clipped_edge.emplace_back(origin.x() + direction.x() * coefficient, origin.y() + direction.y() * coefficient);
    } else {
        clipped_edge.emplace_back(edge.vertex1()->x(), edge.vertex1()->y());
    }
    return clipped_edge;
}

trivis::geom::FPolygon Lim2Rect(
    const trivis::geom::FLimits &lim
) {
    return {
        {lim.x_min, lim.y_min},
        {lim.x_max, lim.y_min},
        {lim.x_max, lim.y_max},
        {lim.x_min, lim.y_max}
    };
}

std::vector<std::pair<int, trivis::geom::FPoint>> ClipEdge(
    const trivis::geom::FPoints &edge,
    const trivis::geom::FLimits &lim,
    const trivis::geom::FPolygon &rect
) {
    const auto &p1 = edge[0];
    const auto &p2 = edge[1];
    bool p1_inside = p1.x >= lim.x_min && p1.x <= lim.x_max && p1.y >= lim.y_min && p1.y <= lim.y_max;
    bool p2_inside = p2.x >= lim.x_min && p2.x <= lim.x_max && p2.y >= lim.y_min && p2.y <= lim.y_max;
    if (p1_inside && p2_inside) {
        return {{-1, p1},
                {-1, p2}};
    }
    trivis::geom::FPoint intersection1a, intersection1b, intersection2a, intersection2b;
    bool p1_done = p1_inside, p2_done = p2_inside;
    bool p1_int_found = false, p2_int_found = false;
    int p1_rect_edge_id = -1, p2_rect_edge_id = -1;
    char flag1, flag2;
    for (int i_prev = static_cast<int>(rect.size()) - 1, i = 0; i < static_cast<int>(rect.size()); i_prev = i++) {
        trivis::geom::FPoint temp_int_a, temp_int_b;
        char temp_flag = trivis::geom::SegmentSegmentIntersection(p2, p1, rect[i_prev], rect[i], temp_int_a, temp_int_b);
        bool temp_int_found = temp_flag == 'V' || temp_flag == 's' || temp_flag == 'v' || temp_flag == 'i' || temp_flag == '1';
        if (!p1_done && temp_int_found && (!p1_int_found || p2.SquaredDistanceTo(temp_int_a) > p2.SquaredDistanceTo(intersection1a))) {
            flag1 = temp_flag;
            intersection1a = temp_int_a;
            intersection1b = temp_int_b;
            p1_int_found = true;
            p1_rect_edge_id = i;
            if (p2_inside) {
                p1_done = true;
            }
        }
        if (!p2_done && temp_int_found && (!p2_int_found || p1.SquaredDistanceTo(temp_int_a) > p1.SquaredDistanceTo(intersection2a))) {
            flag2 = temp_flag;
            intersection2a = temp_int_a;
            intersection2b = temp_int_b;
            p2_int_found = true;
            p2_rect_edge_id = i;
            if (p1_inside) {
                p2_done = true;
            }
        }
        if (p1_done && p2_done) {
            break;
        }
    }
    if (!p1_inside && !p1_int_found && !p2_inside && !p2_int_found) {
        return {};
    }
    std::vector<std::pair<int, trivis::geom::FPoint>> clipped_edge;
    if (p1_int_found) {
        clipped_edge.emplace_back(p1_rect_edge_id, intersection1a);
    } else {
        clipped_edge.emplace_back(-1, p1);
    }
    if (p2_int_found) {
        clipped_edge.emplace_back(p2_rect_edge_id, intersection2a);
    } else {
        clipped_edge.emplace_back(-1, p2);
    }
    return clipped_edge;
}

trivis::geom::FPolygons search::VoronoiDiagram(
    const trivis::geom::FPoints &points,
    const trivis::geom::FLimits &lim
) {
    if (points.empty()) {
        return {};
    }
    auto rect = Lim2Rect(lim);
    if (points.size() == 1) {
        if (points[0].x >= lim.x_min && points[0].x <= lim.x_max && points[0].y >= lim.y_min && points[0].y <= lim.y_max) {
            return {rect};
        } else {
            return {};
        }
    }
    auto lim_min_c = trivis::utils::ToClipper(trivis::geom::MakePoint(lim.x_min, lim.y_min), lim);
    auto lim_max_c = trivis::utils::ToClipper(trivis::geom::MakePoint(lim.x_max, lim.y_max), lim);
    assert(CanConvertToInt(lim_min_c.x) && CanConvertToInt(lim_min_c.y) && CanConvertToInt(lim_max_c.x) && CanConvertToInt(lim_max_c.y));
    poly::rectangle_data<int> bb(static_cast<int>(lim_min_c.x), static_cast<int>(lim_min_c.y), static_cast<int>(lim_max_c.x), static_cast<int>(lim_max_c.y));
    auto points_c = trivis::utils::ToClipper(points, lim);
    std::vector<poly::point_data<int>> input_points;
    for (const auto &pt: points_c) {
        assert(CanConvertToInt(pt.x) && CanConvertToInt(pt.y));
        input_points.emplace_back(static_cast<int>(pt.x), static_cast<int>(pt.y));
    }
    trivis::geom::FPolygons voronoi_polygons(points.size());
    poly::voronoi_diagram<double> vd;
    poly::construct_voronoi(input_points.begin(), input_points.end(), &vd);
    //int cell_id = 0;
    //auto drawer = dr::MakeMapDrawer(lim);
    //drawer.OpenPDF("voronoi_diagram.pdf");
    //drawer.DrawMap();
    for (const auto &cell: vd.cells()) {
        const auto *edge_ptr = cell.incident_edge();
        std::vector<std::vector<std::pair<int, trivis::geom::FPoint>>> clipped_edges;
        do {
            assert(edge_ptr->is_primary() && edge_ptr->is_linear());
            std::vector<poly::point_data<double>> edge_points_out;
            if (edge_ptr->is_finite()) {
                edge_points_out.emplace_back(edge_ptr->vertex0()->x(), edge_ptr->vertex0()->y());
                edge_points_out.emplace_back(edge_ptr->vertex1()->x(), edge_ptr->vertex1()->y());
            } else {
                edge_points_out = ClipInfiniteEdge(*edge_ptr, input_points, bb);
            }
            Clipper2Lib::Path64 edge_points_c;
            edge_points_c.emplace_back(static_cast<long>(edge_points_out[0].x()), static_cast<long>(edge_points_out[0].y()));
            edge_points_c.emplace_back(static_cast<long>(edge_points_out[1].x()), static_cast<long>(edge_points_out[1].y()));
            auto edge_points = trivis::utils::FromClipper(edge_points_c, lim);
            //drawer.DrawLine(edge_points[0], edge_points[1], 0.1, dr::kColorYellow);
            auto clipped_edge = ClipEdge(edge_points, lim, rect);
            if (!clipped_edge.empty()) {
                //drawer.DrawLine(clipped_edge[0].second, clipped_edge[1].second, 0.1, dr::kColorGreen);
                clipped_edges.push_back(std::move(clipped_edge));
            }
            edge_ptr = edge_ptr->next();
        } while (edge_ptr != cell.incident_edge());
        auto &voronoi_polygon = voronoi_polygons[cell.source_index()];
        bool corner_added = false;
        for (int i_prev = static_cast<int>(clipped_edges.size()) - 1, i = 0; i < static_cast<int>(clipped_edges.size()); i_prev = i++) {
            const auto &clipped_edge_prev = clipped_edges[i_prev];
            const auto &clipped_edge = clipped_edges[i];
            if (!corner_added) {
                int rect_edge_id_prev = clipped_edge_prev[1].first;
                int rect_edge_id = clipped_edge[0].first;
                for (int j = rect_edge_id_prev; j != rect_edge_id; j = (j + 1) % static_cast<int>(rect.size())) {
                    voronoi_polygon.push_back(rect[j]);
                    corner_added = true;
                }
            }
            if (voronoi_polygon.empty() || voronoi_polygon.back() != clipped_edge[0].second) {
                voronoi_polygon.push_back(clipped_edge[0].second);
            }
            voronoi_polygon.push_back(clipped_edge[1].second);
        }
        //auto drawer_cell = dr::MakeMapDrawer(lim);
        //drawer_cell.OpenPDF("voronoi_cell_" + std::to_string(cell_id) + ".pdf");
        //drawer_cell.DrawMap();
        //drawer_cell.DrawPoint(points[cell.source_index()], 0.2, dr::kColorBlue);
        //drawer_cell.DrawPolygon(voronoi_polygon, 0.1, dr::kColorRed);
        //drawer_cell.Close();
        //++cell_id;
    }
    //drawer.DrawPoints(points, 0.2, dr::kColorBlue);
    //drawer.Close();
    return voronoi_polygons;
}
