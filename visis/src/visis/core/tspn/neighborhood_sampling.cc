/**
 * File:   neighborhood_sampling.cc
 *
 * Date:   29.03.2023
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/tspn/neighborhood_sampling.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::tspn;

using namespace trivis;

static constexpr double kPi2 = M_PI * 2.0;

double ArcLength(
    const geom::FPoint &a,
    const geom::FPoint &b,
    const geom::FPoint &center,
    double radius
) {
    // Compute the central (oriented) angle.
    auto u = a - center;
    auto v = b - center;
    double angle_u = std::atan2(u.y, u.x);
    double angle_v = std::atan2(v.y, v.x);
    double angle_diff = std::abs(angle_v - angle_u);
    double angle = (angle_u < angle_v) ? angle_diff : kPi2 - angle_diff;
    // The arc length is:
    return angle * radius;
}

geom::FPoint ArcEndPoint(
    double arc_length,
    const geom::FPoint &a,
    const geom::FPoint &center,
    double radius
) {
    // Compute how much to add to the A's angle based on arc_length = angle * radius.
    double angle_addition = arc_length / radius;
    // Compute vector U from the center to A.
    auto u = a - center;
    // Compute the result angle.
    double angle = std::atan2(u.y, u.x) + angle_addition;
    // Return the B's coordinates based on parametric equation for a circle.
    return (geom::MakePoint(std::cos(angle), std::sin(angle)) * radius) + center;
}

struct SampleSegmentInfo {
    int i_s = 0; // Index of the starting edge.
    int i_e = 0; // Index of the one after the ending edge.
    double length = 0.0; // Length of the whole sample segment.
};

geom::FPoints tspn::SampleNeighborhoodBoundaryWithoutObstacles(
    const RadialVisibilityRegion &neighborhood,
    double max_sample_dist
) {
    int n_vertices = static_cast<int>(neighborhood.vertices.size());
    if (n_vertices <= 1) {
        assert(neighborhood.radius.has_value());
        // Neighborhood is a circle.
        double circumference = kPi2 * neighborhood.radius.value();
        if (max_sample_dist > circumference) {
            // Neighborhood is too small.
            return {neighborhood.seed};
        }
        int n_samples = static_cast<int>(std::ceil(circumference / max_sample_dist));
        geom::FPoints circle_samples(n_samples);
        double angle_delta = kPi2 / n_samples;
        double angle = 0.0;
        for (int i = 0; i < n_samples; ++i) {
            circle_samples[i] = (geom::MakePoint(std::cos(angle), std::sin(angle)) * neighborhood.radius.value()) + neighborhood.seed;
            angle += angle_delta;
        }
        return circle_samples;
    }
    // Neighborhood is not a circle ...
    int start_i_prev = n_vertices - 1;
    int start_i = 0;
    // Find a starting id (the first id of an edge that is free but the previous edge is obstacle).
    for (int i_prev = n_vertices - 1, i = 0; i < n_vertices; i_prev = i++) {
        const auto &vi_prev = neighborhood.vertices[i_prev];
        const auto &vi = neighborhood.vertices[i];
        if (vi_prev.edge_flag >= 0 && vi.edge_flag < 0) {
            // The previous edge is obstacle and the current edge is free.
            start_i_prev = i_prev;
            start_i = i;
            break;
        }
    }
    std::vector<double> edge_lengths(n_vertices, 0.0);
    std::vector<SampleSegmentInfo> sample_segments;
    {   // Determine the sample segments. A sample segment is a maximum sequence of free edges while those edges can be segments or arcs.
        SampleSegmentInfo ss_curr;
        int i_prev = start_i_prev;
        int i = start_i;
        do {
            const auto &vi_prev = neighborhood.vertices[i_prev];
            const auto &vi = neighborhood.vertices[i];
            auto &edge_length_i = edge_lengths[i];
            if (vi_prev.edge_flag >= 0) { // The previous edge is an obstacle.
                if (vi.edge_flag < 0) { // The previous edge is an obstacle and the current edge is free.
                    ss_curr.length = 0.0;
                    ss_curr.i_s = i;
                }
            } else { // The previous edge is free.
                if (vi.edge_flag >= 0) { // The previous edge is free and the current edge is an obstacle.
                    ss_curr.i_e = i;
                    sample_segments.push_back(ss_curr);
                }
            }
            if (vi.edge_flag == -2) { // The current edge is a free arc.
                assert(neighborhood.radius.has_value());
                edge_length_i = ArcLength(vi_prev.point, vi.point, neighborhood.seed, neighborhood.radius.value());
            } else { // The current edge is a segment.
                edge_length_i = vi_prev.point.DistanceTo(vi.point);
            }
            ss_curr.length += edge_length_i;
            i_prev = i;
            i = (i + 1 >= n_vertices) ? 0 : i + 1;
        } while (i != start_i);
        if (sample_segments.empty()) {
            ss_curr.i_s = start_i;
            ss_curr.i_e = start_i;
            sample_segments.push_back(ss_curr);
        }
    }   // END: Determine the sample segments.
    geom::FPoints samples;
    {   // Sample the sample segments.
        int n_ss = static_cast<int>(sample_segments.size());
        for (int ss_id = 0; ss_id < n_ss; ++ss_id) {
            const auto &ss = sample_segments[ss_id];
            // Start with the first edge.
            int i = ss.i_s;
            int i_prev = (i == 0) ? n_vertices - 1 : i - 1;
            // Add the first sample (sample segment first endpoint).
            samples.push_back(neighborhood.vertices[i_prev].point);
            // Compute the number of samples and the desired length between them (length_delta).
            int n_samples = static_cast<int>(std::ceil(ss.length / max_sample_dist)) + 1;
            double length_delta = ss.length / (n_samples - 1);
            // Count samples and hold length to the next sample.
            int sample_cnt = 1;
            double length_to_next_sample = length_delta;
            do {
                // Get the current edge endpoints.
                const auto &vi_prev = neighborhood.vertices[i_prev];
                const auto &pi_prev = vi_prev.point;
                const auto &vi = neighborhood.vertices[i];
                const auto &pi = vi.point;
                // Get the current edge direction and length.
                auto u = (pi - pi_prev).CopyNormalized();
                double length = edge_lengths[i];
                // Point S holds pi_prev or the previous sample.
                auto s = pi_prev;
                // Sample the current edge.
                while (length > length_to_next_sample) {
                    // Compute the next sample.
                    if (vi.edge_flag == -2) { // The current edge is free arc.
                        assert(neighborhood.radius.has_value());
                        s = ArcEndPoint(length_to_next_sample, s, neighborhood.seed, neighborhood.radius.value());
                    } else if (vi.edge_flag < 0) { // The current edge is free segment.
                        s = s + (u * length_to_next_sample);
                    }
                    samples.push_back(s);
                    // Update lengths.
                    length -= length_to_next_sample;
                    length_to_next_sample = length_delta;
                    // Finish if reached enough samples except the last.
                    if (++sample_cnt + 1 == n_samples) {
                        break;
                    }
                }
                length_to_next_sample -= length;
                i_prev = i;
                i = (i + 1 >= n_vertices) ? 0 : i + 1;
                // Finish if reached enough samples except the last.
                if (sample_cnt + 1 == n_samples) {
                    break;
                }
            } while (i != ss.i_e);
            // Add the last sample (sample segment last endpoint).
            samples.push_back(neighborhood.vertices[ss.i_e == 0 ? n_vertices - 1 : ss.i_e - 1].point);
        }
    }   // END: Sample the sample segments.
    return samples;
}
