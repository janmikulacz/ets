/**
 * File:   visis_program.h
 *
 * Date:   11.01.2023
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_VISIS_PROGRAM_H_
#define VISIS_VISIS_PROGRAM_H_

#include <string>
#include <limits>
#include <vector>
#include <random>
#include <optional>

namespace visis {

/**
 * All program option variables and their default values should be defined here.
 * For each variable, there should be an option added in AddProgramOptions.
 */
struct ProgramOptions {

    bool irace = false;
    unsigned milaps_seed = std::random_device{}();

    std::string map_full_path;
    std::string map_name = "undefined";
    std::string map_extension = ".txt";
    std::string map_dir = ".";
    std::string out_dir = ".";
    std::string out_file;
    double map_scale = std::numeric_limits<double>::quiet_NaN();

    double vis_radius = std::numeric_limits<double>::infinity();
    double robustness_radius = 0.0;
    double robustness_sample_dist = std::numeric_limits<double>::quiet_NaN();
    double sample_arc_edges_angle = M_PI / 36.0;
    double sample_arc_edges_dist = std::numeric_limits<double>::quiet_NaN();

    double rob_radius = 0.0;

    double min_coverage_ratio = 0.999;

    double target_bucket_ratio = 0.1;
    double target_bucket_size = std::numeric_limits<double>::quiet_NaN();

    bool normalize_weights = true;
    double weight_bucket_ratio = 0.1;
    double weight_bucket_size = std::numeric_limits<double>::quiet_NaN();

    bool route_cyclic = true;
    std::vector<double> route_anchor_init;
    std::vector<double> route_anchor_exit;
    std::string rout_anchor_init_str;
    std::string rout_anchor_exit_str;

    double vis_bucket_size = 1.0;
    bool vis_optimize_buckets = false;

    std::vector<std::string> guards;
    unsigned guards_seed_all = std::numeric_limits<unsigned>::quiet_NaN();
    double guards_ratio_all = std::numeric_limits<double>::quiet_NaN();
    /// === rand ===
    unsigned guards_random_n = 100;
    unsigned guards_random_seed = std::random_device{}();
    /// === reflex ===
    double guards_reflex_deg = 0.0;
    double guards_reflex_dist = 0.0;
    unsigned guards_reflex_n_max = std::numeric_limits<unsigned>::max();
    unsigned guards_reflex_rand_seed = std::random_device{}();
    /// === ccdt ===
    unsigned guards_ccdt_n_max = std::numeric_limits<unsigned>::max();
    unsigned guards_ccdt_rand_seed = std::random_device{}();
    /// === ka ===
    std::string guards_ka_order = "ears_small";
    std::string guards_ka_rule = "best";
    unsigned guards_ka_n_max = std::numeric_limits<unsigned>::max();
    unsigned guards_ka_rand_seed = std::random_device{}();
    /// === cov_rand ===
    double guards_cov_rand_ratio = 0.999;
    unsigned guards_cov_rand_seed = std::random_device{}();
    unsigned guards_cov_rand_n_max = std::numeric_limits<unsigned>::max();
    /// === cov_inf ===
    double guards_cov_inf_ratio = 0.999;
    unsigned guards_cov_inf_seed = std::random_device{}();
    unsigned guards_cov_inf_n_max = std::numeric_limits<unsigned>::max();
    /// === cov_dual ===
    double guards_cov_dual_ratio = 0.999;
    unsigned guards_cov_dual_seed = std::random_device{}();
    unsigned guards_cov_dual_n_max = std::numeric_limits<unsigned>::max();
    unsigned guards_cov_dual_samp = 10;
    double guards_cov_dual_samp_sq = std::numeric_limits<double>::quiet_NaN();

    std::string save_guards;
    std::string load_guards;

    std::string convex_coverage;
    bool convex_cov_halve_vis_radius = true;
    /// === cov_dual ===
    double convex_cov_dual_ratio = 0.999;
    unsigned convex_cov_dual_seed = std::random_device{}();
    unsigned convex_cov_dual_n_max = std::numeric_limits<unsigned>::max();
    unsigned convex_cov_dual_samp = 10;
    double convex_cov_dual_samp_sq = std::numeric_limits<double>::quiet_NaN();

    std::string save_coverage;
    std::string load_coverage;

    double cov_max_sample_dist = std::numeric_limits<double>::quiet_NaN();

    std::string save_cities;

    bool precompute_reflex_paths = false;
    bool precompute_cities_paths = false;

    bool solve_agp = false;
    bool solve_agp_tsp = false;

    std::string solve_dsearch;
    bool dsearch_cont_obj = false;
    bool dsearch_remove_empty = false;
    double dsearch_time_limit = std::numeric_limits<double>::infinity();
    double dsearch_time_limit_multiplier = std::numeric_limits<double>::infinity();
    double dsearch_max_sensing_dist = 1.0;
    double dsearch_len_coeff = 1.0;
    double dsearch_ang_coeff = 0.0;
    double dsearch_init_angle = 0.0;
    bool dsearch_debug_cost = false;

    std::string dsearch_greedy_utility = "w/t";
    bool dsearch_greedy_lookahead = false;
    bool dsearch_greedy_lookahead_debug = false;
    int dsearch_greedy_max_depth = -1;
    double dsearch_greedy_max_depth_scalar = -1.0;
    bool dsearch_greedy_expand_all = false;

    std::string dsearch_milaps_problem = "gsp";
    double dsearch_milaps_cost_multiplier = 1e6;
    double dsearch_milaps_weight_multiplier = 1e3;
    std::string dsearch_milaps_weights = "vis_area";
    int dsearch_milaps_iter = 10;
    int dsearch_milaps_replan_count = -1;
    double dsearch_milaps_replan_period = -1.0;
    double dsearch_milaps_replan_period_multiplier = 1.0;
    bool dsearch_milaps_replan_cont_policy = false;
    double dsearch_milaps_inflate_delta = -1e-6;
    bool dsearch_milaps_intermediate_solutions = false;

    bool filter_coverage = false;

    double drawer_resolution = 0.025;
    double drawer_relative_frame_width = 0.02;
    std::string draw_map;
    std::string draw_mesh;
    std::string draw_target_regions;
    std::string draw_target_buckets;
    std::string draw_init_exit;
    std::string draw_guards;
    std::string draw_coverage;
    std::string draw_uncovered_region;
    std::string draw_cities;
    std::string draw_reflex_vis_graph;
    std::string draw_cities_vis_graph;
    std::string draw_reflex_shortest_paths;
    std::string draw_cities_shortest_paths;
    std::string draw_regions_with_weights;
    std::string draw_cities_path;

    bool record_map_properties = false;
    int record_vis_properties = -1;
    bool record_guards_stats = false;
    bool record_guards_coverage = false;
    bool record_coverage_redundancy = false;

    std::string terminate;

    bool test_pathfinding = false;
};

/**
 *
 * Parses arguments and initializes logging.
 *
 * @param argc Number of arguments.
 * @param argv Array of arguments.
 * @param po
 * @return Character 'e' if an exception occurred, 'h' if --help option, '0' else.
 */
char ParseProgramOptions(
    int argc,
    const char *const *argv,
    visis::ProgramOptions &po
);

/**
 *
 *  ##########################################
 *  ## THIS IS THE MAIN BODY OF THE PROGRAM ##
 *  ##########################################
 *
 * @param po ~ program option variables
 * @return exit code
 */
int VisisProgram(const ProgramOptions &po);

}

#endif //VISIS_VISIS_PROGRAM_H_
