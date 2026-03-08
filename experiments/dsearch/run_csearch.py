#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import argparse
import math
import json
from typing import Optional

import copy as cp

import datatable as dt
from datatable import f

args_parser = argparse.ArgumentParser()
args_parser.add_argument('--exec', type=str, default='../../build-Release/visis', help='Path to the executable.')
args_parser.add_argument('--dataset', type=str, required=True, help='Path to the file with the dataset names.')
args_parser.add_argument('--out_dir', type=str, default='data/csearch', help='Path to the output directory.')
args_parser.add_argument('--dry_run', default=False, action='store_true')
args_parser.add_argument('--save_guards', default=False, action='store_true')
args_parser.add_argument('--contexts', nargs='+', default=None, help='List of contexts to process. Available contexts: val, test', required=True)
args_parser.add_argument('--subset_ids', nargs='+', default=None, help='List of subset ids to process.')
args_parser.add_argument('--instance_ids', nargs='+', default=None, help='List of instance ids to process.')
args_parser.add_argument('--init_ids', nargs='+', default=None, help='List of initial locations ids to process.')
args_parser.add_argument('--overwrite', default=False, action='store_true')
args_parser.add_argument('--skip_timeouts', default=False, action='store_true')
args_parser.add_argument('--do_ablation', default=False, action='store_true')

timeout = None

time_limit_multiplier_milaps = 0.1
time_limit_multiplier_greedy = 0.2

init_locations = {
    0: 'upper_left',
    1: 'upper_right',
    2: 'center',
    3: 'lower_left',
    4: 'lower_right',
}

methods_greedy_no_lookahead = [
    f'greedy --dsearch_greedy_utility {utility}'
    for utility in ['U+w/t2']  # U-t1, U-w*t3, U+w/t1, U+w/t2, U+w/t3
]

methods_greedy = [
    f'greedy --dsearch_greedy_lookahead --dsearch_greedy_utility {utility}'
    for utility in ['U+w/t2']  # U-t1, U-w*t3, U+w/t1, U+w/t2, U+w/t3
]

methods_greedy_variable_depth = [
    f'{method}{" --dsearch_greedy_expand_all" if expand_all else ""}'
    for expand_all in [False]  # False, True
    for method in methods_greedy
]

methods_greedy_fixed_depth = [
    f'{method} --dsearch_greedy_max_depth {depth:2}{" --dsearch_greedy_expand_all" if expand_all else ""}'
    for expand_all in [False]  # False, True
    for depth in range(1, 2)
    for method in methods_greedy
]

methods_greedy_all = methods_greedy_variable_depth + methods_greedy_fixed_depth  # variable_depth, fixed_depth

methods_milaps = [
    f'milaps --milaps_seed 42 --dsearch_milaps_intermediate_solutions true --dsearch_milaps_iter 10'
]

methods_milaps_tdp = [
    f'{method} --dsearch_milaps_problem tdp'
    for method in methods_milaps
]

methods_milaps_gsp = [
    f'{method} --dsearch_milaps_problem gsp --dsearch_milaps_weights {weights}'
    for weights in ['vis_area', 'disjoint_max_weight', 'disjoint_greedy', 'disjoint_fair_split']
    for method in methods_milaps
]

methods_milaps_gsp_replanning_count = [
    f'{method} --dsearch_milaps_replan_count {replan_count} --dsearch_milaps_replan_period_multiplier {replan_period_multiplier}'
    for method in methods_milaps_gsp
    for replan_period_multiplier in [1.00, 1.25]
    for replan_count in [8]
]

milaps_common = 'milaps --milaps_seed 42 --dsearch_milaps_intermediate_solutions true --dsearch_milaps_iter 10 --dsearch_milaps_problem'

methods = [
    f'greedy --dsearch_greedy_utility U+w/t2',
    f'greedy --dsearch_greedy_lookahead --dsearch_greedy_utility U+w/t2',
    f'{milaps_common} tdp',
    f'{milaps_common} gsp --dsearch_milaps_weights vis_area',
    f'{milaps_common} gsp --dsearch_milaps_weights vis_area --dsearch_milaps_replan_count 32 --dsearch_milaps_replan_period_multiplier 1.05',
    f'{milaps_common} gsp --dsearch_milaps_weights vis_area --dsearch_milaps_replan_count 32 --dsearch_milaps_replan_period_multiplier 1.05 --dsearch_milaps_replan_cont_policy 1',
    f'{milaps_common} gsp --dsearch_milaps_weights disjoint_greedy',
    f'{milaps_common} gsp --dsearch_milaps_weights disjoint_greedy --dsearch_milaps_replan_count 8 --dsearch_milaps_replan_period_multiplier 1.25',
    f'{milaps_common} gsp --dsearch_milaps_weights disjoint_greedy --dsearch_milaps_replan_count 8 --dsearch_milaps_replan_period_multiplier 1.25 --dsearch_milaps_replan_cont_policy 1',
]

methods_for_guard_ablation = [
    f'{milaps_common} gsp --dsearch_milaps_weights disjoint_greedy',
]

ablation_guard_methods = [
    'ka --filter',
    'ka',
    'cov-inf',
    'cov-dual --guards_cov_dual_samp 16',
    'cov-dual --guards_cov_dual_samp 64',
]


def run(
        cmd: str,
        dry_run: bool = False,
        cnt: Optional[int] = None,
):
    cnt_str = f' ({cnt})' if cnt is not None else ''
    if dry_run:
        print(f'\nDry run{cnt_str}: {cmd}')
    else:
        print(f'\nRunning{cnt_str}: {cmd}')
        os.system(cmd)


def detect_timeout(
        out_dir: str,
        filename: str,
        other_files: list,
):
    for other_file in other_files:
        # Check if the two filenames differ in exactly one pair of substrings that can be converted to int.
        substrings = re.findall(r'[a-zA-Z]+|[-+]?\d*\.?\d+', os.path.splitext(filename)[0])
        substrings_other = re.findall(r'[a-zA-Z]+|[-+]?\d*\.?\d+', os.path.splitext(other_file)[0])
        if len(substrings) == 0 or len(substrings_other) == 0 or len(substrings) != len(substrings_other):
            continue  # No: One of the filenames is empty, or they have different number of substrings.
        difference_id = None
        for i in range(len(substrings)):
            if substrings[i] != substrings_other[i]:
                difference_id = i if difference_id is None else -1
        if difference_id is None or difference_id == -1:
            continue  # No: The filenames are the same, or they differ in more than one substring.
        try:
            orig, other = int(substrings[difference_id]), int(substrings_other[difference_id])
        except ValueError:
            continue  # No: One of the substrings cannot be converted to int.
        # Yes: the two filenames differ in exactly one pair of substrings that can be converted to int.
        if orig > other:
            with open(f'{out_dir}/{other_file}', 'r') as file:
                data = json.load(file)
                try:
                    timout_detected = (data['dsearch']['timeout'] == 'true')
                except KeyError:
                    continue
                if timout_detected:
                    print(f'WARNING: Timeout detected in {other_file}! Skipping {filename} ...')
                    return True
    return False


def main(
        args: argparse.Namespace,
):
    cnt = 0
    run_contexts = list(args.contexts) if args.contexts is not None else []
    run_subset_ids = [int(subset_id) for subset_id in args.subset_ids] if args.subset_ids is not None else None
    run_instance_ids = [int(instance_id) for instance_id in args.instance_ids] if args.instance_ids is not None else None
    run_init_ids = [int(init_id) for init_id in args.init_ids] if args.init_ids is not None else None
    dataset = dt.fread(args.dataset)
    contexts = dt.unique(dataset[:, 'context']).to_list()[0][::-1]
    for context in contexts:
        if context not in run_contexts:
            continue
        dataset_context = dataset[f.context == context, :]
        subset_ids = dt.unique(dataset_context[:, 'subset_id']).to_list()[0]
        for subset_id in subset_ids:
            if run_subset_ids is not None and subset_id not in run_subset_ids:
                continue
            dataset_subset = dataset_context[f.subset_id == subset_id, :]
            subset_name = dataset_subset[:, 'subset_name'].to_list()[0][0]
            instance_ids = dataset_subset[:, 'instance_id'].to_list()[0]
            for instance_id in instance_ids:
                if run_instance_ids is not None and instance_id not in run_instance_ids:
                    continue
                for ablation_guards in [g for g in ablation_guard_methods] if args.do_ablation else [None]:
                    inst = dataset_subset[f.instance_id == instance_id, :]
                    assert inst.nrows == 1, f'Instance {context}-{subset_id}-{instance_id} not unique!'
                    map_name = inst[:, 'map_name'].to_list()[0][0]
                    vis_radius = inst[:, 'vis_radius'].to_list()[0][0]
                    redundancy = inst[:, 'redundancy'].to_list()[0][0]
                    agp_n = inst[:, 'agp_n'].to_list()[0][0]
                    map_width = inst[:, 'lim_x_max'].to_list()[0][0] - inst[:, 'lim_x_min'].to_list()[0][0]
                    map_height = inst[:, 'lim_y_max'].to_list()[0][0] - inst[:, 'lim_y_min'].to_list()[0][0]
                    map_diag = math.sqrt(map_width ** 2 + map_height ** 2)
                    max_sensing_dist = min(vis_radius / 2.0, map_diag / 100.0)
                    coverage = inst[:, 'target_regions.min_coverage_ratio'].to_list()[0][0]
                    do_filtering = inst[:, 'process_coverage.filtered'].to_list()[0][0]
                    bucket_ratio = float(inst[:, 'target_regions_bucketing.bucket_ratio_in'].to_list()[0][0])
                    if ablation_guards is not None:
                        guard_methods_str = ablation_guards
                    else:
                        guard_methods = []
                        guard_method_id = 1
                        while True:
                            method_key_id = f'guards_{guard_method_id}.method'
                            if method_key_id not in inst.names:
                                break
                            method = inst[:, method_key_id].to_list()[0][0]
                            guard_methods.append(method)
                            guard_method_id += 1
                        guard_methods_str = ' '.join(guard_methods) + ' --filter' if do_filtering else ''
                    sample_arc_edges_angle = inst[:, 'sample_arc_edges_angle'].to_list()[0][0]
                    out_dir = f'{args.out_dir}'
                    out_dir = f'{out_dir}/{context}'
                    out_dir = f'{out_dir}/{subset_id:02}_{subset_name}'
                    out_dir = f'{out_dir}/{instance_id:02}_{map_name}_{vis_radius:.2f}'.replace('.', '-')
                    program_args = ''
                    program_args = f'{program_args} --map_name {map_name}'
                    program_args = f'{program_args} --vis_radius {vis_radius}'
                    program_args = f'{program_args} --coverage {coverage}'
                    program_args = f'{program_args} --guards_seed_all 42'
                    program_args = f'{program_args} --guards_ratio_all {coverage}'
                    program_args = f'{program_args} --sample_arc_edges_angle {sample_arc_edges_angle}'
                    program_args = f'{program_args} --target_bucket_ratio {bucket_ratio}'
                    program_args = f'{program_args} --weight_bucket_ratio {bucket_ratio}'
                    program_args = f'{program_args} --cycle 0'
                    guards_str = re.sub(r'\s+', ' ', guard_methods_str)
                    guards_str = guards_str.replace(' ', '__')
                    guards_str = guards_str.replace('__--', '--')
                    guards_str = guards_str.replace('guards_', '')
                    if args.save_guards:
                        program_args = f'{program_args} --agp'
                        program_args = f'{program_args} --record_map_properties'
                        program_args = f'{program_args} --record_coverage_redundancy'
                        program_args = f'{program_args} --guards {guard_methods_str}'
                        program_args = f'{program_args} --out_dir {out_dir}'
                        program_args = f'{program_args} --out_file guards_{guards_str}_records.json'
                        program_args = f'{program_args} --save_guards guards_{guards_str}.txt'
                        cmd = f'{args.exec} {program_args}'
                        cnt += 1
                        run(cmd, args.dry_run, cnt)
                    else:
                        program_args = f'{program_args} --load_guards {out_dir}/guards_{guards_str}.txt'
                        program_args = f'{program_args} --precomp_reflex'
                        program_args = f'{program_args} --precomp_cities'
                        program_args = f'{program_args} --dsearch_cont_obj 1'
                        program_args = f'{program_args} --dsearch_max_sensing_dist {max_sensing_dist}'
                        for init_id, init_location in init_locations.items():
                            if run_init_ids is not None and init_id not in run_init_ids:
                                continue
                            args_il = cp.deepcopy(program_args)
                            args_il = f'{args_il} --init_str {init_location}'
                            out_dir_final = f'{out_dir}/{init_id:02}_{init_location}'
                            args_il = f'{args_il} --out_dir {out_dir_final}'
                            for method in methods if not args.do_ablation else methods_for_guard_ablation:
                                args_method = cp.deepcopy(args_il)
                                method_str = re.sub(r'\s+', ' ', method)
                                args_method = f'{args_method} --dsearch {method_str}'
                                time_limit_multiplier = None
                                if method.startswith('milaps'):
                                    time_limit_multiplier = time_limit_multiplier_milaps
                                elif method.startswith('greedy'):
                                    time_limit_multiplier = time_limit_multiplier_greedy
                                if time_limit_multiplier is not None:
                                    if args.do_ablation: 
                                        args_method = f'{args_method} --dsearch_time_limit {time_limit_multiplier * agp_n}'
                                    else:
                                        args_method = f'{args_method} --dsearch_time_limit_multiplier {time_limit_multiplier}'
                                method_str = f'{guards_str} {method_str}'
                                method_str = method_str.replace(' ', '__')
                                method_str = method_str.replace('__--', '--')
                                method_str = method_str.replace('/', '_over_')
                                method_str = method_str.replace('*', '_times_')
                                method_str = method_str.replace('dsearch_milaps_', '')
                                method_str = method_str.replace('dsearch_greedy_', '')
                                method_str = method_str.replace('milaps_seed', 'seed')
                                method_str = method_str.replace('intermediate_solutions', 'interm_sols')
                                out_file_final = f'{method_str}.json'
                                args_method = f'{args_method} --out_file {out_file_final}'
                                cmd = f'{args.exec} {args_method}'
                                if timeout is not None:
                                    cmd = f'timeout {timeout} {cmd}'
                                if os.path.exists(out_dir_final):
                                    other_files = os.listdir(out_dir_final)
                                    if not args.overwrite and out_file_final in other_files:
                                        print(f'WARNING: {out_file_final} already exists! Skipping...')
                                        continue
                                    if args.skip_timeouts and detect_timeout(out_dir_final, out_file_final, other_files):
                                        continue
                                cnt += 1
                                run(cmd, args.dry_run, cnt)


if __name__ == '__main__':
    main(args_parser.parse_args())
