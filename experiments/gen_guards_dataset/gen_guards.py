#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import math

import numpy as np

args_parser = argparse.ArgumentParser()
args_parser.add_argument('--exec', type=str, default='../../build-Release/visis',
                         help='Path to the evaluate_mesh executable.')
args_parser.add_argument('--instances', type=str, required=True,
                         help='Path to the file with the instances names.')
args_parser.add_argument('--out_dir', type=str, default='data', help='Output directory.')
args_parser.add_argument('--dry_run', default=False, action='store_true')
args_parser.add_argument('--seed', type=int, default=42)
args_parser.add_argument('--coverage', type=float, default=0.99999)
args_parser.add_argument('--guards', type=str, default='ka reflex --filter')

vis_radii_rel_default = sorted(list(np.arange(1, 100.25, 0.25)), reverse=True)  # 100, 99.75, 99.5, ..., 1.25, 1


def main(
        args: argparse.Namespace,
):
    instances = args.instances
    out_dir = f'{args.out_dir}'
    cnt = 0
    with open(instances, 'r') as inst_file:
        for line in inst_file.readlines():
            line = line.strip()
            if line.startswith('#'):
                continue  # Ignore commented out instances.
            line_split = line.split()
            inst = line_split[0]
            vis_radius_scalar = float(line_split[1])
            vis_radii_rel = []
            for i in range(2, len(line_split)):
                vis_radii_rel.append(float(line_split[i]))
            if len(vis_radii_rel) == 0:
                vis_radii_rel = vis_radii_rel_default
            for vis_radius_rel in vis_radii_rel:
                vis_radius_rel_str = f'{vis_radius_rel:05.2f}' if vis_radius_rel != math.inf else str(math.inf)
                vis_radius_rel_str = vis_radius_rel_str.replace('.', '_')
                inst_name = f'{inst}_{vis_radius_rel_str}'
                d = vis_radius_scalar * vis_radius_rel / 100.0
                sample_arc_edges_angle = max(math.pi / 32, min(math.pi / 8, math.pi / (2 * d)))  # number of samples: 2pi/arcs_angle=16 for d<=4, 64 for d>=16, 4d otherwise
                program_args = ''
                program_args = f'{program_args} --agp'
                program_args = f'{program_args} --record_map_properties'
                program_args = f'{program_args} --record_coverage_redundancy'
                program_args = f'{program_args} --map_name {inst}'
                program_args = f'{program_args} --vis_radius {d}'
                program_args = f'{program_args} --coverage {args.coverage}'
                program_args = f'{program_args} --guards_seed_all {args.seed}'
                program_args = f'{program_args} --guards_ratio_all {args.coverage}'
                program_args = f'{program_args} --guards {args.guards}'
                program_args = f'{program_args} --out_dir {out_dir}'
                program_args = f'{program_args} --out_file {inst_name}.json'
                program_args = f'{program_args} --sample_arc_edges_angle {sample_arc_edges_angle}'
                program_args = f'{program_args} --target_bucket_ratio 1.0'
                cmd = f'{args.exec} {program_args}'
                cnt += 1
                if args.dry_run:
                    print(f'\nDry run {cnt}: {cmd}')
                else:
                    print(f'\nRunning {cnt}: {cmd}')
                    os.system(cmd)


if __name__ == '__main__':
    main(args_parser.parse_args())
