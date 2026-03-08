#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
from pathlib import Path

import datatable as dt
from datatable import f

import numpy as np

import seaborn as sns
import matplotlib.pyplot as plt


def args_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, help='Input table in CSV format.', required=True)
    return parser


def main(
        args
):
    # map_name
    # n_holes
    # n_points
    # lim_x_min
    # lim_x_max
    # lim_y_min
    # lim_y_max
    # map_info.area
    # vis_radius
    # redundancy
    # agp_n
    # instance_id
    # subset_id
    # subset_name
    # context
    tab = dt.fread(args.input)
    subset_ids = dt.unique(tab[:, 'subset_id']).to_list()[0]
    # Print dataset info.
    dataset_info = ''
    for subset_id in subset_ids:
        tab_subset = tab[f.subset_id == subset_id, :]
        instance_ids = dt.unique(tab_subset[:, 'instance_id']).to_list()[0]
        subset_name = tab_subset[:, 'subset_name'].to_list()[0][0]
        subset_name_info = subset_name.split('_')
        all_sizes = tab_subset[:, 'agp_n'].to_list()[0]
        all_redun = tab_subset[:, 'redundancy'].to_list()[0]
        size_mean = np.mean(all_sizes)
        size_std = np.std(all_sizes)
        redun_mean = np.mean(all_redun)
        redun_std = np.std(all_redun)
        subset_min_size = int(subset_name_info[0].split('-')[0])
        subset_max_size = int(subset_name_info[0].split('-')[1])
        subset_min_redun = int(subset_name_info[1].split('-')[0])
        subset_max_redun = int(subset_name_info[1].split('-')[1])
        dataset_info += f'{subset_id:2}'
        dataset_info += f' & {subset_min_size:,}--{subset_max_size:,} & {size_mean:4,.0f}\,\\textpm{{}}\\,{size_std:2.0f} '
        dataset_info += f' & {subset_min_redun}--{subset_max_redun} & {redun_mean:1.1f}\,\\textpm{{}}\\,{redun_std:1.1f} '
        for i, instance_id in enumerate(instance_ids):
            tab_instance = tab_subset[f.instance_id == instance_id, :]
            vis_radius = tab_instance[:, 'vis_radius'].to_list()[0][0]
            redundancy = tab_instance[:, 'redundancy'].to_list()[0][0]
            size = tab_instance[:, 'agp_n'].to_list()[0][0]
            context = tab_instance[:, 'context'].to_list()[0][0]
            map_name = tab_instance[:, 'map_name'].to_list()[0][0]
            map_name = map_name.replace('_smoothed', '')
            map_name = map_name.replace('_', ' ')
            str_instance = ' & {\\tiny ' if i == 0 else ''
            str_instance += f'\\textbf{{{instance_id}:}} \\textsc{{{map_name}}}: {vis_radius:.2f} ({size:,}, {redundancy:.1f})'
            str_instance += f'; ' if instance_id < len(instance_ids) - 1 else '}'
            dataset_info += f'{str_instance}'
        dataset_info += f' \\\\\n'
    print('Dataset info:')
    print(dataset_info)

    # Print map info.
    map_info = ''
    map_names = dt.unique(tab[:, 'map_name']).to_list()[0]
    map_n_point_pairs = []
    for map_name in map_names:
        tab_map = tab[f.map_name == map_name, :]
        n_points = tab_map[:, 'n_points'].to_list()[0][0]
        map_n_point_pairs.append((map_name, n_points))
    map_n_point_pairs = sorted(map_n_point_pairs, key=lambda x: x[1])
    map_names = [x[0] for x in map_n_point_pairs]
    for i, map_name in enumerate(map_names):
        tab_map = tab[f.map_name == map_name, :]
        n_points = tab_map[:, 'n_points'].to_list()[0][0]
        n_holes = tab_map[:, 'n_holes'].to_list()[0][0]
        lim_x_min = tab_map[:, 'lim_x_min'].to_list()[0][0]
        lim_x_max = tab_map[:, 'lim_x_max'].to_list()[0][0]
        lim_y_min = tab_map[:, 'lim_y_min'].to_list()[0][0]
        lim_y_max = tab_map[:, 'lim_y_max'].to_list()[0][0]
        area = tab_map[:, 'map_info.area'].to_list()[0][0]
        h = lim_y_max - lim_y_min
        w = lim_x_max - lim_x_min
        hw = h * w
        free_space_ratio = area / hw
        map_name_str = map_name.replace('_smoothed', '').replace('_', ' ')
        # map_name_str = f'{{\\tiny \\textsc{{{map_name_str}}}}}'
        map_name_str = f'\\textsc{{{map_name_str}}}'
        map_info += f'{i + 1:2}'
        map_info += f' & {map_name_str:30}'
        map_info += f' & {n_points:5,}'
        map_info += f' & {n_holes:3}'
        map_info += f' & {w:3.0f}'
        map_info += f' & {h:3.0f}'
        hw_str = f'{hw:.2e}'.replace('e+0', 'e+')
        area_str = f'{area:.2e}'.replace('e+0', 'e+')
        map_info += f' & {hw_str:5}'
        map_info += f' & {100 * free_space_ratio:.0f}'
        map_info += f' & {area_str:5}'
        map_info += f' \\\\\n'
    print('Maps info:')
    print(map_info)

    # Draw dataset figure.
    # Create figs directory if it does not exist.
    Path('figs').mkdir(parents=True, exist_ok=True)
    out_path = f'figs/dataset_overview.pdf'
    print(f'Saving dataset overview to {out_path}')
    tab_pd = tab.to_pandas()
    sns.set_style('ticks')
    sns.set_context('poster')
    plt.figure(figsize=(8, 8))
    ax = sns.scatterplot(data=tab_pd, x='agp_n', y='redundancy', style='subset_id', hue='subset_id', palette=sns.color_palette("gist_rainbow", n_colors=16) , s=200, edgecolor='k', linewidth=2.0)
    ax.set_xticks([0, 200, 400, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000], ['0', '200', '400', '600', '800', '1k', '1.2k', '1.4k', '1.6k', '1.8k', '2k'], rotation=30)
    ax.set_yticks([0, 1, 2, 3, 4, 5], ['0', '1', '2', '3', '4', '5'])
    # I need the legend entries to be closer to each other.
    ax.legend(loc='upper right', bbox_to_anchor=(1.0, 1.0), ncol=2, title='Subset ID', handletextpad=0.3, labelspacing=0.3, borderpad=0.3, framealpha=1.0)
    ax.grid()
    ax.set_xlim(0, 2000)
    ax.set_ylim(0, 5)
    ax.set_xlabel('Number of guards $n_{G}$')
    ax.set_ylabel('Overlap ratio $o_{G}$')
    ax.set_title('D-ETS Dataset Overview')
    plt.tight_layout(pad=0.05)
    plt.savefig(out_path, bbox_inches='tight')


if __name__ == '__main__':
    main(args_parser().parse_args())
