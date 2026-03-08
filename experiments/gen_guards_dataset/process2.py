#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# python3 process2.py data/maps.csv

import argparse

import math
import copy as cp
from types import new_class

import scipy as sp
import numpy as np

import datatable as dt
from datatable import f

from pathlib import Path

import seaborn as sns
import matplotlib.pyplot as plt

from sklearn import datasets
from sklearn.cluster import KMeans
from sklearn.cluster import SpectralClustering
from sklearn.cluster import DBSCAN
from sklearn.cluster import AgglomerativeClustering


def args_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, help='Input table in CSV format.')
    parser.add_argument('-r', '--reduce', type=str, help='Reduce the number of rows and save the result in CSV format.')
    parser.add_argument('-o', '--output', type=str, help='Output table in CSV format.')
    return parser


def main(args):
    tab = dt.fread(args.input)

    if args.reduce:
        # Remove instances with redundant visibilities.
        tab_new = dt.Frame()
        for map_name in dt.unique(tab['map.name']).to_list()[0]:
            max_vis_radius_rel = dt.max(tab[f['map.name'] == map_name, 'vis_radius_rel']).to_list()[0][0]
            init_redundancy = tab[(f['map.name'] == map_name) & (f.vis_radius_rel == max_vis_radius_rel), 'coverage_redundancy.redundancy'].to_list()[0][0]
            for vis_radius_rel in sorted(dt.unique(tab[f['map.name'] == map_name, 'vis_radius_rel']).to_list()[0], reverse=True):
                redundancy = tab[(f['map.name'] == map_name) & (f.vis_radius_rel == vis_radius_rel), 'coverage_redundancy.redundancy'].to_list()[0][0]
                if redundancy != init_redundancy:
                    tab_new = dt.rbind([tab_new, tab[(f['map.name'] == map_name) & (f.vis_radius_rel <= vis_radius_rel), :]])
                    break
        tab_new.to_csv(args.reduce)
        return

    # Rename some columns.
    tab.names = {
        'map.name': 'map_name',
        'map_info.n_points': 'n_points',
        'map_info.n_holes': 'n_holes',
        'map_info.lim_x_min': 'lim_x_min',
        'map_info.lim_x_max': 'lim_x_max',
        'map_info.lim_y_min': 'lim_y_min',
        'map_info.lim_y_max': 'lim_y_max',
        'coverage_redundancy.redundancy': 'redundancy',
    }

    # Compute map complexity.
    tab['map_complexity'] = (f.n_points - dt.min(f.n_points)) / (dt.max(f.n_points) - dt.min(f.n_points))
    tab = tab[:, :, dt.sort(f.map_complexity)]

    # Compute relative redundancy and relative number of nodes.
    tab['rel_redundancy'] = (f.redundancy - dt.min(f.redundancy)) / (dt.max(f.redundancy) - dt.min(f.redundancy))
    tab['rel_n'] = (f.agp_n - dt.min(f.agp_n)) / (dt.max(f.agp_n) - dt.min(f.agp_n))

    min_unique_maps = 15
    n_clusters_max = 15
    tab_with_subsets = dt.Frame()
    x_max = 2000
    y_max = dt.max(tab['redundancy']).to_list()[0][0]
    x_lower_default, x_upper_default, x_step = 0, 200, 200
    y_lower_default, y_upper_default, y_step = 0.0, 1.0, 1.0
    x_lower, x_upper = x_lower_default, x_upper_default
    subset_id = 0
    while x_lower < x_max:
        y_lower, y_upper = y_lower_default, y_upper_default
        while y_lower <= y_max:
            tab_subset = tab[(f.agp_n >= x_lower) & (f.agp_n < x_upper) & (f.redundancy >= y_lower) & (f.redundancy < y_upper), :]
            unique_maps = dt.unique(tab_subset['map_name']).to_list()[0]
            if len(unique_maps) >= min_unique_maps:

                # Compute distance from midpoint of the subset bounds and sort by it.
                tab_subset['dist_from_midpoint'] = ((f.agp_n - x_lower) / (x_upper - x_lower) - 0.5) ** 2 + ((f.redundancy - y_lower) / (y_upper - y_lower) - 0.5) ** 2
                tab_subset = tab_subset[:, :, dt.sort(f.dist_from_midpoint)]

                # For each unique map, select the instance that has the lowest distance from the midpoint.
                tab_subset_reduced = dt.Frame()
                for map_name in unique_maps:
                    tab_map = tab_subset[f['map_name'] == map_name, :]
                    tab_subset_reduced = dt.rbind([tab_subset_reduced, tab_map[0, :]])
                tab_subset = tab_subset_reduced

                # Compute relative map complexity within the subset.
                tab_subset['rel_map_complexity'] = (f.map_complexity - dt.min(f.map_complexity)) / (dt.max(f.map_complexity) - dt.min(f.map_complexity))

                # Compute clusters based on map complexity with KMeans.
                n_clusters = min(n_clusters_max, len(unique_maps))
                est = KMeans(n_clusters=n_clusters, random_state=42)
                est.fit(tab_subset[:, ['rel_map_complexity']].to_numpy())
                tab_subset['cluster_label'] = np.array([i for i in est.labels_])

                # Select the instance with the highest complexity for each cluster.
                tab_subset_reduced = dt.Frame()
                for label in range(n_clusters):
                    tab_cluster = tab_subset[f.cluster_label == label, :]
                    tab_cluster = tab_cluster[:, :, dt.sort(-f.rel_map_complexity)]
                    tab_subset_reduced = dt.rbind([tab_subset_reduced, tab_cluster[0, :]])
                tab_subset = tab_subset_reduced[:, :, dt.sort(f.rel_map_complexity)]
                tab_subset['instance_id'] = range(0, tab_subset.nrows)

                # Save the subset.
                # subset_name = f'{x_lower:04}-{x_upper:04}_{y_lower:.0f}-{y_upper:.0f}'
                tab_subset['subset_id'] = subset_id
                tab_subset['subset_name'] = f'{x_lower:04}-{x_upper:04}_{y_lower:.0f}-{y_upper:.0f}'
                tab_with_subsets = dt.rbind([tab_with_subsets, tab_subset])
                map_names = [name.replace('_smoothed', '') for name in tab_subset['map_name'].to_list()[0]]
                # print(f'Cluster {subset_name}: {map_names}')
                subset_id += 1
            y_lower = y_upper
            y_upper += y_step
        x_lower = x_upper
        x_upper += x_step
    tab_with_subsets = tab_with_subsets[:, :, dt.sort(f.subset_id, f.map_complexity)]
    tab_with_subsets['context'] = 'test'
    tab_with_subsets[f.instance_id % 5 == 2, 'context'] = 'val'

    tab_with_subsets.to_csv(args.output)

    print(tab_with_subsets[:,
          ['context', 'subset_id', 'subset_name', 'instance_id', 'map_name', 'n_points', 'n_holes', 'vis_radius_rel', 'vis_radius', 'agp_n', 'redundancy']
          ].to_pandas().to_string(float_format='{:.2f}'.format))

    sns.scatterplot(data=tab.to_pandas(), x='agp_n', y='redundancy', legend=False, alpha=0.1, color='gray', s=5)
    sns.scatterplot(data=tab_with_subsets.to_pandas(), x='agp_n', y='redundancy', hue='n_points', palette='flare', style='subset_id', s=50, edgecolor='k')
    # sns.scatterplot(data=tab.to_pandas(), x='agp_n', y='redundancy')
    plt.xticks()
    plt.yticks()
    plt.xticks(list(range(0, 3800, 200)))
    plt.yticks([0] + list(np.arange(y_lower_default, y_max + y_step, y_step)))
    plt.xlim(0, 3600)
    plt.ylim(0, 8)
    plt.grid(which='major', color='black', linestyle=':', linewidth=0.5)
    plt.legend(loc='best', prop={'size': 8})
    # plt.show()


if __name__ == '__main__':
    main(args_parser().parse_args())
