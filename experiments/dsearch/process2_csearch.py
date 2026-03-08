#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse

import copy as cp
from multiprocessing.managers import all_methods

import numpy as np

import datatable as dt
from datatable import f

from pathlib import Path

import seaborn as sns
import matplotlib.pyplot as plt


def args_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, help='Input table in CSV format.')
    parser.add_argument('-d', '--out_dir', type=str, required=True, help='Output directory.')
    return parser


def process_milaps(tab):
    rows_out = []
    for row_id in range(tab.nrows):
        row = tab[row_id, :]
        subset_id = row['subset_id'].to_list()[0][0]
        subset = row['subset'].to_list()[0][0]
        instance_id = row['instance_id'].to_list()[0][0]
        instance = row['instance'].to_list()[0][0]
        init_id = row['init_id'].to_list()[0][0]
        init = row['init'].to_list()[0][0]
        guards_method = row['guards_method'].to_list()[0][0]
        guards_n = row['guards_n'].to_list()[0][0]
        guards_time = row['guards_time'].to_list()[0][0]
        problem = row['dsearch.problem'].to_list()[0][0]
        weights = row['dsearch.weights'].to_list()[0][0]
        replan_count = row['dsearch.replan_count'].to_list()[0][0]
        replan_multiplier = row['dsearch.replan_period_multiplier'].to_list()[0][0]
        replan_cont_policy = row['dsearch.replan_cont_policy'].to_list()[0][0]
        name_flags = ['Milaps']
        if problem == 'tdp':
            name_flags += [f'Const']
        else:
            weights_name = {
                'vis_area': 'Vis',
                'disjoint_fair_split': 'DisSplit',
                'disjoint_max_weight': 'DisMaxW',
                'disjoint_greedy': 'DisGreedy',
            }[weights]
            name_flags += [f'{weights_name}']
        if replan_count != -1:
            name_flags += [f'R{replan_count}']
        if replan_multiplier != 1:
            name_flags += [f'{replan_multiplier:0.4}']
        if replan_cont_policy:
            name_flags += ['ETS']
        method_name = '-'.join(name_flags) if len(name_flags) > 0 else 'default'
        runtime_overhead = 0.0
        runtime_overhead += float(row['time_guards'].to_list()[0][0]) if row['time_guards'].to_list()[0][0] is not None else 0
        runtime_overhead += float(row['vis_graph_reflex.time_total'].to_list()[0][0]) if row['vis_graph_reflex.time_total'].to_list()[0][0] is not None else 0
        runtime_overhead += float(row['shortest_paths_reflex.time_total'].to_list()[0][0]) if row['shortest_paths_reflex.time_total'].to_list()[0][0] is not None else 0
        runtime_overhead += float(row['vis_graph_cities.time_total'].to_list()[0][0]) if row['vis_graph_cities.time_total'].to_list()[0][0] is not None else 0
        runtime_overhead += float(row['shortest_paths_cities.time_total'].to_list()[0][0]) if row['shortest_paths_cities.time_total'].to_list()[0][0] is not None else 0
        runtime_overhead += float(row['dsearch.time_milaps_costs'].to_list()[0][0]) if row['dsearch.time_milaps_costs'].to_list()[0][0] is not None else 0
        runtime_overhead += float(row['dsearch.time_milaps_weights'].to_list()[0][0]) if row['dsearch.time_milaps_weights'].to_list()[0][0] is not None else 0
        runtime_overhead += float(row['dsearch.time_init_milaps'].to_list()[0][0]) if row['dsearch.time_init_milaps'].to_list()[0][0] is not None else 0
        costs = np.array([float(cost) for cost in row['dsearch.all_solutions_costs'].to_list()[0][0].split(',')])
        costs2 = np.array([float(cost) for cost in row['dsearch.all_solutions_costs_fast'].to_list()[0][0].split(',')])
        runtimes = np.array([float(time) for time in row['dsearch.all_solutions_runtimes'].to_list()[0][0].split(',')])
        runtimes2 = np.array([float(time) for time in row['dsearch.all_solutions_runtimes_with_cost_fast'].to_list()[0][0].split(',')])
        ref_cost = row['dsearch.ref_solution_cost'].to_list()[0][0]
        time_limit = row['dsearch.time_limit_final'].to_list()[0][0]
        assert len(costs) == len(costs2) == len(runtimes) == len(runtimes2), f'Length mismatch: {len(costs)} {len(costs2)} {len(runtimes)} {len(runtimes2)}'
        for improving_only in [False, True]:
            costs_final = cp.deepcopy(costs)
            runtimes_final = cp.deepcopy(runtimes) if not improving_only else cp.deepcopy(runtimes2)
            runtimes_final += runtime_overhead
            if improving_only:
                for i in range(1, len(costs)):
                    if costs2[i - 1] < costs2[i]:
                        costs2[i] = costs2[i - 1]
                        costs_final[i] = costs_final[i - 1]
            opt_gaps = 100.0 * (costs_final - ref_cost) / ref_cost
            runtimes_final = runtimes_final / time_limit
            x = np.linspace(0, 2, 201)
            y = np.interp(x, runtimes_final, opt_gaps, left=1e12)
            tab_row = dt.Frame(
                {
                    'runtime': x,
                    'opt_gap': y,
                }
            )
            tab_row['subset_id'] = subset_id
            tab_row['subset'] = subset
            tab_row['instance_id'] = instance_id
            tab_row['instance'] = instance
            tab_row['init_id'] = init_id
            tab_row['init'] = init
            tab_row['method'] = method_name
            tab_row['improving'] = '+' if improving_only else ''
            tab_row['guards_method'] = guards_method
            tab_row['guards_n'] = guards_n
            tab_row['guards_time'] = guards_time
            rows_out.append(tab_row)
    tab_out = dt.rbind(rows_out)
    return tab_out


def process_greedy(tab):
    rows_out = []
    for row_id in range(tab.nrows):
        row = tab[row_id, :]
        subset_id = row['subset_id'].to_list()[0][0]
        subset = row['subset'].to_list()[0][0]
        instance_id = row['instance_id'].to_list()[0][0]
        instance = row['instance'].to_list()[0][0]
        init_id = row['init_id'].to_list()[0][0]
        init = row['init'].to_list()[0][0]
        guards_method = row['guards_method'].to_list()[0][0]
        guards_n = row['guards_n'].to_list()[0][0]
        guards_time = row['guards_time'].to_list()[0][0]
        lookahead = row['dsearch.lookahead'].to_list()[0][0]
        name_flags = ['UGreedy']
        name_flags += ['A'] if lookahead else ['1']
        method_name = '-'.join(name_flags) if len(name_flags) > 0 else 'default'
        runtime = 0
        runtime += float(row['time_guards'].to_list()[0][0]) if row['time_guards'].to_list()[0][0] is not None else 0
        runtime += float(row['vis_graph_reflex.time_total'].to_list()[0][0]) if row['vis_graph_reflex.time_total'].to_list()[0][0] is not None else 0
        runtime += float(row['shortest_paths_reflex.time_total'].to_list()[0][0]) if row['shortest_paths_reflex.time_total'].to_list()[0][0] is not None else 0
        runtime += float(row['vis_graph_cities.time_total'].to_list()[0][0]) if row['vis_graph_cities.time_total'].to_list()[0][0] is not None else 0
        runtime += float(row['shortest_paths_cities.time_total'].to_list()[0][0]) if row['shortest_paths_cities.time_total'].to_list()[0][0] is not None else 0
        runtime += float(row['dsearch.time_define_functions'].to_list()[0][0]) if row['dsearch.time_define_functions'].to_list()[0][0] is not None else 0
        runtime += float(row['dsearch.time_bucketize_regions'].to_list()[0][0]) if row['dsearch.time_bucketize_regions'].to_list()[0][0] is not None else 0
        runtime += float(row['dsearch.time_solve_greedy'].to_list()[0][0]) if row['dsearch.time_solve_greedy'].to_list()[0][0] is not None else 0
        ref_cost = row['dsearch.ref_solution_cost'].to_list()[0][0]
        time_limit = row['dsearch.time_limit_final'].to_list()[0][0]
        opt_gap = 100.0 * (float(row['dsearch.solution_cost'].to_list()[0][0]) - ref_cost) / ref_cost
        runtime = runtime / (time_limit / 2)
        tab_row = dt.Frame(
            {
                'runtime': [runtime],
                'opt_gap': [opt_gap],
                'subset_id': [subset_id],
                'subset': [subset],
                'instance_id': [instance_id],
                'instance': [instance],
                'init_id': [init_id],
                'init': [init],
                'method': [method_name],
                'improving': [''],
                'guards_method': [guards_method],
                'guards_n': [guards_n],
                'guards_time': [guards_time],
            }
        )
        rows_out.append(tab_row)
    tab_out = dt.rbind(rows_out)
    return tab_out


def plot_opt_gap_vs_runtime(
        tab_greedy,
        tab_milaps,
        subset,
        legend=True,
        y_axis=True,
        ax=None,
        guards_ablation=False,
):
    all_methods = []
    if not guards_ablation:
        all_methods += dt.unique(tab_greedy['method']).to_list()[0]
    all_methods += dt.unique(tab_milaps['method']).to_list()[0]
    methods_sorted = []
    general_methods = ['UGreedy', 'Milaps-Const', 'Milaps-Vis', 'Milaps-DisSplit', 'Milaps-DisMaxW', 'Milaps-DisGreedy']
    greedy_methods_sorted = sorted([m for m in all_methods if m.startswith('UGreedy')])
    for method in general_methods:
        methods_sorted += [(method, sorted([m for m in all_methods if m.startswith(method)]))]
    basic_palette = sns.color_palette('bright', 10)
    basic_palette = [
        basic_palette[6],
        basic_palette[4],
        basic_palette[1],
        basic_palette[2],
        basic_palette[3],
        basic_palette[0],
    ]
    palette = {}
    for i in range(len(methods_sorted)):
        methods = methods_sorted[i][1]
        c = basic_palette[i]
        n_methods = len(methods)
        light_palette = sns.light_palette(c, as_cmap=True)
        dark_palette = sns.dark_palette(c, as_cmap=True, reverse=True)
        ratios = np.linspace(0, 2, n_methods + 2)[1:-1]
        if len(ratios) == 3:
            ratios = [0.4, 1.0, 1.6]
        for j, method in enumerate(methods):
            ratio = ratios[j]
            if ratio <= 1.0:
                palette[method] = light_palette(ratio)
            else:
                palette[method] = dark_palette(ratio - 1.0)
    if not guards_ablation:
        ax = sns.scatterplot(
            ax=ax,
            data=tab_greedy.to_pandas(),
            x='runtime',
            y='opt_gap',
            hue='method',
            style='method',
            hue_order=greedy_methods_sorted,
            style_order=greedy_methods_sorted,
            palette=palette,
            # s=30,
            # alpha=0.7,
            zorder=20,
            edgecolor='k',
            linewidth=1.5,
        )
    milaps_methods_sorted = []
    for m, ms in methods_sorted:
        if m.startswith('Milaps'):
            milaps_methods_sorted += ms
    if not guards_ablation:
        ax = sns.lineplot(
            ax=ax,
            data=tab_milaps.to_pandas(),
            x='runtime',
            y='opt_gap',
            hue='method',
            hue_order=milaps_methods_sorted,
            style='improving',
            palette=palette,
            # linewidth=1,
            errorbar=None,
            zorder=10,
            dashes={'+': (1, 1.5), '': (1, 0)},
        )
    else:
        guards_methods_sorted = [
            'IRS',
            'DSk-16',
            'DSk-64',
            'KA',
            'AHR-KA',
            'AHR-KA,RV',
        ]
        ax = sns.lineplot(
            ax=ax,
            data=tab_milaps.to_pandas(),
            x='runtime',
            y='opt_gap',
            hue='guards_method',
            hue_order=guards_methods_sorted,
            palette=reversed(sns.color_palette('bright', n_colors=6)),
            errorbar=None,
            zorder=10,
        )
    subset_parts = subset.split('_')
    subset_id = int(subset_parts[0])
    subset_size_parts = subset_parts[1].split('-')
    subset_size_min = int(subset_size_parts[0])
    subset_size_max = int(subset_size_parts[1])
    subset_overlap_parts = subset_parts[2].split('-')
    subset_overlap_min = int(subset_overlap_parts[0])
    subset_overlap_max = int(subset_overlap_parts[1])
    if not guards_ablation:
        title = f'Subset {subset_id} ($n_G$: {subset_size_min}-{subset_size_max}, $o_G$: {subset_overlap_min}-{subset_overlap_max})'
    else:
        title = f'Guards Ablation: Milaps-DisGreedy on Subset {subset_id}'
    ax.set_title(title)
    ax.set_yscale('symlog', linthresh=1, linscale=0.3)
    ax.set_xticks([0, 1, 2, 3], ['0', '1', '2', '3'])
    ax.set_xticks([0.25, 0.5, 0.75, 1.25, 1.5, 1.75, 2.25, 2.5, 2.75], minor=True)
    ax.set_yticks([-10, -1, 0, 1, 10, 100], ['-10', '-1', '0', '1', '10', '100'])
    ax.set_yticks([-9, -8, -7, -6, -5, -4, -3, -2, 2, 3, 4, 5, 6, 7, 8, 9, 20, 30, 40, 50, 60, 70, 80, 90, 200, 300, 400, 500, 600, 700, 800, 900], minor=True)
    if not guards_ablation:
        ax.set_ylim(-0.2, 200)
    else:
        ax.set_ylim(-3, 20)
    ax.set_xlim(-0.05, 2.05)
    handles, labels = plt.gca().get_legend_handles_labels()
    new_labels = []
    new_handles = []
    for i in range(len(labels)):
        handle = handles[i]
        label = labels[i]
        if label == 'improving':
            continue
        if label == 'UGreedy-A' or label == 'UGreedy-1' or label == 'Milaps-Const' or label == 'Milaps-Vis':
            label = label + ' (BL)'
        label = label.replace('Milaps-', ' -')
        label = label.replace('method', 'Milaps')
        new_labels.append(label)
        new_handles.append(handle)
    if not guards_ablation:
        ax.legend(new_handles, new_labels,
                  loc='upper left', bbox_to_anchor=(1.0, 1.0), ncol=1, title='Method', handletextpad=0.2, labelspacing=0.4, borderpad=0.2, frameon=False)
    else:
        ax.legend(new_handles, new_labels,
                  loc='upper left', bbox_to_anchor=(1.0, 1.0), ncol=1, title='Guards', handletextpad=0.2, labelspacing=0.4, borderpad=0.2, frameon=False)
    if not guards_ablation:
        ax.set_xlabel('Runtime $\mathrm{Rel}(t)$ [1]', labelpad=-1)
    else:
        ax.set_xlabel('$\mathrm{Rel}(t)$ [1]')
    if y_axis:
        if not guards_ablation:
            ax.set_ylabel('Solution Quality $\mathrm{Gap}(\mathrm{E})$ [%]', labelpad=-4)
        else:
            ax.set_ylabel('$\mathrm{Gap}(\mathrm{E})$ [%]')
    else:
        ax.set_ylabel('')
    if not legend:
        ax.get_legend().remove()
    ax.grid(which='major', linestyle='-', linewidth='0.75', color='black', alpha=0.2)
    ax.grid(which='minor', linestyle='-', linewidth='0.75', color='black', alpha=0.2)


def main(args):
    tab = dt.fread(args.input)
    tab_guards = tab[f['dsearch.method'] == '', :]  # Separate guard results.
    del tab[f['dsearch.method'] == '', :]  # Remove guard results.
    print('Processing Guards...')
    tab['time_guards'] = 0.0
    tab_guards['guards_name'] = ''
    for row_id in range(tab_guards.nrows):
        row = tab_guards[row_id, :]
        guards_1 = row['guards_1.method'].to_list()[0][0]
        n_dual_samples = row['guards_1.param.n_dual_samples'].to_list()[0][0]
        guards_2 = row['guards_2.method'].to_list()[0][0]
        filtered = row['process_coverage.filtered'].to_list()[0][0]
        guards_name = f'{guards_1}'
        if n_dual_samples is not None:
            guards_name += f'_n_dual={n_dual_samples}'
        if guards_2 != '':
            guards_name += f'_{guards_2}'
        if filtered:
            guards_name += '_filtered'
        tab_guards[row_id, 'guards_name'] = guards_name
        tab_guards[row_id, 'guards_time'] = float(row['agp_time'].to_list()[0][0])
        tab_guards[row_id, 'guards_n'] = int(row['agp_n'].to_list()[0][0])
    for row_id in range(tab.nrows):
        row = tab[row_id, :]
        map_name = row['map.name'].to_list()[0][0]
        vis_radius = row['vis_radius'].to_list()[0][0]
        guards_file = row['load_guards.file'].to_list()[0][0]
        guards_file = guards_file.split('/')[-1]
        guards_file = guards_file.split('.')[0]
        guards_file = guards_file.replace('guards_', '')
        guards_file = guards_file.replace('--', '__')
        guards = guards_file.split('__')
        filtered = (guards[-1] == 'filter')
        if filtered:
            guards = guards[:-1]
        n_dual_samp = None
        for i in range(len(guards)):
            if guards[i] == 'cov_dual_samp':
                n_dual_samp = int(guards[i + 1])
                guards = guards[:i] + guards[i + 2:]
                break
        guards_name = f'{guards[0]}'
        if n_dual_samp is not None:
            guards_name += f'_n_dual={n_dual_samp}'
        if len(guards) > 1:
            guards_name += f'_{guards[1]}'
        if filtered:
            guards_name += '_filtered'
        tab_guards_row = tab_guards[(f['map.name'] == map_name) & (f['vis_radius'] == vis_radius) & (f['guards_name'] == guards_name), :]
        assert tab_guards_row.nrows == 1, f'Row not found or there are multiple rows: {tab_guards_row.nrows} {map_name} {vis_radius} {guards_name}'
        tab[row_id, 'guards_method'] = guards_name
        tab[row_id, 'guards_time'] = tab_guards_row[0, 'guards_time']
        tab[row_id, 'guards_n'] = tab_guards_row[0, 'guards_n']
    tab[f['guards_method'] == 'ka', 'guards_method'] = 'KA'
    tab[f['guards_method'] == 'cov-inf', 'guards_method'] = 'IRS'
    tab[f['guards_method'] == 'ka_filtered', 'guards_method'] = 'AHR-KA'
    tab[f['guards_method'] == 'ka_reflex_filtered', 'guards_method'] = 'AHR-KA,RV'
    tab[f['guards_method'] == 'cov-dual_n_dual=16', 'guards_method'] = 'DSk-16'
    tab[f['guards_method'] == 'cov-dual_n_dual=64', 'guards_method'] = 'DSk-64'
    tab_timeouts = tab[(f['dsearch.timeout'] != None) & (f['dsearch.timeout']), :]  # Separate timeout results.
    tab = tab[(f['dsearch.timeout'] == None) | (~f['dsearch.timeout']), :]  # Remove timeout results.
    timout_methods = dt.unique(tab_timeouts['dsearch.method']).to_list()[0]
    for subset_id in dt.unique(tab_timeouts['subset_id']).to_list()[0]:
        subset_tab_timeouts = tab_timeouts[f['subset_id'] == subset_id, :]
        n_timeouts = subset_tab_timeouts.nrows
        methods_timeouts = dt.unique(subset_tab_timeouts['dsearch.method']).to_list()[0]
        lookahead_timeouts = dt.unique(subset_tab_timeouts['dsearch.lookahead']).to_list()[0]
        print(subset_id, n_timeouts, methods_timeouts, lookahead_timeouts)
    # Get minimum solution cost per instance for each row.
    for row_id in range(tab.nrows):
        row = tab[row_id, :]
        cost_candidates = [float(row['dsearch.solution_cost'].to_list()[0][0])]
        for cost in row['dsearch.all_solutions_costs'].to_list()[0][0].split(','):
            if cost != '':
                cost_candidates.append(float(cost))
        tab[row_id, 'dsearch.min_solution_cost'] = min(cost_candidates)
    for subset_id in dt.unique(tab['subset_id']).to_list()[0]:
        tab_subset = tab[f['subset_id'] == subset_id, :]
        for instance_id in dt.unique(tab_subset['instance_id']).to_list()[0]:
            tab_instance = tab_subset[f['instance_id'] == instance_id, :]
            for init_id in dt.unique(tab_instance['init_id']).to_list()[0]:
                tab_init = tab_instance[f['init_id'] == init_id, :]
                tab_init = tab_init[f['guards_method'] == 'AHR-KA,RV', :]
                min_cost = dt.min(tab_init['dsearch.min_solution_cost']).to_list()[0][0]
                tab[(f['subset_id'] == subset_id)
                    & (f['instance_id'] == instance_id)
                    & (f['init_id'] == init_id),
                'dsearch.ref_solution_cost'] = min_cost
    print('Processing Milaps...')
    tab_milaps = tab[f['dsearch.method'] == 'milaps', :]  # Separate Milaps methods.
    tab_milaps = process_milaps(tab_milaps)
    ablation_subsets = []
    tab_milaps_ablation = dt.Frame()
    for subset_id in dt.unique(tab_milaps['subset_id']).to_list()[0]:
        tab_milaps_dis_greedy = tab_milaps[(f['subset_id'] == subset_id) & (f['method'] == 'Milaps-DisGreedy') & (f['improving'] == ''), :]
        n_guard_methods = len(dt.unique(tab_milaps_dis_greedy['guards_method']).to_list()[0])
        if n_guard_methods > 1:
            ablation_subsets.append(subset_id)
            tab_milaps_ablation = dt.rbind(tab_milaps_ablation, tab_milaps_dis_greedy)
    tab_milaps = tab_milaps[f['guards_method'] == 'AHR-KA,RV', :]
    print('Processing Greedy...')
    tab_greedy = tab[f['dsearch.method'] == 'greedy', :]  # Separate Greedy methods.
    tab_greedy = process_greedy(tab_greedy)
    print('Plotting...')
    Path(args.out_dir).mkdir(parents=True, exist_ok=True)
    # Figure per subset.
    for subset_id in dt.unique(tab_milaps['subset_id']).to_list()[0]:
        sns.set_style('ticks')
        sns.set_context('talk')
        plt.figure(figsize=(8, 8))
        tab_milaps_subset = tab_milaps[f['subset_id'] == subset_id, :]
        tab_greedy_subset = tab_greedy[f['subset_id'] == subset_id, :]
        subset = tab_milaps_subset[0, 'subset']
        plot_opt_gap_vs_runtime(tab_greedy_subset, tab_milaps_subset, subset)
        out_file = f'csearch_{subset_id}.pdf'
        plt.savefig(f'{args.out_dir}/{out_file}', bbox_inches='tight', dpi=300)
    # Figure with multiple subsets.
    subfig_subset_id = [6, 3, 15]
    sns.set_style('ticks')
    sns.set_context('talk')
    fig, axs = plt.subplots(1, len(subfig_subset_id), figsize=(len(subfig_subset_id) * 8, 8))
    fig.subplots_adjust(
        wspace=0.13,
        hspace=0.0,
    )
    for i, subset_id in enumerate(subfig_subset_id):
        tab_milaps_subset = tab_milaps[f['subset_id'] == subset_id, :]
        tab_greedy_subset = tab_greedy[f['subset_id'] == subset_id, :]
        subset = tab_milaps_subset[0, 'subset']
        plot_opt_gap_vs_runtime(tab_greedy_subset, tab_milaps_subset, subset,
                                legend=(i == len(subfig_subset_id) - 1),
                                y_axis=(i == 0),
                                ax=axs[i])
    out_file = 'csearch'
    for subset_id in subfig_subset_id:
        out_file += f'_{subset_id}'
    out_file += '.pdf'
    plt.savefig(f'{args.out_dir}/{out_file}', bbox_inches='tight', dpi=300, pad_inches=0.01)
    for subset_id in ablation_subsets:
        tab_subset = tab_milaps_ablation[f['subset_id'] == subset_id, :]
        tab_n_guards = tab_subset[:, {'guards_n': dt.mean(f['guards_n']), 'guards_time': dt.mean(f['guards_time'])}, dt.by(f['guards_method'])]
        tab_n_guards = tab_n_guards[:, :, dt.sort(f['guards_n'])]
        subset = tab_subset[0, 'subset']
        sns.set_style('ticks')
        sns.set_context('talk')
        plt.figure(figsize=(8, 3))
        plot_opt_gap_vs_runtime(None, tab_subset, subset, guards_ablation=True)
        out_file = f'guards_ablation_{subset_id}.pdf'
        plt.savefig(f'{args.out_dir}/{out_file}', bbox_inches='tight', dpi=300)


if __name__ == '__main__':
    main(args_parser().parse_args())
