#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# python3 process1.py -i data/val  --flag val  -o data/maps.csv
# python3 process1.py -i data/test --flag test -o data/maps.csv --append

import json
import argparse

from pathlib import Path

import datatable as dt

from json_normalize import json_normalize


def args_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input_dir', type=str, help='Directory with experimental data.')
    parser.add_argument('-o', '--output', type=str, help='Output table in CSV format.')
    parser.add_argument('--append', default=False, action='store_true', help="Append to the end of the CSV table.")
    parser.add_argument('--flag', type=str, help='Flag to be added to the table.')
    return parser


def json_list_to_str(data):
    if isinstance(data, dict):
        for key, value in data.items():
            if isinstance(value, list):
                value = ','.join(value)
                data[key] = value
            json_list_to_str(value)


def process_results(
        data_dir: str,
):
    print(f'PROCESSING DATA: {data_dir} ...')
    files = [str(path.resolve()) for path in Path(data_dir).rglob('*.json')]
    n_files = len(files)
    print(f'N files: {n_files}')
    cnt = 0
    tab_main = dt.Frame()
    for file in files:
        cnt = cnt + 1
        tab = dt.Frame([{'file': file}])
        with open(file, 'r') as f:
            print(f'{cnt}/{n_files}: {file}')
            data = json.load(f)
            json_list_to_str(data)
            data = json_normalize(data)
            data = list(data)[0]
            for key, value in data.items():
                tab[key] = value
            if not file.endswith('records.json'):
                run_info = file.split("experiments/dsearch/data")[1].split("/")[3:6]
                if len(run_info) == 3:
                    if run_info[2].endswith('.json'):
                        run_info[2] = run_info[1]
                        run_info[1] = run_info[0]
                        run_info[0] = ''
                    tab['subset'] = run_info[0] if run_info[0] != '' else 'size10'
                    tab['subset_id'] = int(run_info[0].split('_')[0]) if run_info[0] != '' else -1
                    tab['instance'] = run_info[1]
                    tab['instance_id'] = int(run_info[1].split('_')[0])
                    tab['instance'] = run_info[1]
                    tab['instance_id'] = int(run_info[1].split('_')[0])
                    tab['init'] = run_info[2]
                    tab['init_id'] = int(run_info[2].split('_')[0])
        tab_main = dt.rbind([tab_main, tab], force=True)
    return tab_main


def main(args):
    tab = process_results(args.input_dir)
    if args.flag:
        tab['flag'] = args.flag
    tab.to_csv(args.output, append=args.append)


if __name__ == '__main__':
    main(args_parser().parse_args())
