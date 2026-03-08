#!/usr/bin/env bash

python run_dsearch.py --dataset guards_dataset.csv --contexts test --out_dir data/dsearch --save_guards
python run_dsearch.py --dataset guards_dataset.csv --contexts test --out_dir data/dsearch
python process1.py -i data/dsearch/test -o data/dsearch/test.csv

python run_csearch.py --dataset guards_dataset.csv --contexts test --out_dir data/csearch --save_guards
python run_csearch.py --dataset guards_dataset.csv --contexts test --out_dir data/csearch
python run_csearch.py --dataset guards_dataset.csv --contexts test --out_dir data/csearch --do_ablation --subset_ids 3 5 10 15 --save_guards
python run_csearch.py --dataset guards_dataset.csv --contexts test --out_dir data/csearch --do_ablation --subset_ids 3 5 10 15
python process1.py -i data/csearch/test -o data/csearch/test.csv
