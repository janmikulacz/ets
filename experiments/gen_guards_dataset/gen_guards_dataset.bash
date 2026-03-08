#!/usr/bin/env bash

# mamba activate datatable

python gen_guards.py --instances maps_info.txt --out_dir data
python process1.py -i data -o data/guards_data.csv
python process2.py -i data/guards_data.csv --reduce data/guards_data_reduced.csv
python process2.py -i data/guards_data_reduced.csv -o guards_dataset.csv

# rm data/guards_data.csv # no longer needed
# rm data/guards_data_reduced.csv # no longer needed

# mamba deactivate