#!/usr/bin/env bash

python process2_dsearch.py -i data/dsearch/test.csv -d figs/dsearch
python process2_csearch.py -i data/csearch/test.csv -d figs/csearch
