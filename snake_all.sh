#!/bin/bash

snakes=("snake_gs-static" "snake_gs-stp" "snake_th-static" "snake_th-stp" "snake_ctypestim-static" "snake_ctypestim-stp" "snake_ctypestim-l4" "snake_wr-stp")

for snake in "${snakes[@]}"; do
  mkdir -p "$snake"
  rsync -au snakemake/cluster.json snakemake/scans.py snakemake/snake.sh snakemake/py38.yml $snake
done
