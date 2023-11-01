#!/bin/bash
# This script creates simulation workflows with Snakemake and NEST.
# These workflows produce data and figures described in the main documentation.

# Create list of workflow folders
snakes=("snake_gs-static" \
       "snake_gs-stp" \
       "snake_th-static" \
       "snake_th-stp" \
       "snake_ctypestim-static" \
       "snake_ctypestim-stp" \
       "snake_ctypestim-l4" \
       "snake_wr-stp")

# Create workflow folders
# Files are copied from templates in ./snakemake/
for snake in "${snakes[@]}"; do
  mkdir -p $snake
  rsync -au snakemake/*.json snakemake/*.py snakemake/*.sh snakemake/*.yml  $snake
  rsync -a snakemake/$snake/Snakefile $snake
done

# Then, Snakemake workflows can be executed with such commands:
# cd snake_gs-static
# srun --nodes=1 --ntasks-per-node=1 --cpus-per-task=24 --time=02:00:00 --pty bash -i
# bash snakemake.sh
