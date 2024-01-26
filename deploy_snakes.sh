#!/bin/bash

################################################################################
# This script creates simulation workflows with Snakemake and NEST. These
# workflows produce results and figures in the publication.
################################################################################

# Create list of workflow folders
snakes=("snake_gs-static" \
       "snake_gs-stp" \
       "snake_th-static" \
       "snake_th-stp" \
       "snake_ctypestim-static" \
       "snake_ctypestim-stp" \
       "snake_ctypestim-l4" \
       "snake_wr-stp")

# Create folders and copy files to them from templates in ./snakemake/
for snake in "${snakes[@]}"; do
  mkdir -p $snake
  rsync -a snakemake/snakes/$snake $snake/Snakefile
  rsync -a snakemake/*.json snakemake/*.py snakemake/*.sh $snake
  rsync -a model analysis biology conn STP *.py *.csv $snake
done

echo "deploy_snakes.sh done!"

# Then, Snakemake workflows can be initiated with such steps:
# cd snake_gs-static
# bash snakemake.sh
