#!/bin/bash

################################################################################
# This script creates simulation workflows with Snakemake and NEST. These
# workflows produce results and figures in the publication.
################################################################################

# Create list of workflow folders
declare -a arr=("snakemake/gs" "snakemake/tc_adjusted" "snakemake/ctype_mod")

# Create folders and copy files to them from templates in ./snakemake/
for directory in "${arr[@]}"; do
  for file in "$directory"/*; do
    if [ -f "$file" ]; then
      snake=$(basename "$file")
      mkdir -p $snake
      rsync -a $file $snake/Snakefile
      rsync -a snakemake/*.json snakemake/*.sh $snake
      rsync -a model analysis biology conn STP *.py *.csv $snake
    fi
  done
done

echo "deploy_main.sh done!"

# Then, Snakemake workflows can be initiated with such steps:
# cd snake_gs-static
# bash snakemake.sh
