#!/bin/bash

################################################################################
# This script creates simulation workflows with Snakemake and NEST. These
# workflows produce results and figures in the publication.
################################################################################

echo "workflow?"
read workflow

# Create list of workflow folders
directory="snakemake/$workflow"

# Create folders and copy files to them from templates in ./snakemake/
for file in "$directory"/*; do
  if [ -f "$file" ]; then
    snake=$(basename "$file")
    mkdir -p $snake
    rsync -a $file $snake/Snakefile
    rsync -a snakemake/*.json snakemake/*.py snakemake/*.sh $snake
    rsync -a model analysis biology conn STP makefig *.py *.csv $snake
  fi
done

echo "deploy.sh done!"

# Then, Snakemake workflows can be initiated with such steps:
# cd snake_gs-static
# bash snakemake.sh
