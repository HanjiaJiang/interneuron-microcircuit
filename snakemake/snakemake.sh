#!/bin/bash

################################################################################
# This script runs the Snakemake workflow for a simulation task (see the main
# documentation). Before running this script, you can set up resources for
# multithreading, for example (with Slurm):
# srun --nodes=1 --ntasks-per-node=1 --cpus-per-task=24 --pty bash -i
################################################################################

#root_folder=".."
root_folder="/home/jiang/git/interneuron-microcircuit-hj"

# Copy necessary files for simulation
rsync -auv $root_folder/model $root_folder/analysis $root_folder/biology $root_folder/conn \
  $root_folder/STP $root_folder/makefig $root_folder/*.py $root_folder/*.csv .

# Initiate Snakemake workflow
snakemake --unlock
snakemake --cores 1
