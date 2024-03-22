#!/bin/bash

################################################################################
# This script runs the Snakemake workflow for a simulation task (see the main
# documentation). Before running this script, you can set up resources for
# multithreading, for example (with Slurm):
# srun --nodes=1 --ntasks-per-node=1 --cpus-per-task=24 --pty bash -i
################################################################################

# Copy necessary files for simulation
cp -npr ../model/ ../analysis/ ../biology/ ../conn/ ../STP/ ../makefig/ ../*.py ../*.csv .

# Initiate Snakemake workflow
snakemake --unlock
snakemake --cores 1
