#!/bin/bash

# This script runs the Snakemake workflow for a simulation task (see the main documentation).
# Before running this script, you can use system commands to get resources for multithreading, e.g.:
# srun --nodes=1 --ntasks-per-node=1 --cpus-per-task=24 --time=02:00:00 --pty bash -i

cp -npr ../model/ ../analysis/ ../biology/ ../STP/ ../*.py ../*.csv .

snakemake --unlock

snakemake --cores 1
