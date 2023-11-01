#!/bin/bash
# Before running this script, use system commands to assign cpu or thread numbers for multithreading, e.g.:
# srun --nodes=1 --ntasks-per-node=1 --cpus-per-task=24 --time=02:00:00 --pty bash -i

cp -npr ../model/ ../analysis/ ../biology/ ../STP/ ../*.py ../*.csv .

snakemake --unlock

snakemake --cores 1
