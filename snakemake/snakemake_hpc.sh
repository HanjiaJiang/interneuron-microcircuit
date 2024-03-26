#!/bin/bash

################################################################################
# This is an example script for job submission with Slurm, a workload manager
# for high-performance computing resources (supercomputers or computer
# clusters). The simulation tasks of cell-type-specific stimulation might
# require such an approach, because they are difficult to run on personal
# computers. Actual tools or configurations depends on the resources
# available to the user.
#
# To run this script with Slurm, use ```sbatch snakemake_hpc.sh```.
################################################################################

# For Slurm
#SBATCH --job-name interneuron
#SBATCH --mem=4G
#SBATCH --time=24:00:0
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --output=out.txt
#SBATCH --error=err.txt
#SBATCH --partition=blaustein,hamstein
#SBATCH --exclude=hambach[41-44]

# Handle software dependencies (change this depending on the tools available)
source /users/hanjia/miniconda3/etc/profile.d/conda.sh
conda activate snake1
# source /path/to/conda/
# conda activate ENV_NAME

rsync -au ../model ../analysis ../biology ../conn ../STP ../makefig ../snakemake/scans.py *.py *.csv .
mkdir -p out

# Remove result files (test)
rm results_*.csv

# Initiate the Snakemake workflow
snakemake --unlock
snakemake --jobs 50\
          --cluster-config cluster.json\
          --cluster "sbatch --ntasks={cluster.n} \
                            --output=out/{jobid}.out \
                            --cpus-per-task={cluster.nCPUs} \
                            --mem={cluster.mem} \
                            --partition=blaustein,hamstein \
                            --exclude=hambach[41-44] \
                            --time={cluster.time}" \
          --keep-incomplete\
          --latency-wait 120\
          --jobname "scan.{jobid}"
