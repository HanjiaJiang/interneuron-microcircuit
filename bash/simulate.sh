#!/bin/bash
#SBATCH --job-name interneuron
#SBATCH --time=02:00:0
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=24
#SBATCH --output=./tmp/out_%j.out
#SBATCH --error=./tmp/err_%j.err

# Path to python script
script="simulate.py"

export OMP_DISPLAY_ENV=VERBOSE
export OMP_DISPLAY_AFFINITY=TRUE
export OMP_PROC_BIND=TRUE
export OMP_NUM_THREADS=24

# Bind by threads
srun --cpus-per-task=24 --threads-per-core=1 --cpu-bind=verbose,threads --distribution=block:cyclic:fcyclic python3 $script $1 $2 $3 $4 $5 $6 $7
