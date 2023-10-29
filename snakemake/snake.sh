#!/bin/bash
#SBATCH --job-name interneuron
#SBATCH --mem=4G
#SBATCH --time=24:00:0
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH -o out.txt
#SBATCH -e err.txt
#SBATCH --partition=blaustein
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=h.jiang@fz-juelich.de

# env=interneuron
# cp ../$env.yml .
env=py38
source ~/miniconda3/etc/profile.d/conda.sh
conda activate $env

cp -npr ../model/ ../analysis/ ../biology/ ../STP/ ../*.py ../*.csv .
mkdir -p out

snakemake --unlock

snakemake --jobs 50\
          --cluster-config cluster.json\
          --cluster "sbatch --ntasks={cluster.n} \
                            --output=out/{jobid}.out \
                            --cpus-per-task={cluster.nCPUs} \
                            --mem={cluster.mem} \
                            --time={cluster.time} \
                            --partition=blaustein \
                            --mail-type=FAIL \
                            --mail-user=h.jiang@fz-juelich.de" \
          --configfile $env.yml\
          --keep-incomplete\
          --latency-wait 120\
          --jobname "scan.{jobid}"
