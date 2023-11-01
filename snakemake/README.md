# snakemake

This folder contains the templates of scripts and files for simulation workflows.

In order to efficiently obtain results that include different parameters or randomization, we use [Snakemake](https://snakemake.readthedocs.io/en/stable/) to perform simulation workflows. The workflows are implemented in [Snakefile](Snakefile). [scans.py](scans.py) is a Python script for collecting and plotting the results after simulations. [snakemake.sh](snakemake.sh) is a bash script that runs the Snakemake workflow.

Workflow folders can be created from these templates by [run_snakes.sh](../run_snakes.sh) (see [README.md](../README.md) in the root folder). The workflows can then be initiated by running ```bash snakemake.sh``` in the created folders. Results and figures will be saved to a subfolder named ```result```, and also copied to [figures](../figures). All results and figures in the [publication](https://www.biorxiv.org/content/10.1101/2023.10.26.563698v1) are obtained through these workflows.

Note that the longer tasks of cell-type-specific stimulations (```ctypestim-static```, ```ctypestim-stp```, ```ctypestim-l4```) might require high-performance computing (HPC) resources and a workload manager. An example script and a configuration file for such an approach is included in this folder ([hpc.sh](hpc.sh), [cluster.json](cluster.json)). However, actual tools or configurations depends on the HPC resources available to the user.
