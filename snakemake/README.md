# snakemake

This folder contains the template scripts and files for simulation workflows.

In order to efficiently obtain results that include different parameters or randomization, we combine [Slurm](https://slurm.schedmd.com/documentation.html) and [Snakemake](https://snakemake.readthedocs.io/en/stable/) to perform multiple simulations in parallel on cluster computers. The workflows are implemented in [snake.sh](snake.sh) and [Snakefile](Snakefile). [scans.py](scans.py) is a Python script for collecting and plotting the results after simulations. [py38.yml](py38.yml) and [cluster.json](cluster.json) specify software dependencies and cluster configurations, respectively.

With these templates, workflow folders can be created by [run_snakes.sh](../run_snakes.sh) (see the [README.md](../README.md) in the root folder). The workflows can then be initiated by running ```sbatch snake.sh``` in the created folders. Results and figures will be saved to a subfolder named ```result```, and also copied to [figures](../figures). All results and figures in the [publication](https://www.biorxiv.org/content/10.1101/2023.10.26.563698v1) are obtained through these workflows.
