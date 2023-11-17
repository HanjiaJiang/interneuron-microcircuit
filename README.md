<!--
Microcircuit model with interneurons - A multi-layer microcircuit model of mouse
barrel cortex with three types of GABAergic inhibitory interneurons.
Copyright (C) 2023 Forschungszentrum Juelich GmbH, INM-6

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.
This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with
this program. If not, see <https://www.gnu.org/licenses/>.

SPDX-License-Identifier: GPL-3.0-or-later
-->

# Microcircuit model with interneurons

This code implements and simulates a model of mouse barrel cortex with three types of inhibitory interneuron: parvalbumin- (PV), somatostatin- (SOM), and vasoactive intestinal peptide-expressing (VIP) cells. This code is a supplementary material for the publication [A Layered Microcircuit Model of Somatosensory Cortex with Three Interneuron Types and Cell-Type-Specific Short-Term Plasticity](https://www.biorxiv.org/content/10.1101/2023.10.26.563698v1) and produces all the results and figures in the article. If you use this code, please cite the publication.

Corresponding author: Han-Jia Jiang h.jiang@fz-juelich.de

## Structure

| directory | description |
|-------------------|-------------------|
| [analysis](./analysis/)    | functions for data analysis |
| [biology](./biology/)    | biological data for figures and comparisons|
| [figures](./figures/)    | folder to collect result figures |
| [model](./model/)   | functions and parameters for main model |
| [snakemake](./snakemake/)   | template folder for simulation workflows |
| [STP](./STP/)   | functions and parameters for synaptic short-term plasticity (STP) |

| file | description |
|-------------------|-------------------|
| [simulate.py](simulate.py)   | Python main script for simulation |
| [helper.py](helper.py) | helper functions for model building |
| [plots.py](plots.py) | plot functions |
| [deploy_snakes.sh](deploy_snakes.sh) | bash script to create simulation workflows |
| [run_figures.sh](run_figures.sh) | bash script to collect result figures |
| [environment.yml](environment.yml) | file specifying software dependencies |
| [layers.csv](layers.csv), [populations.csv](populations.csv) | specifications for data analysis and figures (in vivo criteria, colors, etc.) |

## How to run

This code runs under the Linux environment. For a simulation, run ```python simulate.py```. Model options are available in [simulate.py](simulate.py) (e.g. ```USE_STP = True```). Results and plots will be saved to the path specified in [model/sim_dict.json](model/sim_dict.json) (the path is ```scans/test/``` by default).

This code also includes the simulation workflows to generate the results and figures in the publication. These are the steps to run the simulation workflows:

- Create [Snakemake](https://snakemake.readthedocs.io/en/stable/) workflows for these simulation tasks:
  ```gs-static```, ```gs-stp```,
  ```th-static```, ```th-stp```,
  ```ctypestim-static```, ```ctypestim-stp```, ```ctypestim-l4```,
  ```wr-stp```.
  For each, a folder with the name ```snake_<task>``` is created (e.g. ```snake_gs-static```).

    ```bash
    bash deploy_snakes.sh
    ```

- Enter each folder created in the first step, and initiate the Snakemake workflow.

    ```bash
    cd snake_<task>
    bash snakemake.sh
    cd ..
    ```

- After all workflows are finished, collect the generated figures to [figures](./figures/).

    ```bash
    bash run_figures.sh
    ```

Note that the longer tasks of ```ctypestim-static```, ```ctypestim-stp```, and ```ctypestim-l4``` might require high-performance computing (HPC) resources. An example script for running simulation workflows with such resources are provided: [snakemake/snakemake_hpc.sh](snakemake/snakemake_hpc.sh). Users might need to change this script depending on the resources available to them. See [snakemake/README.md](snakemake/README.md).

## Software dependencies
- NEST (>= 3.3)
- Python (>= 3.8)
- Snakemake
- matplotlib
- numpy
- pandas
- scipy
- seaborn

## Acknowledgments

This project received funding from the European Union’s Horizon 2020 Framework Programme for Research and Innovation under Specific Grant Agreement No. 945539 (Human Brain Project SGA3).

## License

GNU General Public License v3.0 (GPL-3.0)

## Keywords

Spiking neural network; short-term synaptic plasticity; barrel cortex; thalamocortical
