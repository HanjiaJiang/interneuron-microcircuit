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

This code implements and simulates a model of mouse barrel cortex with three types of inhibitory interneuron: parvalbumin- (PV), somatostatin- (SOM), and vasoactive intestinal peptide-expressing (VIP) cells. This code is a supplementary material for the publication [A Layered Microcircuit Model of Somatosensory Cortex with Three Interneuron Types and Cell-Type-Specific Short-Term Plasticity](https://doi.org/10.1101/2023.10.26.563698) and produces all the results and figures in the article. If you use this code, please cite the publication.

Corresponding author: Han-Jia Jiang h.jiang@fz-juelich.de

## Structure

| directory | description |
|-------------------|-------------------|
| [analysis](./analysis/)    | functions for data analysis |
| [biology](./biology/)    | biological data for figures and comparisons|
| [makefig](./makefig/)    | folder to create the result figures |
| [model](./model/)   | functions and parameters for main model |
| [snakemake](./snakemake/)   | template folder for simulation workflows |
| [STP](./STP/)   | functions and parameters for synaptic short-term plasticity (STP) |

| file | description |
|-------------------|-------------------|
| [simulate.py](simulate.py)   | Python main script for simulation |
| [helper.py](helper.py) | helper functions for model building |
| [plots.py](plots.py) | plot functions |
| [scans.py](scans.py) | functions to run analyses for simulation workflows |
| [lib.py](lib.py) | functions to help analyses for simulation workflows |
| [deploy_main.sh](deploy_snakes.sh) | bash script to create simulation workflows |
| [run_all.sh](run_figures.sh) | bash script to run all generated simulation workflows |
| [environment.yml](environment.yml) | file specifying software dependencies |
| [layers.csv](layers.csv), [populations.csv](populations.csv) | specifications for data analysis and figures (in vivo criteria, colors, etc.) |
| [snakes_main.zip](snakes_main.zip), [snakes_supp.zip](snakes_supp.zip) | raw data of completed simulations |


## How to run

This code runs under the Linux environment. For a simulation, run ```python simulate.py```. Model options are available in [simulate.py](simulate.py) (e.g. ```USE_STP = True```). Results and plots will be saved to the path specified in [model/sim_dict.json](model/sim_dict.json) (the path is ```scans/test/``` by default).

This code also includes the simulation workflows to generate the results and figures in the publication. These are the steps to run the simulation workflows:

- Create [Snakemake](https://snakemake.readthedocs.io/en/stable/) workflows for the simulation tasks. For each, a folder with the name ```snake_<task>``` will be created (e.g., ```snake_gs-static```, ```snake_gs-stp```).

    ```bash
    bash deploy_main.sh
    ```

- Enter each folder created in the first step, and initiate the Snakemake workflow.

    ```bash
    cd snake_<task>
    bash snakemake.sh
    cd ..
    ```

- Or, the user can run this bash script for all workflows. It goes through all generated workflows (folders which look like ```snake_<task>```) and run them one by one.

    ```bash
    bash run_all.sh
    ```

- After all workflows are finished, create figures with this script. The figures will be saved in the  [makefig](./makefig/) folder.

    ```bash
    bash makefig_main.sh
    ```

Extra notes:

- Some simulation tasks are very large and might require high-performance computing (HPC) resources. An example script for running simulation workflows with HPC resources are provided: [snakemake/snakemake_hpc.sh](snakemake/snakemake_hpc.sh). The user might need to edit this script depending on the resources available. See [snakemake/README.md](snakemake/README.md).

- [snakes_main.zip](snakes_main.zip) and [snakes_supp.zip](snakes_supp.zip) are the raw data of the simulation results in the article. The user can decompress them and then run [run_all.sh](run_all.sh), which will directly generate individual figure panels without running simulations. Then run [makefig_main.sh](makefig_main.sh) (for main article) and [makefig_supp.sh](makefig_supp.sh) (for supplementary material) to generate the complete figures.

## Software dependencies
- NEST (>= 3.3)
- Python (>= 3.8)
- Snakemake
- matplotlib
- numpy
- pandas
- scipy

## Acknowledgments

This project received funding from the European Union’s Horizon 2020 Framework Programme for Research and Innovation under Specific Grant Agreement No. 945539 (Human Brain Project SGA3) and the European Union’s Horizon Europe Programme under the Specific Grant Agreement No. 101147319 (EBRAINS 2.0 Project).

## License

GNU General Public License v3.0 (GPL-3.0)

## Keywords

Spiking neural network; short-term synaptic plasticity; barrel cortex; thalamocortical
