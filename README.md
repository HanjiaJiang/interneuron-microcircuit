<!--
Microcircuit model with interneurons - A multi-layer microcircuit model of mouse
barrel cortex with 3 types of GABAergic inhibitory interneurons.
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

This code implements and simulates a model of mouse barrel cortex with three
types of inhibitory interneuron: parvalbumin- (PV), somatostatin- (SOM), and
vasoactive intestinal peptide-expressing (VIP) cells. This code serves as the
supplementary material for the article [A Layered Microcircuit Model of
Somatosensory Cortex with Three Interneuron Types and Cell-Type-Specific
Short-Term Plasticity](https://www.biorxiv.org/content/10.1101/2023.10.26.563698v1).
If you use this code, please refer to the mentioned article.

## Structure

| directory or file | description |
|-------------------|-------------------|
| [analysis](./analysis/)    | scripts for data analysis |
| [biology](./biology/)    | biological data for criteria of comparison or figures|
| [figures](./figures/)    | destination of figures generated during simulation workflows |
| [model](./model/)   | scripts and parameter files for model building and simulation |
| [snakemake](./snakemake/)   | scripts for simulation workflows, including parameter scans |
| [STP](./STP/)   | scripts and parameter files for synaptic short-term plasticity (STP) |
| [simulate.py](./simulate.py)   | the main script for running simulation |

## User guide
