# model

This folder contains the Python functions for model creation and simulation. [network.py](network.py) is the main module. It uses the parameter files to build the network, and runs simulation with NEST. [tools.py](tools.py) includes tool functions required during network building.

The parameter files are listed below.

- [net_dict.json](net_dict.json) defines parameters of the main model, including populations, connectivity, and synaptic short-term plasticity (STP).
- [sim_dict.json](sim_dict.json) defines parameters of simulation, including simulation time (```"t_sim"```) and resolution (```"sim_resolution"```), data path (```"data_path"```), random seed (```"master_seed"```), number of threads used (```"local_num_threads"```), etc.
- [stim_dict.json](stim_dict.json)) defines parameters of stimulation, including thalamic and cell-type-specific stimulation.
