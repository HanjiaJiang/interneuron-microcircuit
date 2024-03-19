"""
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
"""

import os
import time

from model.network import Network
from analysis.analysis import Analysis
from helper import Helper
import helper as helper_functions

USE_STP = False  # Turn on/off STP
THALAMUS = False  # Turn on/off thalamic input
CTYPE_STIM = -1  # Turn on/off cell-type-specific stimulation
SEED = 55  # Random seed for the simulation
WEIGHT_RECORD = False  # Turn on/off weight recording for synapses

if __name__ == "__main__":
    # Initialize the network
    network = Network(w_scale_key=None)

    # Helper to set STP, thalamic input, cell-type-specific stimulation, etc.
    helper = Helper(
        network, USE_STP, THALAMUS, CTYPE_STIM, SEED, WEIGHT_RECORD, conn_file="conn/conn.csv",
        # Ks_static={"Exc": 5000, "PV": 6700, "SOM": 2400, "VIP": 3200},
        Ks_static={"Exc": 4900, "PV": 6700, "SOM": 2400, "VIP": 3200},
        # Ks_stp={"Exc": 4900, "PV": 6700, "SOM": 2000, "VIP": 3300},
        Ks_stp={"Exc": 4900, "PV": 6700, "SOM": 2400, "VIP": 3600}, # 3500 to approximate VIP firing rate
        # tweak_shallow=True,
        # tweak_deep=True,
        # tweak_tc=True,
        # test=True
    )

    # Save parameters and code actually used
    helper_functions.save_params(
        [network.net_dict, network.sim_dict, network.stim_dict],
        ["net_dict.json", "sim_dict.json", "stim_dict.json"],
        network.sim_dict["data_path"],
    )
    if helper.on_pc:
        helper_functions.save_code(network.sim_dict["data_path"])

    # Build the network
    prebuild = time.time()
    network.build()
    postbuild = time.time()
    # Run simulation
    network.simulate()
    postsim = time.time()
    # Save real time factor
    spath = os.path.join(network.sim_dict["data_path"], "timers.csv")
    helper_functions.save_rtf(
        postbuild - prebuild, postsim - postbuild, network.sim_dict["t_sim"], spath
    )

    # Do data analysis
    save_data = True if helper.on_pc or not os.path.exists("instance") else False
    analysis = Analysis(network, save_data=save_data)
    analysis.run(network.rs_window)

    # Clean spike recording data after analysis is done
    helper_functions.clean(network.sim_dict["data_path"], network.net_dict["rec_dev"])

    if not os.path.exists("instance"):
        os.system("mkdir -p instance")
        os.system(f"cp -r {network.sim_dict['data_path']} instance")
