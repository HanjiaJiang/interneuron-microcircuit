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
import copy
import time

import pandas as pd

from model.network import Network
from analysis.analysis import Analysis
from helper import Helper
import helper as helper_functions

RUN_SIM = False

USE_STP = False  # Turn on/off STP
THALAMUS = True  # Turn on/off thalamic input
CTYPE_STIM = -1  # Turn on/off cell-type-specific stimulation
WEIGHT_RECORD = False  # Turn on/off weight recording for synapses

SEEDS = [1]
# SEEDS = [55, 56, 57, 58, 59, 60, 61, 62, 63, 64]
# SEEDS = [55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74]
MULTIPLE_SEED = (len(SEEDS) > 1)

def run(seed):
    # Initialize the network
    network = Network(w_scale_key=None, scale_n_only=1.0)

    # Helper to set STP, thalamic input, cell-type-specific stimulation, etc.
    helper = Helper(
        network, USE_STP, THALAMUS, CTYPE_STIM, seed, WEIGHT_RECORD, conn_file="conn/conn.csv",
        Ks_static={"Exc": 5000, "PV": 6900, "SOM": 2500, "VIP": 3300},
        Ks_stp={"Exc": 5000, "PV": 6800, "SOM": 2400, "VIP": 3600},
        # Ks_static={"Exc": 4900, "PV": 6700, "SOM": 2400, "VIP": 3300},
        # Ks_stp={"Exc": 4900, "PV": 6700, "SOM": 2200, "VIP": 3300},
        # tweak_shallow=True,
        # tweak_deep=True,
        # tweak_tc=True,
    )

    # Save parameters and code actually used
    save_data = True if helper.on_pc or not os.path.exists("instance") else False
    if save_data:
        helper_functions.save_params(
            [network.net_dict, network.sim_dict, network.stim_dict],
            ["net_dict.json", "sim_dict.json", "stim_dict.json"],
            network.sim_dict["data_path"],
        )
        helper_functions.save_code(network.sim_dict["data_path"])

    # Build the network
    prebuild = time.time()
    network.build()
    postbuild = time.time()

    # Run simulation
    if RUN_SIM:
        network.simulate()
    postsim = time.time()

    # Save real time factor
    spath = os.path.join(network.sim_dict["data_path"], "timers.csv")
    helper_functions.save_rtf(postbuild - prebuild, postsim - postbuild, network.sim_dict["t_sim"], spath)

    # Do data analysis
    analysis = Analysis(network, save_data=save_data, run_sim=RUN_SIM, multiple_seed=MULTIPLE_SEED, save_frs=helper.save_frs)
    analysis.run(network.rs_window)

    # Clean spike recording data after analysis is done
    helper_functions.clean(network.sim_dict["data_path"], network.net_dict["rec_dev"])

    if not os.path.exists("instance"):
        os.system("mkdir -p instance")
        os.system(f"cp -r {network.sim_dict['data_path']} instance")

    return analysis

if __name__ == "__main__":
    # Run simulations for different seeds
    objects = []
    for i, seed in enumerate(SEEDS):
        object = run(seed)
        objects.append(object)
        static_folder = os.path.join(object.sim_dict["data_path"], "static")
        if os.path.isdir(static_folder) and i != len(SEEDS)-1:
            print("Removing STP data...")
            os.system(f"rm -rf {static_folder}")

    # Concatenate result files
    data_path = objects[0].sim_dict["data_path"]
    for key, value in objects[0].rdict.items():
        if "result" not in key:
            continue
        df = None
        for i, object in enumerate(objects):
            seed = object.sim_dict["master_seed"]
            file_name = os.path.join(data_path, f"{key}_{seed}.csv")
            if not os.path.isfile(file_name):
                print(f"{file_name} does not exist! Dropping out.")
                df = None
                break
            df_seed = pd.read_csv(file_name)
            if df is None:
                df = copy.deepcopy(df_seed)
            else:
                df = pd.concat((df, df_seed), axis=0)
            os.system(f"rm {file_name}")
        if isinstance(df, pd.DataFrame):
            df.to_csv(os.path.join(data_path, f"{key}.csv"), index=False)
