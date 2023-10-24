import os
import sys
import json
import time

import numpy as np

from model.network import Network
from analysis.analysis import Analysis
# from STP.stp import STP
# from STP.stpwfit import STPwfit
from helper import Helper
import plots
import tools

SIMULATE = True # (debug)
USE_STP = True
THALAMUS = True
CTYPE_STIM = False

if __name__ == "__main__":
    # Initialize the network
    network = Network()

    # Helper to set STP, thalamic input, cell-type-specific stimulation
    helper = Helper(network, use_stp=USE_STP, thalamus=THALAMUS, ctype_stim=CTYPE_STIM)

    # Save parameters and code actually used (debug)
    tools.save_params(
        [network.net_dict, network.sim_dict, network.stim_dict],
        ["net_dict.json", "sim_dict.json", "stim_dict.json"],
        network.data_path
    )
    tools.save_code(network.data_path)

    # Build the network
    prebuild = time.time()
    network.build()
    postbuild = time.time()
    if SIMULATE:
        # Run simulation
        network.simulate()
        postsim = time.time()
        # Save real time factor
        spath = os.path.join(network.sim_dict["data_path"], "rtf.csv")
        tools.save_rtf(postbuild - prebuild, postsim - postbuild, network.sim_dict["t_sim"], spath)

    analysis = Analysis(network, run_sim=SIMULATE)
    analysis.run(network.gs_window)

    # (debug)
    tools.clean(network.data_path, network.net_dict["rec_dev"])
