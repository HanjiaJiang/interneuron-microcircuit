import os
import sys
import json
import time

import numpy as np

from model.network import Network
#from microcircuit.sim_params import sim_dict
#from microcircuit.network_params import net_dict
#from microcircuit.network_params import update_pop_params
#from microcircuit.stimulus_params import stim_dict
#from customize import Customize
# from analysis.analysis import Analysis
import plots

# from helper import Helper

def save_rtf(spath, btime, stime, mtime):
    print(f"Build time & RTF: {btime:.3f} & {1000*btime/mtime:.3f}")
    print(f"Simulate time & RTF: {stime:.3f} & {1000*stime/mtime:.3f}")
    print(f"Total time & RTF: {btime+stime:.3f} & {1000*(btime+stime)/mtime:.3f}")
    with open(spath, "w") as f:
        f.write(
            "build_time,simulate_time,total_time,build_rtf,simulate_rtf,total_rtf\n"
        )
        f.write(
            f"{btime},{stime},{btime+stime},{1000*btime/mtime},{1000*stime/mtime},{1000*(btime+stime)/mtime}\n"
        )

if __name__ == "__main__":
    network = Network()

    # helper = Helper(network)
    # helper.help()

    rt_prebuild = time.time()
    network.build()
    rt_presim = time.time()
    network.simulate()
    rt_postsim = time.time()
    spath = os.path.join(network.sim_dict["data_path"], "rtf.csv")
    save_rtf(spath, rt_presim - rt_prebuild, rt_postsim - rt_presim, network.sim_dict["t_sim"])

    # analysis = Analysis(network)
    # analysis.run()
    # analysis.save()
    # analysis.clean()
