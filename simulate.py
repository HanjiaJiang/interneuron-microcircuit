import os
import sys
import json
import time

import numpy as np

from model.network import Network
from analysis.analysis import Analysis
from STP.stp import STP
from STP.stpwfit import STPwfit
import plots

# from helper import Helper

SIMULATE = True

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

# Helpers for recording parameters that include arrays
class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return json.JSONEncoder.default(self, obj)


def record_params(params, data_path, fnames):
    for i, fname in enumerate(fnames):
        fpath = os.path.join(data_path, fname)
        out_file = open(fpath, "w")
        json.dump(params[i], out_file, indent=4, cls=NumpyEncoder)
        out_file.close()

def cp_files(data_path):
    os.system(f"rsync -a *.py {data_path}")
    os.system(f"rsync -a model analysis {data_path}")

if __name__ == "__main__":
    network = Network()

    stp = STP(network, "STP/stp.json", network.sim_dict["data_path"])
    stpwfit = STPwfit(network, Analysis(network, load=False))
    # print(network.net_dict["w_mod_stp"])
    for x in [2, 6, 9, 12]:
        network.net_dict["K_ext"][x] = 2250
    # helper = Helper(network)
    # helper.help()

    rt_prebuild = time.time()
    network.build()
    rt_presim = time.time()
    if SIMULATE:
        record_params(
            [network.net_dict, network.sim_dict, network.stim_dict],
            network.data_path,
            ["net_dict.json", "sim_dict.json", "stim_dict.json"]
        )
        cp_files(network.data_path)
        network.simulate()
    rt_postsim = time.time()
    spath = os.path.join(network.sim_dict["data_path"], "rtf.csv")
    save_rtf(spath, rt_presim - rt_prebuild, rt_postsim - rt_presim, network.sim_dict["t_sim"])

    analysis = Analysis(network, run_sim=SIMULATE)
    analysis.run(10000.0, 15000.0)
    # analysis.clean()
