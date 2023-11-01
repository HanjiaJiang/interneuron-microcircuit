import os
import sys
import copy
import json
import numpy as np

from analysis.analysis import Analysis
from STP.stp import STP
from STP.stpwfit import STPwfit

MAX_NUM_THREADS = 24

CTYPE_STIM_N_REPEAT = 20
CTYPE_STIM_N_LEVELS = 8
CTYPE_STIM_RATES = [500.0, 2000.0, 50.0, 200.0, 200.0, 1000.0, 200.0]

class Helper():
    def __init__(self, network, use_stp, thalamus, ctype_stim, seed, weight_record):
        self.network = network
        self.net_dict = network.net_dict
        self.stim_dict = network.stim_dict
        self.sim_dict = network.sim_dict
        self.network.sim_dict['local_num_threads'] = min(os.cpu_count(), MAX_NUM_THREADS)  # n of threads
        # assert
        self.use_stp = use_stp
        self.thalamus = thalamus
        self.ctype_stim = ctype_stim
        self.seed = seed
        self.weight_record = weight_record
        self.set_model_by_argv()
        self.set_model()

    def set_model_by_argv(self):
        if len(sys.argv) < 7:
            return
        # assert
        self.use_stp = bool(int(sys.argv[1]))
        self.thalamus = bool(int(sys.argv[2]))
        self.ctype_stim = int(sys.argv[3])
        self.seed = int(sys.argv[4])
        self.weight_record = bool(int(sys.argv[5]))
        self.network.sim_dict["data_path"] = sys.argv[6].split("touched")[0]
        os.system(f"mkdir -p {self.network.sim_dict['data_path']}")

    def set_model(self):
        if self.use_stp:
            print("Use STP.")
            stp = STP(self.network, "STP/stp.json", self.network.sim_dict["data_path"])
            stpwfit = STPwfit(self.network, Analysis(self.network, load=False))
            for x in [2, 6, 9, 12]:
                self.network.net_dict["K_ext"][x] = 2250
        if self.thalamus:
            print("Use thalamic input.")
            self.stim_dict["thalamic_input"] = True
            self.sim_dict["t_sim"] = 20000.0
            self.network.rs_window = (5000.0, 10000.0)
        if self.ctype_stim >= 0:
            print("Use cell-type-specific stimulation.")
            self.sim_dict["t_sim"] = 10000.0
            if self.ctype_stim < 7:
                self.set_ctype_stim(self.ctype_stim)
            # For L4 SOM test
            elif self.ctype_stim > 100:
                # Code 102: Half the L4_SOM=>L4_PV probability
                if self.ctype_stim == 102:
                    pre_index = self.net_dict["populations"].index("L4_SOM")
                    post_index = self.net_dict["populations"].index("L4_PV")
                    self.net_dict["conn_probs"][post_index][pre_index] *= 0.5
                self.set_ctype_stim(6)
            else:
                raise ValueError("Cell-type-specific stimulation code must be 0--6, 101, or 102")
            self.network.rs_window = (5000.0, 10000.0)
        self.sim_dict["master_seed"] = self.seed
        if self.weight_record:
            self.net_dict["rec_dev"] += ['weight_recorder']

    def set_ctype_stim(self, target, dict_in=None, amp=0.1, freq=10.0, randomize=False):
        if CTYPE_STIM_N_REPEAT == 0:
            return
        max_rate = CTYPE_STIM_RATES[target]
        if dict_in is None:
            dict_in = {
                "type": "poisson",
                "n_repeat": CTYPE_STIM_N_REPEAT,
                "start": self.sim_dict["t_sim"],
                "duration": 1000.0,
                "interval": 1000.0,
                "targets": [target],
                "levels": np.arange(0.0, max_rate + 0.1, max_rate / CTYPE_STIM_N_LEVELS),
            }
        # handle json
        starts_dict, n_levels = {}, len(dict_in["levels"])
        seg = dict_in["duration"] + dict_in["interval"]
        lvl_str = ""
        for level in dict_in["levels"]:
            lvl_str += str(int(level)) + "-"
        json_fn = "ctype_stim_{:.0f}_{}_{}_{:.0f}_{:.0f}.json".format(
            dict_in["start"],
            lvl_str[:-1],
            dict_in["n_repeat"],
            dict_in["duration"],
            dict_in["interval"],
        )
        json_fn = os.path.join(self.sim_dict["data_path"], json_fn)

        # handle starts
        try:
            # use old .json if already there
            with open(json_fn, "r") as jf:
                starts_dict = json.load(jf)
        except:
            for level in dict_in["levels"]:
                starts_dict[str(level)] = []
            for i in range(dict_in["n_repeat"]):
                if randomize:
                    tmps = np.array(
                        [
                            dict_in["start"] + i * n_levels * seg + j * seg
                            for j in range(n_levels)
                        ]
                    )
                    np.random.shuffle(tmps)
                else:
                    tmps = np.array(
                        [
                            dict_in["start"] + (j * dict_in["n_repeat"] + i) * seg
                            for j in range(n_levels)
                        ]
                    )
                for k, tmp in enumerate(tmps):
                    starts_dict[str(dict_in["levels"][k])].append(tmp)
            # dump .json
            with open(json_fn, "w") as jf:
                json.dump(starts_dict, jf, indent=4)

        # save to stim_dict
        self.stim_dict["ctype_stims"] = copy.deepcopy(dict_in)
        self.stim_dict["ctype_stims"]["starts"] = starts_dict

        # set t_sim and suppress current
        self.sim_dict["t_sim"] += dict_in["n_repeat"] * n_levels * seg
        self.stim_dict["ctype_stims"]["end"] = self.sim_dict["t_sim"]

# Helper function to save timer data and calculate real-time factors 
def save_rtf(btime, stime, mtime, spath):
    print(f"Build time & RTF: {btime:.3f} & {1000*btime/mtime:.3f}")
    print(f"Simulate time & RTF: {stime:.3f} & {1000*stime/mtime:.3f}")
    print(f"Total time & RTF: {btime+stime:.3f} & {1000*(btime+stime)/mtime:.3f}")
    with open(spath, "w") as f:
        f.write("build_time,simulate_time,total_time,build_rtf,simulate_rtf,total_rtf\n")
        f.write(f"{btime},{stime},{btime+stime},{1000*btime/mtime},{1000*stime/mtime},{1000*(btime+stime)/mtime}\n")

# (debug) Helper class for saving parameters with numpy arrays
class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return json.JSONEncoder.default(self, obj)

# (debug)
def save_params(params, fnames, data_path):
    for i, fname in enumerate(fnames):
        fpath = os.path.join(data_path, fname)
        out_file = open(fpath, "w")
        json.dump(params[i], out_file, indent=4, cls=NumpyEncoder)
        out_file.close()

# (debug)
def save_code(data_path):
    os.system(f"rsync -a *.py {data_path}")
    os.system(f"rsync -a model analysis biology {data_path}")

# (debug)
def clean(dpath, dev_list):
    if os.path.isdir(dpath):
        for dev in dev_list:
            dev_fname = f"{dev}*.dat"
            os.system(f"rm -f {os.path.join(dpath, dev_fname)}")
            os.system(f"rm -f {os.path.join(dpath, 'static', dev_fname)}")
