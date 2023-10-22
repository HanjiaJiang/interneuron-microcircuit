import os
import copy
import json
import numpy as np

CTYPE_STIM_N = 4
CTYPE_STIM_N_LEVELS = 4
CTYPE_STIM_RATES = [500.0, 2000.0, 50.0, 200.0, 200.0, 1000.0, 200.0]

class Helper():
    def __init__(self, network):
        self.network = network
        self.stim_dict = network.stim_dict
        self.sim_dict = network.sim_dict

    def set_ctype_stim(self, target, dict_in=None, amp=0.1, freq=10.0, randomize=False):
        if CTYPE_STIM_N == 0:
            return
        max_rate = CTYPE_STIM_RATES[target]
        if dict_in is None:
            dict_in = {
                "type": "poisson",
                "n_repeat": CTYPE_STIM_N,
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
        # for AC stimulus
        if dict_in["type"] == "ac":
            self.stim_dict["ctype_stims"]["ac"]["amplitude"] = amp
            self.stim_dict["ctype_stims"]["ac"]["frequency"] = freq

        # set t_sim and suppress current
        self.sim_dict["t_sim"] += dict_in["n_repeat"] * n_levels * seg
        self.stim_dict["ctype_stims"]["end"] = self.sim_dict["t_sim"]
