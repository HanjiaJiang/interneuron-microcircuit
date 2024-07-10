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
import sys
import copy
import json
import numpy as np

import matplotlib.pyplot as plt

from analysis.analysis import Analysis
from STP.stp import STP
from STP.stpwfit import STPwfit

# Cell-type-specific stimulation parameters
CTYPE_STIM_N_REPEAT = 20
CTYPE_STIM_N_LEVELS = 8
CTYPE_STIM_RATES = [1000, 1000, 200, 200, 200, 1000, 200]


class Helper:
    """A helper class to help build the model with optional features."""

    def __init__(
        self, network, use_stp, thalamus, ctype_stim, seed, weight_record,
        conn_file=None, Ks_static=None, Ks_stp=None, tweak=False, tweak_shallow=False, tweak_deep=False, tweak_tc=False,
        test=False):
        # set general parameters
        self.network = network
        self.net_dict = network.net_dict
        self.stim_dict = network.stim_dict
        self.sim_dict = network.sim_dict
        self.sim_dict["local_num_threads"] = min(os.cpu_count(), 24)  # n of threads
        self.on_pc = True if os.cpu_count() < 10 else False
        self.Ks_static = Ks_static
        self.Ks_stp = Ks_stp
        self.kill_l4_l5_l6_flag = False
        # set connection probability
        if conn_file is not None:
            conn = np.loadtxt(conn_file, delimiter=",").tolist()
            self.hybrid_conn(conn)
            self.net_dict["conn_probs"] = conn
            print(f"Use connection probability matrix from: {conn_file}")
        # tweak connectivity
        if tweak_shallow:
            # based on RMSE of PSTH peak amplitutdes in L2/3 and L4
            self.tweak_shallow(exc_factor=0.5, pv_factor=1.0, som_factor=0.7, vip_factor=0.2)
        if tweak_deep:
            # based on RMSE of PSTH peak amplitutdes in L5 and L6
            self.tweak_deep(pv_factor=0.5, som_factor=0.6, l5_factor=1.0, l6_factor=1.2)
        if tweak_tc:
            self.tweak_tc(1.0, 1.5, 1.0, 1.1, 1.2, 1.2, 1.2)
        # set module-relevant parameters
        self.module = "default"
        self.use_stp = use_stp
        self.stp_KO = {}
        self.thalamus = thalamus
        self.ctype_stim = ctype_stim
        self.sim_dict["master_seed"] = seed
        self.weight_record = weight_record
        self.save_frs = False
        self.set_model_by_module()
        if test:
            self.set_conn_factors([4], [0, 1, 2, 3], 0.0, aspect="weight")

    def extrapolate_vpm(self, times_in, shape_in, factor, dt):
        """Extrapolate VPM firing shape according to given time-extension factor."""
        def find_neighbors(list_in, target):
            """Look in a list for the two neighbor values of a given target value."""
            list_in_np = np.array(list_in)
            # values in the list that are lower than target
            list_lower = np.sort(list_in_np[np.where(list_in_np <= target)])
            # values in the list that are lower than target
            list_higher = np.sort(list_in_np[np.where(list_in_np >= target)])
            # find low and high neighbors
            low_neighbor = list_lower[-1] if len(list_lower) > 0 else None
            high_neighbor = list_higher[0] if len(list_higher) > 0 else None
            # return same values for low and high, if one of them is not found
            low_neighbor = high_neighbor if low_neighbor is None else low_neighbor
            high_neighbor = low_neighbor if high_neighbor is None else high_neighbor
            return low_neighbor, high_neighbor

        def extrapolate_height(xs, ys, x_in):
            """Extrapolate y value for a given target x value, according to two pairs of xs and ys."""
            assert len(xs) == 2 and len(ys) == 2, "extrapolate(): len(xs) and len(ys) must be 2!"
            # return the average of ys, if the two xs are the same
            if xs[0] == xs[1]:
                y_out = (ys[1] + ys[0])/2
            else:
                y_out = ys[0] + (ys[1] - ys[0])*(x_in - xs[0])/(xs[1] - xs[0])
            return y_out

        # extended (factored) time frame
        times_factored = [t*factor for t in times_in]
        # time frame to be returned (with interval dt)
        times_out = [(i+1)*dt for i in range(int(times_factored[-1]/dt))]
        shape_out = [0 for i in range(len(times_out))]
        for i, t in enumerate(times_out):
            low_t, high_t = find_neighbors(times_factored, t)
            if low_t in times_factored and high_t in times_factored:
                low_h = shape_in[times_factored.index(low_t)]
                high_h = shape_in[times_factored.index(high_t)]
                height = extrapolate_height((low_t, high_t), (low_h, high_h), t)
                shape_out[i] = height
        return times_out, shape_out

    def tweak_tc(self, rate_time_pv, rate_time_excsom, psp_pv, psp_exc, delay_pv, delay_exc, delay_som, delay_sd=True):
        # Time course
        tc_dict = self.stim_dict["thalamic_inhomogeneous"]
        rate_times = copy.deepcopy(tc_dict["rate_times"])
        rate_shape = copy.deepcopy(tc_dict["rate_shape"])
        dt = self.sim_dict["sim_resolution"]
        rate_times_factored, rate_shape_factored = self.extrapolate_vpm(rate_times, rate_shape, rate_time_excsom, dt)
        # tc_dict["rate_times"] = [round(x*rate_time_pv/dt)*dt for x in rate_times]
        # tc_dict["rate_times_excsom"] = [round(x*rate_time_excsom/dt)*dt for x in rate_times]
        tc_dict["rate_times_excsom"] = rate_times_factored
        tc_dict["rate_shape_excsom"] = rate_shape_factored
        # PV
        for i in [1, 5, 8, 11]:
            # Delay
            self.stim_dict["delay_th"][i] *= delay_pv
            if delay_sd:
                self.stim_dict["delay_th_sd"][i] *= delay_pv
            # PSP
            self.stim_dict["PSP_th"][i] *= psp_pv
        # Exc
        exc_list = [0, 4, 7, 10]
        for i in exc_list:
            # Delay
            self.stim_dict["delay_th"][i] *= delay_exc
            if delay_sd:
                self.stim_dict["delay_th_sd"][i] *= delay_exc
            # PSP
            self.stim_dict["PSP_th"][i] *= psp_exc
        # SOM
        self.stim_dict["delay_th"][6] *= delay_som
        if delay_sd:
            self.stim_dict["delay_th_sd"][6] *= delay_som


    def set_Ks(self, Ks, mode="default"):
        """Set background input rate with given dictionary."""
        if isinstance(Ks, dict):
            for i, pop_name in enumerate(self.net_dict["populations"]):
                for ctype, K in Ks.items():
                    if ctype in pop_name:
                        if mode == "plus":
                            self.net_dict["K_ext"][i] += K
                        else:
                            self.net_dict["K_ext"][i] = K

    def hybrid_conn(self, conn):
        """Hybridize the connection probabilities."""
        idx_L23_Exc = self.net_dict["populations"].index("L23_Exc")
        idx_L23_PV = self.net_dict["populations"].index("L23_PV")
        idx_L23_SOM = self.net_dict["populations"].index("L23_SOM")
        idx_L23_VIP = self.net_dict["populations"].index("L23_VIP")
        idx_L4_Exc = self.net_dict["populations"].index("L4_Exc")
        idx_L4_PV = self.net_dict["populations"].index("L4_PV")
        idx_L4_SOM = self.net_dict["populations"].index("L4_SOM")
        idx_L5_Exc = self.net_dict["populations"].index("L5_Exc")
        idx_L5_PV = self.net_dict["populations"].index("L5_PV")
        idx_L5_SOM = self.net_dict["populations"].index("L5_SOM")
        idx_L6_Exc = self.net_dict["populations"].index("L6_Exc")
        idx_L6_PV = self.net_dict["populations"].index("L6_PV")
        idx_L6_SOM = self.net_dict["populations"].index("L6_SOM")
        # L4 ([post, pre])
        conn[idx_L4_PV][idx_L4_Exc] = conn[idx_L4_Exc][idx_L4_PV]
        # L5
        conn[idx_L5_PV][idx_L5_Exc] = conn[idx_L5_Exc][idx_L5_PV]
        conn[idx_L5_PV][idx_L5_SOM] = round(np.mean([conn[idx_L4_PV][idx_L4_SOM], conn[idx_L23_PV][idx_L23_SOM]]), 4)
        conn[idx_L5_SOM][idx_L5_PV] = round(np.mean([conn[idx_L4_SOM][idx_L4_PV], conn[idx_L23_SOM][idx_L23_PV]]), 4)
        conn[idx_L5_SOM][idx_L5_SOM] = round(np.mean([conn[idx_L4_SOM][idx_L4_SOM], conn[idx_L23_SOM][idx_L23_SOM]]), 4)
        # L6
        conn[idx_L6_Exc][idx_L6_PV] = conn[idx_L5_Exc][idx_L5_PV]
        conn[idx_L6_Exc][idx_L6_SOM] = conn[idx_L5_Exc][idx_L5_SOM]
        conn[idx_L6_PV][idx_L6_Exc] = conn[idx_L5_PV][idx_L5_Exc]
        conn[idx_L6_PV][idx_L6_PV] = conn[idx_L5_PV][idx_L5_PV]
        conn[idx_L6_PV][idx_L6_SOM] = conn[idx_L5_PV][idx_L5_SOM]
        conn[idx_L6_SOM][idx_L6_Exc] = conn[idx_L5_SOM][idx_L5_Exc]
        conn[idx_L6_SOM][idx_L6_PV] = conn[idx_L5_SOM][idx_L5_PV]
        conn[idx_L6_SOM][ idx_L6_SOM] = conn[idx_L5_SOM][idx_L5_SOM]

    def set_model_by_module(self):
        """Set the model by module."""
        if len(sys.argv) < 7:
            self.set_default_module()
            return
        # data path
        self.network.sim_dict["data_path"] = sys.argv[1].split("touched")[0]
        # module
        self.module = sys.argv[2]
        # set model by module
        if self.module == "rbg":
            Ks = {"Exc": int(sys.argv[3]), "PV": int(sys.argv[4]), "SOM": int(sys.argv[5]), "VIP": int(sys.argv[6])}
            self.Ks_static = Ks
            self.Ks_stp = Ks
        elif self.module == "shallow":
            self.tweak_shallow(float(sys.argv[3]), 1.0, float(sys.argv[4]), float(sys.argv[5]))
            self.set_thalamus()
        elif self.module == "tc":
            self.tweak_tc(
                1.0, float(sys.argv[3]), 1.0, float(sys.argv[4]),
                float(sys.argv[5]), float(sys.argv[5]), float(sys.argv[5]))
            self.set_thalamus()
        elif self.module == "neuron":
            np.random.seed(int(sys.argv[6]))
            self.param_sd = int(sys.argv[3])/100
            for i in range(len(self.net_dict["populations"])):
                tau_m = self.net_dict["ctsp"]["tau_m"][i]
                C_m = self.net_dict["ctsp"]["C_m"][i]
                V_th = self.net_dict["ctsp"]["V_th"][i]
                self.net_dict["ctsp"]["tau_m"][i] = np.random.uniform(tau_m*(1-2*self.param_sd), tau_m*(1+2*self.param_sd))
                self.net_dict["ctsp"]["C_m"][i] = np.random.uniform(C_m*(1-2*self.param_sd), C_m*(1+2*self.param_sd))
                self.net_dict["ctsp"]["V_th"][i] = np.random.uniform(V_th*(1+2*self.param_sd), V_th*(1-2*self.param_sd))
            if int(sys.argv[4]) > 0:
                self.use_stp = True
            self.set_ctype_stim(int(sys.argv[5]))
            self.sim_dict["master_seed"] = int(sys.argv[6])
        elif self.module == "ctypestim":
            self.use_stp = bool(int(sys.argv[3]))
            CTYPE_STIM_N_LEVELS = int(sys.argv[4])
            self.ctype_stim = int(float(sys.argv[5]))
            self.sim_dict["master_seed"] = int(sys.argv[6])
            for i, x in enumerate(sys.argv[7:]):
                CTYPE_STIM_RATES[i] = int(x)
        elif self.module == "connections":
            self.use_stp = bool(int(sys.argv[3]))
            if int(sys.argv[4]) == 0:
                self.kill_recurrent_connections(connections="intralayer")
            if int(sys.argv[5]) == 0:
                self.kill_recurrent_connections(connections="interlayer")
            self.save_frs = True
        elif self.module == "paradox":
            self.ctype_stim = 1 # L2/3 PV
            CTYPE_STIM_RATES[1] = float(sys.argv[3])
            e2e_factor = 1/float(sys.argv[4]) if float(sys.argv[4]) > 0 else 0.0
            self.set_conn_factors(["L23_Exc"], ["L23_Exc"], e2e_factor, aspect="weight") # L2/3 E-to-E factor
            ko = int(sys.argv[5]) # Knock-out connections
            if ko == 1:
                self.set_conn_factors(["L23_VIP"], ["L23_Exc", "L23_PV", "L23_VIP"], 0, aspect="prob")
            elif ko == 2:
                self.kill_l4_l5_l6()
            elif ko == 3:
                self.set_conn_factors(["L23_VIP"], ["L23_Exc", "L23_PV", "L23_VIP"], 0, aspect="prob")
                self.kill_l4_l5_l6()
            else:
                pass
            self.sim_dict["master_seed"] = int(sys.argv[6])
        elif self.module == "ctype_mod":
            # ctypestim with modified parameters
            self.Ks_static["SOM"] += int(sys.argv[3])
            self.Ks_stp["SOM"] += int(sys.argv[3])
            self.Ks_static["VIP"] += int(sys.argv[4])
            self.Ks_stp["VIP"] += int(sys.argv[4])
            conn = int(sys.argv[5])
            pre_index = self.net_dict["populations"].index("L4_SOM")
            post_index = self.net_dict["populations"].index("L4_PV")
            # if conn in [2, 3, 4, 6, 7, 8]:
            #     self.use_stp = True
            if conn == 2:
                self.use_stp = True
            elif conn == 3:
                self.use_stp = True
                self.stp_KO = {"E": "SOM"}
            elif conn == 4:
                self.use_stp = True
                self.stp_KO = {"PV": "SOM"}
            elif conn == 5:
                # 50 % L4 SOM=>PV
                self.net_dict["conn_probs"][post_index][pre_index] *= 0.5
            elif conn == 6:
                # 50 % L4 SOM=>PV and STP
                self.use_stp = True
                self.net_dict["conn_probs"][post_index][pre_index] *= 0.5
            elif conn == 7:
                self.use_stp = True
                self.stp_KO = {"PV": "E"}
                print("conn == 7")
            elif conn == 8:
                self.use_stp = True
                self.stp_KO = {"PV": ["E", "SOM"]}
            elif conn == 9:
                self.use_stp = True
                self.stp_KO = {"SOM": "PV"}
                print("conn == 7")
            elif conn == 10:
                self.use_stp = True
                self.stp_KO = {"PV": "SOM", "SOM": "PV"}
            self.sim_dict["master_seed"] = int(sys.argv[6])
            self.ctype_stim = int(sys.argv[7])
        elif self.module == "tc_adjusted":
            # modifications for the TC-adjusted model version
            self.thalamus = True
            self.use_stp = bool(int(sys.argv[3]))
            if bool(int(sys.argv[4])):
                self.tweak_shallow(exc_factor=0.5, pv_factor=1.0, som_factor=0.7, vip_factor=0.2)
            if bool(int(sys.argv[5])):
                self.tweak_tc(1.0, 1.5, 1.0, 1.1, 1.2, 1.2, 1.2)
            self.sim_dict["master_seed"] = int(sys.argv[6])
            self.weight_record = bool(int(sys.argv[7]))
        elif self.module == "gs":
            # ground state
            self.use_stp = bool(int(sys.argv[3]))
            self.sim_dict["master_seed"] = int(sys.argv[6])
            self.weight_record = bool(int(sys.argv[7]))
            self.save_frs = True
        else:
            self.use_stp = bool(int(sys.argv[3]))
            self.thalamus = bool(int(float(sys.argv[4])))
            self.ctype_stim = int(float(sys.argv[5]))
            self.sim_dict["master_seed"] = int(sys.argv[6])
            self.weight_record = bool(int(sys.argv[7]))
            self.save_frs = True
        self.set_default_module()
        os.system(f"mkdir -p {self.network.sim_dict['data_path']}")

    def set_stp(self):
        print("Use STP.")
        stp = STP(self.network, "STP/stp.json", self.network.sim_dict["data_path"])
        for key, value in self.stp_KO.items():
            if key in self.net_dict["stp_dict"]:
                if isinstance(value, str) and value in self.net_dict["stp_dict"][key]:
                    del self.net_dict["stp_dict"][key][value]
                    print(f"set_stp(): {key}=>{value} is excluded.")
                elif isinstance(value, list):
                    for x in value:
                        if isinstance(x, str) and x in self.net_dict["stp_dict"][key]:
                            del self.net_dict["stp_dict"][key][x]
                            print(f"set_stp(): {key}=>{x} is excluded.")
        stpwfit = STPwfit(self.network, Analysis(self.network, load=False))
        os.system("> use_stp.out")

    def set_thalamus(self):
        print("Use thalamic input.")
        self.stim_dict["thalamic_input"] = True
        self.sim_dict["t_sim"] = 20000.0
        self.network.rs_window = (5000.0, 10000.0)

    def set_default_module(self):
        """Set the model for STP, thalamic input, cell-type-specific-stimulation, etc."""
        self.set_Ks(self.Ks_static)
        if self.use_stp:
            self.set_Ks(self.Ks_stp) # testing
            self.set_stp()
        if self.thalamus:
            self.set_thalamus()
        if self.ctype_stim >= 0:
            self.save_frs = False
            if self.ctype_stim < 7:
                self.set_ctype_stim(self.ctype_stim)
            # For L4 SOM test
            elif self.ctype_stim == 101 or self.ctype_stim == 102:
                # Code 102: Half the L4_SOM=>L4_PV probability
                if self.ctype_stim == 102:
                    pre_index = self.net_dict["populations"].index("L4_SOM")
                    post_index = self.net_dict["populations"].index("L4_PV")
                    self.net_dict["conn_probs"][post_index][pre_index] *= 0.5
                self.set_ctype_stim(6)
            # For paradoxical effect
            elif self.ctype_stim == 201:
                CTYPE_STIM_RATES[1] = 100.0
                self.set_ctype_stim(1)
            else:
                raise ValueError(
                    "Cell-type-specific stimulation code must be 0--6, 101, 102, or 201"
                )
        if self.use_stp:
            self.set_Ks(self.Ks_stp)
        if self.kill_l4_l5_l6_flag:
            for i in range(4, 13):
                self.net_dict["K_ext"][i] = 0
        if self.weight_record:
            print("Set weight_recorder!")
            self.net_dict["rec_dev"] += ["weight_recorder"]

    def set_ctype_stim(self, target, dict_in=None, randomize=False):
        """Set the model for cell-type-specific stimulation."""
        if CTYPE_STIM_N_REPEAT == 0:
            return
        if target < 0:
            return
        print("Use cell-type-specific stimulation.")
        self.sim_dict["t_sim"] = 10000.0
        self.network.rs_window = (5000.0, 10000.0)
        max_rate = float(CTYPE_STIM_RATES[target])
        if dict_in is None:
            dict_in = {
                "type": "poisson",
                "n_repeat": CTYPE_STIM_N_REPEAT,
                "start": self.sim_dict["t_sim"],
                "duration": 1000.0,
                "interval": 1000.0,
                "targets": [target],
                "levels": np.arange(
                    0.0, max_rate + 0.1, max_rate / CTYPE_STIM_N_LEVELS
                ),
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

    def plot_tweak(self, matrix_before, matrix_after, title="tweak"):
        matrix_tweak = (np.array(matrix_after)/np.array(matrix_before))
        fig, ax = plt.subplots()
        im = ax.imshow(matrix_tweak, cmap="RdBu_r", vmin=0.0, vmax=2.0)
        # Set ticks and label them
        ax.set_xticks(np.arange(len(matrix_tweak)), labels=self.net_dict['populations'])
        ax.set_yticks(np.arange(len(matrix_tweak)), labels=self.net_dict['populations'])
        # Rotate the tick labels and set their alignment.
        plt.setp(ax.get_xticklabels(), rotation=30, ha="right", rotation_mode="anchor")
        # Loop over data dimensions and create text annotations.
        for i in range(len(matrix_tweak)):
            for j in range(len(matrix_tweak)):
                text = ax.text(j, i, matrix_tweak[i, j], ha="center", va="center", color="k")
        ax.set_title(title)
        fig.tight_layout()
        file_name = title + ".png"
        # Save figure
        plt.savefig(file_name)
        plt.close()

    def tweak_shallow(self, exc_factor, pv_factor, som_factor, vip_factor):
        psp_before = copy.deepcopy(self.net_dict['psp_means'])
        self.set_conn_factors(
            ['L23_Exc', 'L4_Exc', 'L5_Exc', 'L6_Exc'],
            ['L23_Exc',], exc_factor, aspect='weight')
        self.set_conn_factors(
            ['L23_Exc', 'L4_Exc', 'L5_Exc', 'L6_Exc'],
            ['L23_PV',], pv_factor, aspect='weight')
        self.set_conn_factors(
            ['L23_Exc', 'L4_Exc', 'L5_Exc', 'L6_Exc'],
            ['L23_SOM'], som_factor, aspect='weight')
        self.set_conn_factors(
            ['L23_Exc', 'L4_Exc', 'L5_Exc', 'L6_Exc'],
            ['L23_VIP'], vip_factor, aspect='weight')
        psp_after = copy.deepcopy(self.net_dict['psp_means'])
        self.plot_tweak(psp_before, psp_after, title="tweak_shallow")

    def tweak_deep(self, pv_factor, som_factor, l5_factor, l6_factor):
        psp_before = copy.deepcopy(self.net_dict['psp_means'])
        self.set_conn_factors(
            ['L23_Exc', 'L4_Exc', 'L5_Exc', 'L6_Exc'],
            ['L5_PV', 'L6_PV'], pv_factor, aspect='weight')
        self.set_conn_factors(
            ['L23_Exc', 'L4_Exc', 'L5_Exc', 'L6_Exc'],
            ['L5_SOM', 'L6_SOM'], som_factor, aspect='weight')
        self.set_conn_factors(
            ['L5_PV'], ['L5_SOM'], l5_factor, aspect='weight')
        # self.set_conn_factors(
        #     ['L5_PV'], ['L6_Exc', 'L5_SOM'], l5_factor, aspect='weight')
        self.set_conn_factors(
            ['L6_PV'], ['L6_Exc', 'L6_SOM'], l6_factor, aspect='weight')
        psp_after = copy.deepcopy(self.net_dict['psp_means'])
        self.plot_tweak(psp_before, psp_after, title="tweak_deep")

    def kill_l4_l5_l6(self):
        self.set_conn_factors([0, 1, 2, 3], [4, 5, 6, 7, 8, 9, 10, 11, 12], 0, aspect="prob")
        self.set_conn_factors([4, 5, 6, 7, 8, 9, 10, 11, 12], [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], 0, aspect="prob")
        self.kill_l4_l5_l6_flag = True

    def kill_recurrent_connections(self, connections):
        set_l23 = set([0, 1, 2, 3])
        set_l4 = set([4, 5, 6])
        set_l5 = set([7, 8, 9])
        set_l6 = set([10, 11, 12])
        set_all = set(range(13))
        if connections == "intralayer":
            self.set_conn_factors(list(set_l23), list(set_l23), 0.0, aspect="prob")
            self.set_conn_factors(list(set_l4), list(set_l4), 0.0, aspect="prob")
            self.set_conn_factors(list(set_l5), list(set_l5), 0.0, aspect="prob")
            self.set_conn_factors(list(set_l6), list(set_l6), 0.0, aspect="prob")
        elif connections == "interlayer":
            self.set_conn_factors(list(set_l23), list(set_all-set_l23), 0.0, aspect="prob")
            self.set_conn_factors(list(set_l4), list(set_all-set_l4), 0.0, aspect="prob")
            self.set_conn_factors(list(set_l5), list(set_all-set_l5), 0.0, aspect="prob")
            self.set_conn_factors(list(set_l6), list(set_all-set_l6), 0.0, aspect="prob")
        else:
            print("kill_recurrent_connections(): connections must be intralayer or interlayer!")

    # Set connectivity, with lists
    def set_conn_factors(self, pre_list, post_list, factor, aspect='prob'):
        for pre in pre_list:
            for post in post_list:
                self.factor_conn(pre, post, factor, aspect)

    # Scale connectivity (probability or weight) by a factor
    def factor_conn(self, pre, post, factor, aspect):
        for i, prepop in enumerate(self.net_dict['populations']):
            for j, postpop in enumerate(self.net_dict['populations']):
                if (pre == prepop and post == postpop) or \
                    (pre == i and post == j):
                    if aspect == 'prob':
                        self.net_dict['conn_probs'][j][i] *= float(factor)
                    elif aspect == 'weight':
                        self.net_dict['psp_means'][j][i] *= float(factor)
                    else:
                        print('factor_conn(): Aspect error')

def save_rtf(btime, stime, mtime, spath):
    """Helper function to save timer data and calculate real-time factors"""
    print(f"Build time: {btime:.3f}")
    print(f"Simulate time & RTF: {stime:.3f} & {1000*stime/mtime:.3f}")
    with open(spath, "w") as f:
        f.write(
            "build_time,simulate_time,total_time,build_rtf,simulate_rtf,total_rtf\n"
        )
        f.write(
            f"{btime},{stime},{btime+stime},{1000*btime/mtime},{1000*stime/mtime},{1000*(btime+stime)/mtime}\n"
        )


class NumpyEncoder(json.JSONEncoder):
    """Helper class to handle the output format with numpy arrays."""

    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return json.JSONEncoder.default(self, obj)


def save_params(params, fnames, data_path):
    """Helper function to save the model parameters used."""
    for i, fname in enumerate(fnames):
        fpath = os.path.join(data_path, fname)
        out_file = open(fpath, "w")
        json.dump(params[i], out_file, indent=4, cls=NumpyEncoder)
        out_file.close()


def save_code(data_path):
    """Helper function to save the code used."""
    os.system(f'rsync -a *.py model analysis biology STP --exclude="*.png" --exclude="*.tif" {data_path}')


def clean(dpath, dev_list):
    """Helper function to clean spike recording files after simulation and analysis."""
    if os.path.isdir(dpath):
        for dev in dev_list:
            dev_fname = f"{dev}*.dat"
            os.system(f"rm -f {os.path.join(dpath, dev_fname)}")
            os.system(f"rm -f {os.path.join(dpath, 'static', dev_fname)}")
