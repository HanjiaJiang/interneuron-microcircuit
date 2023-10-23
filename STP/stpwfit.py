import os
import copy
import json
import random
from random import sample

import nest
import numpy as np

SPIKE_TYPE = 0  # 0: constant ISIs, 1: neuron ISIs, 2: pooled ISIs, 3: Poisson
DO_WFIT_ANYWAY = False
MS_PER_S = 1000.0
GS_START = 10000.0
GS_END = 15000.0

# Helpers for recording parameters that include arrays
class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return json.JSONEncoder.default(self, obj)

class STPwfit:
    def __init__(self, network, analysis, test_time_length=5000.0):
        # Prepare
        self.log = ""
        self.test_time_length = test_time_length
        self.itr_dict = {"itr_limit": 1000, "step": 10.0, "dev_cri": 0.1}
        self.network = copy.deepcopy(network)
        self.network.data_path = os.path.join(self.network.data_path, "static")
        self.network.net_dict["stp_dict"] = {}
        self.network.sim_dict["t_sim"] = GS_END
        self.network.sim_dict["data_path"] = self.network.data_path
        os.system("mkdir -p {}".format(self.network.data_path))
        self.network.build()
        self.net_dict = self.network.net_dict
        self.sim_dict = self.network.sim_dict
        self.stim_dict = self.network.stim_dict

        # Record net_dict used for fitting
        net_dict_path = os.path.join(self.network.data_path, "net_dict_for_stp.json")
        with open(net_dict_path, "w") as json_file:
            json.dump(self.network.net_dict, json_file, indent=4, cls=NumpyEncoder)

        # Skip if already done
        w_mod_stp_fn = os.path.join(self.network.data_path, "w_mod_stp.csv")
        if os.path.isfile(w_mod_stp_fn) and not DO_WFIT_ANYWAY:
            print("STPwfit: Fitting has been done already!!")
            network.net_dict["w_mod_stp"] = np.loadtxt(w_mod_stp_fn, delimiter=",")
            network.w_mod_by_key("w_mod_stp")
            return
        else:
            print(f"STPwfit: Data of STP weight fitting will be written to {self.network.data_path}")

        # Simulate
        print(f'STPwfit: K_ext = {self.net_dict["K_ext"]}')
        # self.network = Network(self.sim_dict, self.net_dict, self.stim_dict)
        # self.network.setup()
        self.static_weights = copy.deepcopy(self.network.psc_means[:, :13])
        self.stp_weights = copy.deepcopy(self.static_weights)
        if os.path.isfile(
            os.path.join(self.network.data_path, "load-spike_recorder.pkl")
        ):
            run_sim = False
        else:
            print("Running simulation...")
            run_sim = True
            self.network.simulate()

        # Analyze
        self.analysis = copy.deepcopy(analysis)
        self.analysis.network = self.network
        self.analysis.path = self.network.data_path
        self.analysis.pdict["suffix"] = "_static"
        self.analysis.pdict["run_sim"] = run_sim
        self.analysis.load()
        # self.analysis = Analysis(
        #     self.net_dict, self.sim_dict, suffix="_static", run_sim=run_sim
        # )
        self.analysis.run((GS_START, GS_END))
        # self.analysis.calc_frs(GS_START, GS_END)
        # self.analysis.calc_pop(plot=True)
        self.stat_frs = self.analysis.rdict["results_pop"]["fr_data_mu"].values
        print(f"Original model firing rates:\n{self.stat_frs}")

        # Get ISI data
        self.get_all_isi()

        # Fit (must use network, which has STP)
        self.loop_projections(network.net_dict["populations"], network.net_dict["stp_dict"])

        # Output
        network.net_dict["w_mod_stp"] = self.stp_weights / self.static_weights
        network.w_mod_by_key("w_mod_stp")
        np.savetxt(w_mod_stp_fn, network.net_dict["w_mod_stp"], fmt="%22.20f", delimiter=",")
        np.savetxt(
            w_mod_stp_fn.replace(".csv", "_view.csv"),
            network.net_dict["w_mod_stp"],
            fmt="%10.3f",
            delimiter=",",
        )

        # Log
        log_path = os.path.join(self.network.data_path, "STPwfit.log")
        with open(log_path, "w") as f:
            f.write(self.log)
            f.close()

    # Get all ISIs from firing data
    def get_all_isi(self, start=5000.0, stop=15000.0):
        self.isi_all = {}
        data_all = self.analysis.get_data(start, stop)
        populations = self.net_dict["populations"]
        for i in range(len(populations)):
            data_pop = data_all[i]
            pop_name = populations[i]
            isi_pop = []
            for id in set(data_pop[:, 0]):
                times_id = data_pop[data_pop[:, 0] == id][:, 1]
                isi_pop.append(np.diff(times_id).tolist())
            self.isi_all[pop_name] = isi_pop
            # verify firing rate
            n_pop = (
                self.analysis.pdict["gids"][i][1]
                - self.analysis.pdict["gids"][i][0]
                + 1
            )
            pop_fr = 1000 * (len(data_pop) / n_pop) / (stop - start)
            print(f"{pop_name} firing rate = {pop_fr:.3f}")

    # Get the last weight during the recording period
    def get_weight_record(self, wr):
        status = nest.GetStatus(wr)[0]
        return status["events"]["weights"][-1]

    # Generate Poisson spikes with given firing rate and time window
    def generate_poisson_spikes(self, fr, start, stop):
        t = start
        spk_ts_poisson = []
        while t < stop:
            spk_ts_poisson.append(t)
            dt = np.random.exponential(MS_PER_S / fr)
            t += dt
        # return spike times in ms
        return spk_ts_poisson

    # Generate spikes from pooled ISIs from all neurons in one population
    def generate_spikes_from_pooled_isi(self, pop_idx, resol, stop):
        t = resol
        spk_ts_isi = []
        isi_pop = self.isi_all[self.net_dict["populations"][pop_idx]]
        isi_shuffled = []
        for x in isi_pop:
            isi_shuffled += x
        random.shuffle(isi_shuffled)
        for isi in isi_shuffled:
            spk_ts_isi.append(t)
            t += isi
            if t >= stop:
                break
        return spk_ts_isi

    # Generate spikes from ISIs of one sampled neuron
    def generate_spikes_from_neuron_isi(self, pop_idx, start, stop):
        pop_name = self.net_dict["populations"][pop_idx]
        isi_pop = self.isi_all[pop_name]
        count = 0
        spk_ts = []
        min_n_spikes = 0.5 * self.stat_frs[pop_idx] * (stop / 1000.0)
        print(f"{pop_name}, minimal n of spikes demanded = {min_n_spikes}")
        while len(spk_ts) < min_n_spikes:
            assert count < 10000, "generate_spikes_from_neuron_isi() failed!"
            isi_list = sample(isi_pop, 1)[0]
            t = start
            spk_ts = []
            for isi in isi_list:
                spk_ts.append(t)
                t += isi
                if t >= stop:
                    break
            count += 1
        return spk_ts

    # Fit the weight for a projection
    def fit_single_stp(
        self,
        stp_in,
        pre_idx,
        post_idx,
        stat_weight,
        stat_fr,
        tau_rec_0=1e-10,
        pre_type="Exc",
        spk_ts=None,
    ):
        # deep copy spike train
        spk_ts_ = copy.deepcopy(spk_ts)

        # fit step
        step = self.itr_dict["step"]

        # STP dict
        stp = copy.deepcopy(stp_in)
        if "E" in pre_type:
            stp["tau_psc"] = self.net_dict["neuron_params"]["tau_syn_ex"]
        else:
            stp["tau_psc"] = self.net_dict["neuron_params"]["tau_syn_in"]
        stp["weight"] = stat_weight
        if stp["tau_rec"] == 0:
            stp["tau_rec"] = tau_rec_0

        # cell parameters
        ctsp = self.net_dict["ctsp"]
        neuron_params = {
            "tau_syn_ex": self.net_dict["neuron_params"]["tau_syn_ex"],
            "tau_syn_in": self.net_dict["neuron_params"]["tau_syn_in"],
            "E_L": ctsp["E_L"][post_idx],
            "V_th": ctsp["V_th"][post_idx],
            "C_m": ctsp["C_m"][post_idx],
            "tau_m": ctsp["tau_m"][post_idx],
            "V_reset": ctsp["V_reset"][post_idx],
            "t_ref": self.net_dict["neuron_params"]["t_ref"],
        }

        # handle spike train; if none given, assign spikes with constant ISIs
        if spk_ts is None:
            spk_ts_ = np.arange(
                nest.resolution, self.test_time_length, MS_PER_S / stat_fr
            )
        spk_ts_ = np.round(spk_ts_, decimals=1)

        # print and save spikes
        tmp_str = "spikes: " + ", ".join([f"{t:.1f}" for t in spk_ts_])
        print(tmp_str)
        self.log += tmp_str + "\n"

        # iterate until desired closeness reached
        for i in range(self.itr_dict["itr_limit"]):
            # reset NEST everytime
            nest.ResetKernel()
            nest.set_verbosity("M_ERROR")
            nest.print_time = False

            # set weight recorder
            wr = nest.Create("weight_recorder")
            nest.CopyModel("tsodyks_synapse", "wr_synapse", {"weight_recorder": wr[0]})
            stp["synapse_model"] = "wr_synapse"

            # set generator and neurons
            spk_gen = nest.Create(
                "spike_generator", params={"spike_times": spk_ts_}
            )
            pre_parrot = nest.Create("parrot_neuron")
            post_neuron = nest.Create(
                self.net_dict["neuron_model"], params=neuron_params
            )

            # connect and simulate
            nest.Connect(spk_gen, pre_parrot, syn_spec={"weight": 1.0})
            nest.Connect(pre_parrot, post_neuron, syn_spec=stp)
            nest.Simulate(self.test_time_length)

            # get resultant weight
            stp_steady_weight = self.get_weight_record(wr)
            tmp_str = "{}. step, static, initial, steady={:.1f}, {:.1f}, {:.1f}, {:.1f}\n".format(
                i, step, stat_weight, stp["weight"], stp_steady_weight
            )
            self.log += tmp_str

            # modify initial weight according to result
            deviation = stat_weight - stp_steady_weight
            if abs(deviation) < step:
                step *= 0.5
            if abs(deviation) < self.itr_dict["dev_cri"]:
                tmp_str = "deviation={:.2}".format(deviation) + "\n"
                print(tmp_str)
                self.log += tmp_str
                break
            stp["weight"] += np.sign(deviation) * step

            # break when n of iteration > limit
            if i == self.itr_dict["itr_limit"] - 1:
                tmp_str = (
                    "deviation={:.2}, stopped at {}!".format(
                        deviation, self.itr_dict["itr_limit"]
                    )
                    + "\n"
                )
                print(tmp_str)
                self.log += tmp_str

        return stp["weight"]

    def make_all_spikes(self):
        spk_ts_list = []
        for i, pre_pop in enumerate(self.net_dict["populations"]):
            if SPIKE_TYPE == 1:
                spk_ts_list.append(
                    self.generate_spikes_from_neuron_isi(
                        i, nest.resolution, self.test_time_length
                    )
                )
            elif SPIKE_TYPE == 2:
                spk_ts_list.append(
                    self.generate_spikes_from_pooled_isi(
                        i, nest.resolution, self.test_time_length
                    )
                )
            elif SPIKE_TYPE == 3:
                spk_ts_list.append(
                    self.generate_poisson_spikes(
                        self.stat_frs[i], nest.resolution, self.test_time_length
                    )
                )
            else:
                spk_ts_list.append(None)
        return spk_ts_list

    # Loop through projections to fit the weight
    def loop_projections(self, populations, stp_dict):
        # prepare presynaptic spikes for all presynaptic neurons
        spk_ts_by_pop = self.make_all_spikes()
        # post_ctype, pre_ctype: E, PV, or L23E, ...
        for a, (pre_ctype, stps) in enumerate(stp_dict.items()):
            if not isinstance(stps, dict):
                continue
            for b, (post_ctype, stp) in enumerate(stps.items()):
                # populations: L23E, L23PV, ...
                for c, pre_pop in enumerate(populations):
                    for d, post_pop in enumerate(populations):
                        # e.g. (E in L23E) or (L23E in L23E)
                        if pre_ctype in pre_pop and post_ctype in post_pop:
                            tmp_str = f"{pre_pop}->{post_pop}"
                            print(tmp_str)
                            self.log += tmp_str + "\n"
                            self.stp_weights[d, c] = self.fit_single_stp(
                                stp,
                                c,
                                d,
                                self.static_weights[d, c],
                                self.stat_frs[c],
                                pre_type=pre_pop,
                                spk_ts=spk_ts_by_pop[c],
                            )
                            self.log += "\n"
