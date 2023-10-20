# Building main model
import os
import copy
import json

import nest
import numpy as np

from . import tools


class Network:
    def __init__(self, w_mod_mtx=None):
        self.read_params_from_json()
        self.setup_psp_and_delay()
        self.data_path = self.sim_dict["data_path"]
        self.w_mod_by_key("w_mod_custom")
        self.w_mod_by_key("w_mod_stp")
        if nest.Rank() == 0:
            os.system(f"mkdir -p {self.data_path}")
            print("Data will be written to %s" % self.data_path)

    def build(self):
        """Build network with NEST."""
        self.setup_nest()
        self.create_populations()
        self.create_devices()
        self.create_background()
        # self.create_perturbs()
        self.connect_cortex()
        if self.net_dict["poisson_input"]:
            self.connect_background()
        # if self.stim_dict["thalamic_input"]:
        #     self.create_thalamic_input()
        #     self.connect_thalamus()
        self.connect_devices()

    def read_params_from_json(self):
        """Read parameters from .json files"""
        for file_name in os.listdir("model"):
            print(file_name)
            file_name_ = os.path.join("model", file_name)
            if "net_dict.json" in file_name_:
                with open(file_name_, "r") as jf:
                    self.net_dict = json.load(jf)
            elif "sim_dict.json" in file_name_:
                with open(file_name_, "r") as jf:
                    self.sim_dict = json.load(jf)
            elif "stim_dict.json" in file_name_:
                with open(file_name_, "r") as jf:
                    self.stim_dict = json.load(jf)

    def setup_psp_and_delay(self):
        """Return arrays of means and standard deviations of PSP and delays."""
        n_pops = len(self.net_dict["populations"])
        # PSPs
        psp_means = np.full((n_pops, n_pops), self.net_dict["PSP_E"][0])
        psp_stds = np.full((n_pops, n_pops), self.net_dict["PSP_E"][1])
        # Delays
        delay_means = np.full((n_pops, n_pops), self.net_dict["delays_E"][0])
        delay_stds = np.full((n_pops, n_pops), self.net_dict["delays_E"][1])
        # For inhibitory neurons
        for i, pop_name in enumerate(self.net_dict["populations"]):
            if "Exc" not in pop_name:
                psp_means[:, i] *= self.net_dict["g"]
                delay_means[:, i] = self.net_dict["delays_I"][0]
                delay_stds[:, i] = self.net_dict["delays_I"][1]
        self.net_dict.update({"psp_means": psp_means, "psp_stds": psp_stds, "delay_means": delay_means, "delay_stds": delay_stds})

    def w_mod_by_key(self, key):
        """Modify weights specified by key."""
        if key in self.net_dict and isinstance(self.net_dict[key], np.ndarray) and self.net_dict[key].shape == self.net_dict["psp_means"].shape:
            self.net_dict["psp_means"] *= self.net_dict[key]
            print(f"Weight modification: {key}")

    def setup_nest(self):
        nest.ResetKernel()
        master_seed = self.sim_dict["master_seed"]
        if nest.Rank() == 0:
            print("Master seed: %i " % master_seed)
        nest.local_num_threads = self.sim_dict["local_num_threads"]
        N_tp = nest.GetKernelStatus(["total_num_virtual_procs"])[0]
        self.pyrngs = [
            np.random.RandomState(s)
            for s in list(range(master_seed, master_seed + N_tp))
        ]
        self.sim_resolution = self.sim_dict["sim_resolution"]
        kernel_dict = {
            "resolution": self.sim_resolution,
            "rng_seed": master_seed,
            "overwrite_files": self.sim_dict["overwrite_files"],
            "print_time": self.sim_dict["print_time"],
        }
        nest.SetKernelStatus(kernel_dict)

    def create_populations(self):
        """Create cortical populations."""
        # intracortical PSCs
        self.psc_means = tools.get_weight_mtx(self.net_dict)
        self.psc_stds = self.net_dict["psp_stds"]
        # thalamocortical PSCs
        self.psc_means = np.hstack((self.psc_means, np.zeros((len(self.psc_means), 1))))
        self.psc_stds = np.hstack((self.psc_stds, np.zeros((len(self.psc_stds), 1))))
        # cell-type-specific parameters
        ctsp = self.net_dict["ctsp"]
        # GIDs
        if os.path.isfile(os.path.join(self.data_path, "population_GIDs.dat")):
            os.remove(os.path.join(self.data_path, "population_GIDs.dat"))
        gid_file = open(os.path.join(self.data_path, "population_GIDs.dat"), "w+")
        # setup populations
        self.populations = []  # pointers to populations
        for i, name in enumerate(self.net_dict["populations"]):
            population = nest.Create(self.net_dict["neuron_model"], int(self.net_dict["N_full"][i]))
            nest.SetStatus(
                population,
                {
                    "E_L": ctsp["E_L"][i],
                    "V_th": ctsp["V_th"][i],
                    "C_m":  ctsp["C_m"][i],
                    "tau_m":  ctsp["tau_m"][i],
                    "V_reset":  ctsp["V_reset"][i],
                    "t_ref": self.net_dict["neuron_params"]["t_ref"],
                    "tau_syn_ex": self.net_dict["neuron_params"]["tau_syn_ex"],
                    "tau_syn_in": self.net_dict["neuron_params"]["tau_syn_in"],
                },
            )
            self.populations.append(population)
            gid_file.write(
                "%d  %d \n" % (population.tolist()[0], population.tolist()[-1])
            )
        gid_file.close()
        for thread in np.arange(nest.GetKernelStatus("local_num_threads")):
            local_nodes = nest.GetNodes(
                {"synapse_model": self.net_dict["neuron_model"], "thread": thread},
                local_only=True,
            )[0]
            vp = nest.GetStatus(local_nodes)[0]["vp"]
            # vp is the same for all local nodes on the same thread
            nest.SetStatus(
                local_nodes,
                "V_m",
                self.pyrngs[vp].normal(
                    self.net_dict["neuron_params"]["V0_mean"], # caution
                    self.net_dict["neuron_params"]["V0_sd"],
                    len(local_nodes),
                ),
            )

    def create_devices(self):
        self.spike_recorder = []
        self.voltmeter = []
        for i, pop in enumerate(self.populations):
            if "spike_recorder" in self.net_dict["rec_dev"]:
                recdict = {
                    "record_to": "ascii",
                    "label": os.path.join(self.data_path, "spike_recorder"),
                }
                self.spike_recorder.append(
                    nest.Create("spike_recorder", params=recdict)
                )
            if "voltmeter" in self.net_dict["rec_dev"]:
                recdictv = {
                    "record_to": "ascii",
                    "label": os.path.join(self.data_path, "voltmeter"),
                }
                self.voltmeter.append(nest.Create("voltmeter", params=recdictv))
        if "weight_recorder" in self.net_dict["rec_dev"]:
            self.copysynapses = []
            wrdict = {
                "record_to": "ascii",
                "label": os.path.join(self.data_path, "weight_recorder"),
                "start": 10000.0,
                "stop": 11000.0,
            }
            self.weight_recorder = nest.Create("weight_recorder", params=wrdict)
            print("weight_recorder created")

    def create_thalamic_input(self):
        if self.stim_dict["thalamic_input"]:
            if nest.Rank() == 0:
                print("Thalamic input provided")
            self.thalamic_population = nest.Create(
                "parrot_neuron", self.stim_dict["n_thal"]
            )
            if "thalamic_inhomogeneous" in self.stim_dict:
                print("thalamic: inhomogeneous poisson")
                for x in range(len(self.stim_dict["times"])):
                    generator = nest.Create("inhomogeneous_poisson_generator")
                    nest.SetStatus(
                        generator,
                        {
                            "rate_times": self.stim_dict["thalamic_inhomogeneous"][
                                "rate_times"
                            ][x],
                            "rate_values": self.stim_dict["thalamic_inhomogeneous"][
                                "rate_shape"
                            ][x],
                        },
                    )
                    nest.Connect(generator, self.thalamic_population)
            else:
                print("thalamic: homogeneous poisson")
                for i, time in enumerate(self.stim_dict["times"]):
                    generator = nest.Create("poisson_generator")
                    nest.SetStatus(
                        generator,
                        {
                            "rate": self.stim_dict["thalamic_homogeneous"]["rate"],
                            "start": time,
                            "stop": time
                            + self.stim_dict["thalamic_homogeneous"]["duration"],
                        },
                    )
                    nest.Connect(generator, self.thalamic_population)
        else:
            if nest.Rank() == 0:
                print("Thalamic input not provided")

    def create_background(self):
        if nest.Rank() == 0:
            print("Background input created")
        if self.net_dict["poisson_input"]:
            rate_ext = np.array(self.net_dict["bg_rate"]) * self.net_dict["K_ext"]
            self.poisson = []
            for i, target_pop in enumerate(self.populations):
                poisson = nest.Create("poisson_generator")
                nest.SetStatus(poisson, {"rate": rate_ext[i]})
                self.poisson.append(poisson)

    def create_perturbs(self):
        ptb_dict = self.stim_dict["perturbs"]
        if ptb_dict["n_repeat"] > 0:
            self.perturbs = []
            duration = ptb_dict["duration"]
            perturbs_type = ptb_dict["type"]
            generator_type = "{}_generator".format(perturbs_type)
            ctsp = self.net_dict["ctsp"]
            for i, level in enumerate(ptb_dict["levels"]):
                print(
                    "perturbs: {:.0f} spikes/s, {}".format(
                        level, ptb_dict["starts"][str(level)]
                    )
                )
                if level <= 0:
                    continue
                for j, start in enumerate(ptb_dict["starts"][str(level)]):
                    params = {"start": start, "stop": start + duration}
                    if perturbs_type == "dc":
                        params["amplitude"] = level
                    elif perturbs_type == "ac":
                        params["amplitude"] = ptb_dict["ac"]["amplitude"]
                        params["frequency"] = ptb_dict["ac"]["frequency"]
                        params["phase"] = ptb_dict["ac"]["phase"]
                    elif perturbs_type == "poisson":
                        params["rate"] = level
                    # print(params)
                    gen = nest.Create(generator_type, params=params)
                    self.perturbs.append(gen)
                    for k in ptb_dict["targets"]:
                        if perturbs_type == "poisson":
                            w = tools.calc_psc(
                                self.net_dict["PSP_ext"],
                                ctsp["C_m"][k],
                                ctsp["tau_m"][k],
                                self.net_dict["neuron_params"]["tau_syn_ex"],
                            )
                            nest.Connect(gen, self.populations[k], syn_spec={"weight": w})
                        else:
                            nest.Connect(gen, self.populations[k])
            # step current suppress
            if "suppress_current" in ptb_dict:
                curr_gen = nest.Create(
                    "step_current_generator",
                    params={
                        "amplitude_times": [ptb_dict["start"], ptb_dict["end"]],
                        "amplitude_values": [ptb_dict["suppress_current"], 0.0],
                    },
                )
                nest.Connect(curr_gen, self.populations[ptb_dict["suppress_pop"]])

    def assign_stp(self, syn_dict, stp_dict, source, target, tau_syn, tau_rec_0=1e-10): # caution
        """Assign STPs according to the connection."""
        if isinstance(stp_dict, dict):
            for k1, v1 in stp_dict.items():
                if not isinstance(v1, dict):
                    continue
                for k2, v2 in v1.items():
                    if k1 in source and k2 in target:
                        syn_dict.update(copy.deepcopy(v2))
                        syn_dict["tau_psc"] = tau_syn
                        if syn_dict["tau_rec"] == 0:
                            syn_dict["tau_rec"] = tau_rec_0
        return syn_dict

    # def connect_multi(
    #     self,
    #     multi,
    #     source,
    #     target,
    #     conn_dict,
    #     syn_dict,
    #     rtypes=None,
    #     factors=None,
    #     taus=None,
    #     source_type="Exc",
    #     target_type=None,
    # ):
    #     # Get given multisynapse parameters
    #     if (
    #         isinstance(rtypes, list)
    #         and isinstance(factors, list)
    #         and isinstance(taus, list)
    #         and len(rtypes) == len(factors) == len(taus)
    #     ):
    #         pass
    #     # Get default multisynapse parameters
    #     else:
    #         exc_taus = self.net_dict["multisynapse"]["exc_taus"]
    #         inh_taus = self.net_dict["multisynapse"]["inh_taus"]
    #         if "Exc" in source_type:
    #             rtypes = list(range(1, len(exc_taus) + 1))
    #             factors = self.net_dict["multisynapse"]["exc_scale_factors"]
    #             taus = exc_taus
    #         else:
    #             rtypes = list(
    #                 range(len(exc_taus) + 1, len(exc_taus) + len(inh_taus) + 1)
    #             )
    #             factors = self.net_dict["multisynapse"]["inh_scale_factors"]
    #             taus = inh_taus
    #     # Do multisynapse
    #     if multi:
    #         for i, (rtype, factor, tau) in enumerate(zip(rtypes, factors, taus)):
    #             # Copy
    #             syn_dict_tmp = copy.deepcopy(syn_dict)
    #             syn_dict_tmp.update({"receptor_type": rtype})
    #             # Weight
    #             if isinstance(syn_dict_tmp["weight"], float):
    #                 syn_dict_tmp["weight"] *= factor
    #             elif isinstance(syn_dict_tmp["weight"], dict):
    #                 try:
    #                     syn_dict_tmp["weight"]["mu"] *= factor
    #                     syn_dict_tmp["weight"]["sigma"] *= factor
    #                 except KeyError:
    #                     print("connect_multi(): 'weight' KeyError")
    #                     continue
    #             else:
    #                 print("connect_multi(): 'weight' is not float or dict")
    #                 continue
    #             # STP
    #             if (
    #                 "synapse_model" in syn_dict_tmp
    #                 and syn_dict_tmp["synapse_model"] == "tsodyks_synapse"
    #             ):
    #                 syn_dict_tmp["tau_psc"] = tau
    #             # Connect
    #             nest.Connect(source, target, conn_spec=conn_dict, syn_spec=syn_dict_tmp)
    #     # Do single synapse
    #     else:
    #         # STP
    #         if (
    #             "synapse_model" in syn_dict
    #             and syn_dict["synapse_model"] == "tsodyks_synapse"
    #         ):
    #             if isinstance(taus, float):
    #                 syn_dict["tau_psc"] = taus
    #             elif isinstance(taus, list):
    #                 syn_dict["tau_psc"] = taus[0]
    #             else:
    #                 print("connect_multi(): 'tau_psc' not given")
    #                 print("source, target={},{}".format(source, target))
    #                 print("syn_dict[tau_psc]={}".format(syn_dict["tau_psc"]))
    #             # print(f'STP: source = {source_type}')
    #             if "weight_recorder" in self.net_dict["rec_dev"]:
    #                 # print(f"{source_type} to {target_type} is with weight_recorder")
    #                 self.add_wr_copysynapse(
    #                     "tsodyks_synapse", "tsodyks_synapse_wr", self.weight_recorder
    #                 )
    #                 syn_dict["synapse_model"] = "tsodyks_synapse_wr"
    #         # Connect
    #         # conns = nest.Connect(
    #         nest.Connect(source, target, conn_spec=conn_dict, syn_spec=syn_dict)
    #         # return_synapsecollection=True)
    #         # try:
    #         #     print(f"{len(source)}=>{len(target)}: {len(conns)} connections.")
    #         # except:
    #         #     print(f"{len(source)}=>{len(target)}: No connections!")

    def connect_cortex(self, inter_laminar_delay=1.0):
        if nest.Rank() == 0:
            print("Intracortical connections are established")
        # Get constant multi-synapse parameters
        tau_syn_ex = self.net_dict["neuron_params"]["tau_syn_ex"]
        tau_syn_in = self.net_dict["neuron_params"]["tau_syn_in"]
        stp_dict = self.net_dict["stp_dict"]
        for i, target_pop in enumerate(self.populations):
            for j, source_pop in enumerate(self.populations):
                # Get population parameters
                p = np.array(self.net_dict["conn_probs"])[i, j]
                source_name = self.net_dict["populations"][j]
                target_name = self.net_dict["populations"][i]
                if p <= 0.0:
                    continue
                w_mu = self.psc_means[i][j]
                w_sigma = abs(w_mu * self.psc_stds[i][j])
                d_mu = self.net_dict["delay_means"][i][j]
                d_sigma = self.net_dict["delay_stds"][i][j]
                tau_syn = tau_syn_ex if "Exc" in source_name else tau_syn_in
                # Determine conn_dict and syn_dict
                conn_dict = {
                    "rule": "pairwise_bernoulli",
                    "p": p,
                    "allow_autapses": True,
                }
                # Convert to lognormal parameters
                w_mu_, w_sigma_ = tools.get_lognormal(abs(w_mu), w_sigma)
                d_mu_, d_sigma_ = tools.get_lognormal(d_mu, d_sigma)
                syn_dict = {
                    "synapse_model": "static_synapse",
                    "weight": np.sign(w_mu)
                    * nest.random.lognormal(mean=w_mu_, std=w_sigma_),
                    "delay": nest.math.redraw(
                        nest.random.lognormal(mean=d_mu_, std=d_sigma_),
                        min=self.sim_resolution,
                        max=np.Inf,
                    ),
                }
                syn_dict = self.assign_stp(
                    syn_dict, stp_dict, source_name, target_name, tau_syn
                )
                multi = "multisynapse" in self.net_dict["neuron_model"]
                # STP
                if syn_dict["synapse_model"] == "tsodyks_synapse":
                    syn_dict["tau_psc"] = tau_syn
                    if "weight_recorder" in self.net_dict["rec_dev"]:
                        self.add_wr_copysynapse(
                            "tsodyks_synapse", "tsodyks_synapse_wr", self.weight_recorder
                        )
                        syn_dict["synapse_model"] = "tsodyks_synapse_wr"
                # Connect
                nest.Connect(source_pop, target_pop, conn_spec=conn_dict, syn_spec=syn_dict)

    def add_wr_copysynapse(self, synapse, copysynapse, wr):
        if copysynapse not in self.copysynapses:
            print("copysynapse {} added!".format(copysynapse))
            nest.CopyModel(synapse, copysynapse, {"weight_recorder": wr})
            self.copysynapses.append(copysynapse)

    def connect_background(self):
        """Connects background input to the microcircuit."""
        # cell-type-specific parameters
        ctsp = self.net_dict["ctsp"]
        if nest.Rank() == 0:
            print("Background input is connected")
        for i, target_pop in enumerate(self.populations):
            # population specific weights
            w = tools.calc_psc(
                self.net_dict["PSP_ext"],
                ctsp["C_m"][i],
                ctsp["tau_m"][i],
                self.net_dict["neuron_params"]["tau_syn_ex"],
            )
            syn_dict = {
                "synapse_model": "static_synapse",
                "weight": w,
                "delay": self.sim_resolution,
            }
            # Connect poisson->parrot
            parrots = nest.Create("parrot_neuron", self.net_dict["N_full"][i])
            nest.Connect(self.poisson[i], parrots, conn_spec={"rule": "all_to_all"})
            # Connect parrot->population
            nest.Connect(
                parrots, target_pop, conn_spec={"rule": "one_to_one"}, syn_spec=syn_dict
            )

    def connect_thalamus(self):
        """Connects the thalamic population to the microcircuit."""
        # For weight
        ctsp = self.net_dict["ctsp"]
        probs = self.stim_dict["conn_probs_th"]
        if nest.Rank() == 0:
            print("Thalamus connection established")
        for i, target_pop in enumerate(self.populations):
            if i >= len(probs) or probs[i] == 0.0:
                continue
            # Dictionary for syn_spec
            syn_dict_th = {}
            # For weights
            C_m, tau_m = ctsp["C_m"][i], ctsp["tau_m"][i]
            tau_syn = self.net_dict["neuron_params"]["tau_syn_ex"]
            w_mu = tools.calc_psc(self.stim_dict["PSP_th"][i], C_m, tau_m, tau_syn)
            w_sigma = w_mu * self.stim_dict["PSP_sd"][i]
            self.psc_means[i, -1] = w_mu
            self.psc_stds[i, -1] = self.stim_dict["PSP_sd"][i]
            # For delays
            d_mu = self.stim_dict["delay_th"][i]
            d_sigma = self.stim_dict["delay_th_sd"][i]
            # For STP (including weight scaling)
            target_name = self.net_dict["populations"][i]
            if self.stim_dict["STP"]["enabled"]:
                try:
                    th_stp = list(self.net_dict["stp_dict"]["Eth"].keys())
                except KeyError:
                    th_stp = []
                for key in th_stp:
                    if key in target_name:
                        stp = self.net_dict["stp_dict"]["Eth"][key]
                        if stp["tau_rec"] == 0:
                            stp["tau_rec"] = 1e-10
                        syn_dict_th.update(stp)
                        syn_dict_th["tau_psc"] = self.net_dict["neuron_params"][
                            "tau_syn_ex"
                        ]
                        if self.stim_dict["STP"]["compensate"]:
                            w_mu /= stp["U"]
                            w_sigma /= stp["U"]
                            # print(f'connect_thalamus(): U compensate = {1/stp["U"]} (Eth=>{key})')
            # Calculate weights and delays
            w_mu_, w_sigma_ = tools.get_lognormal(abs(w_mu), w_sigma)
            d_mu_, d_sigma_ = tools.get_lognormal(d_mu, d_sigma)
            # Set synapse dictionary accordingly
            syn_dict_th.update(
                {
                    "weight": nest.random.lognormal(mean=w_mu_, std=w_sigma_),
                    "delay": nest.math.redraw(
                        nest.random.lognormal(mean=d_mu_, std=d_sigma_),
                        min=self.sim_resolution,
                        max=np.Inf,
                    ),
                }
            )
            conn_dict = {"rule": "pairwise_bernoulli", "p": probs[i]}
            # Connect
            nest.Connect(self.thalamic_population, target_pop, conn_spec=conn_dict, syn_spec=syn_dict_th)

    def connect_devices(self, n_volt=20):
        """Connects the recording devices to the microcircuit."""
        for i, target_pop in enumerate(self.populations):
            if "voltmeter" in self.net_dict["rec_dev"]:
                if (
                    self.net_dict["populations"][i] in self.net_dict["vm_pops"]
                    or i in self.net_dict["vm_pops"]
                ):
                    nest.Connect(self.voltmeter[i], target_pop[:n_volt])
            if "spike_recorder" in self.net_dict["rec_dev"]:
                nest.Connect(target_pop, self.spike_recorder[i])

    def simulate(self, t_sim=None):
        """Simulates the microcircuit."""
        # tools.verify_print(self.data_path)
        if isinstance(t_sim, float):
            nest.Simulate(t_sim)
        else:
            nest.Simulate(self.sim_dict["t_sim"])
