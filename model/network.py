import os
import copy
import json

import nest
import numpy as np

from . import tools


class Network:
    """The class for creation of the main network model."""

    def __init__(self, rs_window=(10000.0, 15000.0), w_scale_key="w_mod_custom", scale=1.0, scale_n_only=1.0):
        # Scale of the model
        self.scale = scale
        self.scale_n_only = scale_n_only
        # Read network parameters from .json files
        self.read_params_from_json()
        # Set weights and delays for network connections
        self.set_weight_and_delay()
        # Set weight scaling specified by key
        self.w_scaling_by_key(w_scale_key)
        # Window for testing state analysis
        self.rs_window = rs_window
        # Set data path
        if nest.Rank() == 0:
            os.system(f"mkdir -p {self.sim_dict['data_path']}")
            print(f"Data will be written to {self.sim_dict['data_path']}")

    def build(self):
        """Build network with NEST."""
        self.setup_nest()
        self.create_populations()
        self.create_rec_devices()
        self.create_background()
        self.create_ctype_stim()
        self.connect_cortex()
        self.connect_background()
        self.create_thalamus()
        self.connect_thalamus()
        self.connect_rec_devices()

    def read_params_from_json(self):
        """Read parameters from .json files"""
        # Network
        with open("model/net_dict.json", "r") as jf:
            self.net_dict = json.load(jf)
            # scaling
            if self.scale != 1.0:
                self.net_dict["N_full"] = [int(n*self.scale) for n in self.net_dict["N_full"]]
                self.net_dict["conn_probs"] = [[c/self.scale for c in row] for row in self.net_dict["conn_probs"] ]
            if self.scale_n_only != 1.0:
                self.net_dict["N_full"] = [int(n*self.scale_n_only) for n in self.net_dict["N_full"]]
        # Simulation
        with open("model/sim_dict.json", "r") as jf:
            self.sim_dict = json.load(jf)
        # Stimulations
        with open("model/stim_dict.json", "r") as jf:
            self.stim_dict = json.load(jf)

    def set_weight_and_delay(self):
        """Set arrays of means and standard deviations of weights and delays."""
        n_pops = len(self.net_dict["populations"])
        # Determine PSPs according to net_dict
        psp_means = np.full((n_pops, n_pops), self.net_dict["PSP_E"][0])
        psp_relative_stds = np.full((n_pops, n_pops), self.net_dict["PSP_E"][1])
        # Determine delays according to net_dict
        delay_means = np.full((n_pops, n_pops), self.net_dict["delays_E"][0])
        delay_stds = np.full((n_pops, n_pops), self.net_dict["delays_E"][1])
        # Determine inhibitory PSPs according to specified g
        for i, pop_name in enumerate(self.net_dict["populations"]):
            if "Exc" not in pop_name:
                psp_means[:, i] *= self.net_dict["g"]
                delay_means[:, i] = self.net_dict["delays_I"][0]
                delay_stds[:, i] = self.net_dict["delays_I"][1]
        self.net_dict.update(
            {
                "psp_means": psp_means,
                "psp_relative_stds": psp_relative_stds,
                "delay_means": delay_means,
                "delay_stds": delay_stds,
            }
        )

    def get_pscs(self):
        """Calculate PSCs (actual weights used in the model) according to PSPs and cell-type-specific parameters."""
        self.psc_means = tools.get_weight_mtx(self.net_dict)
        self.psc_relative_stds = self.net_dict["psp_relative_stds"]
        # Add space for thalamocortical PSCs (to be calculated if thalamic input is provided)
        self.psc_means = np.hstack((self.psc_means, np.zeros((len(self.psc_means), 1))))
        self.psc_relative_stds = np.hstack(
            (self.psc_relative_stds, np.zeros((len(self.psc_relative_stds), 1)))
        )

    def w_scaling_by_key(self, key):
        """Scale weights specified by key."""
        if key in self.net_dict:
            w_mod_mtx = np.array(self.net_dict[key])
            if w_mod_mtx.shape == self.net_dict["psp_means"].shape:
                self.net_dict["psp_means"] *= self.net_dict[key]
                if nest.Rank() == 0:
                    print(f"Weight scaling: {key}")

    def setup_nest(self):
        """Setup NEST configurations."""
        nest.ResetKernel()
        master_seed = self.sim_dict["master_seed"]
        if nest.Rank() == 0:
            print(f"Master seed: {master_seed}")
        nest.local_num_threads = self.sim_dict["local_num_threads"]
        N_tp = nest.GetKernelStatus(["total_num_virtual_procs"])[0]
        self.pyrngs = [
            np.random.RandomState(s)
            for s in list(range(master_seed, master_seed + N_tp))
        ]
        kernel_dict = {
            "resolution": self.sim_dict["sim_resolution"],
            "rng_seed": master_seed,
            "overwrite_files": self.sim_dict["overwrite_files"],
            "print_time": self.sim_dict["print_time"],
        }
        nest.SetKernelStatus(kernel_dict)

    def create_populations(self):
        """Create cortical populations."""
        # Cell-type-specific parameters
        ctsp = self.net_dict["ctsp"]
        # Delete remaining GID file
        if os.path.isfile(
            os.path.join(self.sim_dict["data_path"], "population_GIDs.dat")
        ):
            os.remove(os.path.join(self.sim_dict["data_path"], "population_GIDs.dat"))
        # Set populations and save GIDs to GID file
        self.populations = []
        gid_file = open(
            os.path.join(self.sim_dict["data_path"], "population_GIDs.dat"), "w+"
        )
        for i, name in enumerate(self.net_dict["populations"]):
            population = nest.Create(
                self.net_dict["neuron_model"], int(self.net_dict["N_full"][i])
            )
            nest.SetStatus(
                population,
                {
                    "E_L": ctsp["E_L"][i],
                    "V_th": ctsp["V_th"][i],
                    "C_m": ctsp["C_m"][i],
                    "tau_m": ctsp["tau_m"][i],
                    "V_reset": ctsp["V_reset"][i],
                    "t_ref": self.net_dict["neuron_params"]["t_ref"],
                    "tau_syn_ex": self.net_dict["neuron_params"]["tau_syn_ex"],
                    "tau_syn_in": self.net_dict["neuron_params"]["tau_syn_in"],
                },
            )
            self.populations.append(population)
            gid_file.write(f"{population.tolist()[0]} {population.tolist()[-1]} \n")
        gid_file.close()
        # set initial membrane voltages
        for thread in np.arange(nest.GetKernelStatus("local_num_threads")):
            local_nodes = nest.GetNodes(
                {"model": self.net_dict["neuron_model"], "thread": thread},
                local_only=True,
            )[0]
            vp = nest.GetStatus(local_nodes)[0]["vp"]
            # vp is the same for all local nodes on the same thread
            nest.SetStatus(
                local_nodes,
                "V_m",
                self.pyrngs[vp].normal(
                    self.net_dict["neuron_params"]["V0_mean"],
                    self.net_dict["neuron_params"]["V0_sd"],
                    len(local_nodes),
                ),
            )

    def create_rec_devices(self):
        """Create recording devices."""
        self.spike_recorder = []
        for i, pop in enumerate(self.populations):
            if "spike_recorder" in self.net_dict["rec_dev"]:
                recdict = {
                    "record_to": "ascii",
                    "label": os.path.join(self.sim_dict["data_path"], "spike_recorder"),
                }
                self.spike_recorder.append(
                    nest.Create("spike_recorder", params=recdict)
                )
        if "weight_recorder" in self.net_dict["rec_dev"]:
            self.copysynapses = []
            wrdict = {
                "record_to": "ascii",
                "label": os.path.join(self.sim_dict["data_path"], "weight_recorder"),
                "start": 10000.0,
                "stop": 11000.0,
            }
            self.weight_recorder = nest.Create("weight_recorder", params=wrdict)
            if nest.Rank() == 0:
                print("weight_recorder created")

    def create_thalamus(self):
        """Create thalamic input."""
        self.record_thalamus = True
        if self.stim_dict["thalamic_input"]:
            if nest.Rank() == 0:
                print("Thalamic input created")
            self.thalamic_population = nest.Create(
                "parrot_neuron", self.stim_dict["n_thal"]
            )
            #
            #if self.record_thalamus:
                #self.net_dict["rec_dev"].append("thalamus_recorder")
                #recdict = {
                #    "record_to": "ascii",
                #    "label": os.path.join(self.sim_dict["data_path"], "thalamus_recorder"),
                #}
                #self.thalamus_recorder = nest.Create("spike_recorder", params=recdict)
                #nest.Connect(self.thalamic_population, self.thalamus_recorder)
            #
            if "thalamic_inhomogeneous" in self.stim_dict and "rate_times_excsom" in self.stim_dict["thalamic_inhomogeneous"]:
                self.net_dict["rec_dev"].append("thalamus_recorder")
                self.thalamic_population_excsom = nest.Create(
                    "parrot_neuron", self.stim_dict["n_thal"]
                )#
                recdict = {
                    "record_to": "ascii",
                    "label": os.path.join(self.sim_dict["data_path"], "thalamus_recorder"),
                }
                self.thalamus_recorder = nest.Create("spike_recorder", params=recdict)
                nest.Connect(self.thalamic_population_excsom, self.thalamus_recorder)
            for i, t in enumerate(self.stim_dict["times"]):
                # Create inhomogeneous generator
                if "thalamic_inhomogeneous" in self.stim_dict:
                    generator = nest.Create("inhomogeneous_poisson_generator")
                    rate_times = (
                        np.array(self.stim_dict["thalamic_inhomogeneous"]["rate_times"])
                        + t - 1
                    )
                    rate_shape = self.stim_dict["thalamic_inhomogeneous"]["rate_shape"]
                    nest.SetStatus(
                        generator,
                        {"rate_times": rate_times.tolist(), "rate_values": rate_shape},
                    )
                    #
                    if "rate_times_excsom" in self.stim_dict["thalamic_inhomogeneous"]:
                        generator_excsom = nest.Create("inhomogeneous_poisson_generator")
                        rate_times_excsom = (
                            np.array(self.stim_dict["thalamic_inhomogeneous"]["rate_times_excsom"])
                            + t - 1
                        )
                        rate_shape_excsom = self.stim_dict["thalamic_inhomogeneous"]["rate_shape_excsom"]
                        nest.SetStatus(
                            generator_excsom,
                            {"rate_times": rate_times_excsom.tolist(), "rate_values": rate_shape_excsom},
                        )#
                # Create homogeneous generator
                else:
                    duration = self.stim_dict["thalamic_homogeneous"]["duration"]
                    rate = self.stim_dict["thalamic_homogeneous"]["rate"]
                    generator = nest.Create(
                        "poisson_generator",
                        params={"start": t, "stop": t + duration, "rate": rate},
                    )
                # Connect generator
                nest.Connect(generator, self.thalamic_population)
                #
                if "thalamic_inhomogeneous" in self.stim_dict and "rate_times_excsom" in self.stim_dict["thalamic_inhomogeneous"]:
                    nest.Connect(generator_excsom, self.thalamic_population_excsom)#
        else:
            if nest.Rank() == 0:
                print("Thalamic input not provided")

    def create_background(self):
        """Create background input to each neuron."""
        if nest.Rank() == 0:
            print("Background input created")
        self.poisson = []
        for i, target_pop in enumerate(self.populations):
            poisson = nest.Create("poisson_generator")
            nest.SetStatus(poisson, {"rate": self.net_dict["K_ext"][i]})
            self.poisson.append(poisson)

    def create_ctype_stim(self):
        """Crate cell-type-specific stimulation."""
        ctype_stim_dict = self.stim_dict["ctype_stims"]
        if ctype_stim_dict["n_repeat"] > 0:
            if nest.Rank() == 0:
                print("Cell-type-specific stimulation created")
            self.ctype_stims = []
            duration = ctype_stim_dict["duration"]
            ctsp = self.net_dict["ctsp"]
            # Set different levels (strengths) of stimulation
            for i, level in enumerate(ctype_stim_dict["levels"]):
                if nest.Rank() == 0:
                    print(
                        f"cell-type-specific stimulation: {level:.0f} spikes/s, {ctype_stim_dict['starts'][str(level)]}"
                    )
                if level == 0:
                    continue
                for j, start in enumerate(ctype_stim_dict["starts"][str(level)]):
                    params = {"start": start, "stop": start + duration, "rate": level}
                    gen = nest.Create("poisson_generator", params=params)
                    self.ctype_stims.append(gen)
                    for k in ctype_stim_dict["targets"]:
                        w = tools.calc_psc(
                            self.net_dict["PSP_ext"],
                            ctsp["C_m"][k],
                            ctsp["tau_m"][k],
                            self.net_dict["neuron_params"]["tau_syn_ex"],
                        )
                        nest.Connect(gen, self.populations[k], syn_spec={"weight": w})

    def assign_stp(self, syn_dict, stp_dict, source, target, tau_syn, tau_rec_0=1e-100):
        """Assign projection-specific STPs."""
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

    def connect_cortex(self, skip_exc=False):
        "Create intracortical connections."
        if nest.Rank() == 0:
            print("Intracortical connections created")
        # Calculate PSCs according to PSPs and cell-type-specific parameters
        self.get_pscs()
        # Get synaptic time constants (same across populations)
        tau_syn_ex = self.net_dict["neuron_params"]["tau_syn_ex"]
        tau_syn_in = self.net_dict["neuron_params"]["tau_syn_in"]
        # Get cell-type-specific STP parameters
        stp_dict = self.net_dict["stp_dict"]
        for i, target_pop in enumerate(self.populations):
            for j, source_pop in enumerate(self.populations):
                # Get projection-specific parameters
                p = np.array(self.net_dict["conn_probs"])[i, j]
                source_name = self.net_dict["populations"][j]
                target_name = self.net_dict["populations"][i]
                if p <= 0.0 or (skip_exc and "Exc" in source_name):
                    continue
                w_mu = self.psc_means[i][j]
                w_sigma = abs(w_mu * self.psc_relative_stds[i][j])
                d_mu = self.net_dict["delay_means"][i][j]
                d_sigma = self.net_dict["delay_stds"][i][j]
                tau_syn = tau_syn_ex if "Exc" in source_name else tau_syn_in
                # Get weight and delay in lognormal
                w_mu_ln, w_sigma_ln = tools.get_lognormal(abs(w_mu), w_sigma)
                d_mu_ln, d_sigma_ln = tools.get_lognormal(d_mu, d_sigma)
                # Fill in connectivity and synaptic parameters
                conn_dict = {
                    "rule": "pairwise_bernoulli",
                    "p": p,
                    "allow_autapses": True,
                }
                syn_dict = {
                    "synapse_model": "static_synapse",
                    "weight": np.sign(w_mu)
                    * nest.random.lognormal(mean=w_mu_ln, std=w_sigma_ln),
                    "delay": nest.math.redraw(
                        nest.random.lognormal(mean=d_mu_ln, std=d_sigma_ln),
                        min=nest.resolution,
                        max=np.inf,
                    ),
                }
                # Assign STP if specified
                if stp_dict != {}:
                    self.assign_stp(
                        syn_dict, stp_dict, source_name, target_name, tau_syn
                    )
                if syn_dict["synapse_model"] == "tsodyks_synapse":
                    if "weight_recorder" in self.net_dict["rec_dev"]:
                        self.add_wr_copysynapse(
                            "tsodyks_synapse",
                            "tsodyks_synapse_wr",
                            self.weight_recorder,
                        )
                        syn_dict["synapse_model"] = "tsodyks_synapse_wr"
                # Connect
                nest.Connect(source_pop, target_pop, conn_dict, syn_dict)

    def add_wr_copysynapse(self, synapse, copysynapse, wr):
        if copysynapse not in self.copysynapses:
            print("copysynapse {} added!".format(copysynapse))
            nest.CopyModel(synapse, copysynapse, {"weight_recorder": wr})
            self.copysynapses.append(copysynapse)

    def connect_background(self):
        """Connect background input to the network."""
        # Get cell-type-specific parameters
        ctsp = self.net_dict["ctsp"]
        self.net_dict["PSC_ext"] = []
        if nest.Rank() == 0:
            print("Background input connected")
        for i, target_pop in enumerate(self.populations):
            # Get population specific weight
            w = tools.calc_psc(
                self.net_dict["PSP_ext"],
                ctsp["C_m"][i],
                ctsp["tau_m"][i],
                self.net_dict["neuron_params"]["tau_syn_ex"],  # excitatory only
            )
            self.net_dict["PSC_ext"].append(w)
            syn_dict = {
                "synapse_model": "static_synapse",
                "weight": w,
                "delay": nest.resolution,
            }
            # Connect poisson->parrot
            parrots = nest.Create("parrot_neuron", self.net_dict["N_full"][i])
            nest.Connect(self.poisson[i], parrots, {"rule": "all_to_all"})
            # Connect parrot->population
            nest.Connect(parrots, target_pop, {"rule": "one_to_one"}, syn_dict)

    def connect_thalamus(self):
        """Connect the thalamus population to the network."""
        if not self.stim_dict["thalamic_input"]:
            return
        # Get cell-type-specific and connectivity parameters
        ctsp = self.net_dict["ctsp"]
        probs = self.stim_dict["conn_probs_th"]
        tau_syn = self.net_dict["neuron_params"]["tau_syn_ex"]  # excitatory only
        ratio_sd_mean = (
            0.13 / 0.49
        )  # ratio of SD/mean of thalamocortical PSP, from Bruno & Sakmann (2006)
        if nest.Rank() == 0:
            print("Thalamic input connected")
        for i, target_pop in enumerate(self.populations):
            if i >= len(probs) or probs[i] == 0.0:
                continue
            # Fill in connectivity parameters
            conn_dict = {"rule": "pairwise_bernoulli", "p": probs[i]}
            # Fill in synaptic parameters
            syn_dict_th = {}
            # Get projection-specific parameters
            C_m, tau_m = ctsp["C_m"][i], ctsp["tau_m"][i]
            w_mu = tools.calc_psc(self.stim_dict["PSP_th"][i], C_m, tau_m, tau_syn)
            w_sigma = w_mu * ratio_sd_mean
            self.psc_means[i, -1] = w_mu  # (for plotting only)
            d_mu = self.stim_dict["delay_th"][i]
            d_sigma = self.stim_dict["delay_th_sd"][i]
            # Get STP
            if self.net_dict["stp_dict"] != {}:
                target_name = self.net_dict["populations"][i]
                self.assign_stp(
                    syn_dict_th,
                    self.net_dict["stp_dict"],
                    "Eth",
                    target_name,
                    self.net_dict["neuron_params"]["tau_syn_ex"],
                )
                # Compensate the weight for U (STP parameter for release probability)
                w_mu /= syn_dict_th["U"]
                w_sigma /= syn_dict_th["U"]
            # Get weight and delay in lognormal
            w_mu_ln, w_sigma_ln = tools.get_lognormal(abs(w_mu), w_sigma)
            d_mu_ln, d_sigma_ln = tools.get_lognormal(d_mu, d_sigma)
            # Fill synaptic parameters accordingly
            syn_dict_th.update(
                {
                    "weight": nest.random.lognormal(mean=w_mu_ln, std=w_sigma_ln),
                    "delay": nest.math.redraw(
                        nest.random.lognormal(mean=d_mu_ln, std=d_sigma_ln),
                        min=nest.resolution,
                        max=np.inf,
                    ),
                }
            )
            #
            if "thalamic_inhomogeneous" in self.stim_dict and \
                "rate_times_excsom" in self.stim_dict["thalamic_inhomogeneous"] and \
                i in [0, 4, 7, 10]:
                    print(f"Population {i} connecting to adjusted thalamic input.")
                    nest.Connect(self.thalamic_population_excsom, target_pop, conn_dict, syn_dict_th)
                    continue
            # Connect
            nest.Connect(self.thalamic_population, target_pop, conn_dict, syn_dict_th)

    def connect_rec_devices(self):
        """Connect recording devices to the network."""
        if nest.Rank() == 0:
            print("spike_recorder connected")
        for i, target_pop in enumerate(self.populations):
            if "spike_recorder" in self.net_dict["rec_dev"]:
                nest.Connect(target_pop, self.spike_recorder[i])

    def simulate(self, t_sim=None):
        """Simulates the network."""
        if isinstance(t_sim, float):
            nest.Simulate(t_sim)
        else:
            nest.Simulate(self.sim_dict["t_sim"])
