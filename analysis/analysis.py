import os
import copy
import time
import pickle

import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

from .ai import AI
from .thalamus import Thalamus
from .ctypestim import CtypeStim
import plots


class Analysis:
    """The class for all analyses of the model."""

    def __init__(
        self,
        network,
        run_sim=True,
        load=True,
        suffix="",
        args=None, # obsolete?
        pop_fn="populations.csv",
        lyr_fn="layers.csv",
        save_data=False,
        multiple_seed=False,
        save_frs=False,
    ):
        self.network = network
        self.net_dict = network.net_dict
        self.sim_dict = network.sim_dict
        self.stim_dict = network.stim_dict
        self.save_data = save_data
        self.multiple_seed = multiple_seed
        self.save_frs = save_frs
        self.weight_grid = None
        if len(self.net_dict["stp_dict"]) > 0:
            self.has_stp = True
        else:
            self.has_stp = False
        self.setup(run_sim, suffix, args, pop_fn, lyr_fn)
        if load:
            self.load()

    def run(self, window):
        """Run analyses for the model."""
        (start, stop) = window
        if self.save_data:
            self.wrap_raster((start, start + 200.0))
        self.calc_frs(start, stop)
        self.calc_pop(plot=self.save_data)
        self.calc_estimate_inputs()
        self.ai.calc_ai(start, stop, plot=self.save_data)
        if self.stim_dict["thalamic_input"] == True:
            self.th.calc_th(self.stim_dict["times"], plot=self.save_data)
            self.wrap_raster((stop + 400, stop + 600.0))
        if self.stim_dict["ctype_stims"]["n_repeat"] > 0:
            self.ctype_stim.calc_ctype_stim(self.stim_dict["ctype_stims"])
        self.handle_grids()
        self.calc_stp_steady_weight()
        self.save_results()
        if self.save_data:
            self.make_heatmaps()

    def make_cmap(self):
        N = 256
        vals = np.ones((N, 4))
        vals[:, 0] = np.linspace(1, 128/256, N)
        vals[:, 1] = np.linspace(1, 128/256, N)
        vals[:, 2] = np.linspace(1, 128/256, N)
        newcmp = ListedColormap(vals)
        return newcmp

    def handle_grids(self):
        # Connection probability
        self.prob_grid = np.concatenate(
            (
                self.net_dict["conn_probs"],
                np.array([self.stim_dict["conn_probs_th"]]).T,
            ),
            axis=1,
        )
        # PSC
        self.weight_grid = copy.deepcopy(self.network.psc_means)
        self.weight_grid[self.prob_grid == 0.0] = 0.0
        # STP weight scaling
        if "w_mod_stp" in self.net_dict:
            w_mod_stp = self.net_dict["w_mod_stp"]
            w_mod_stp = np.concatenate(
                (
                    np.array(w_mod_stp),
                    # Thalamic input; only compensating for U
                    np.array([[2.5, 1.43, 1.0, 1.0, 2.5, 1.43, 20.0, 2.5, 1.43, 1.0, 2.5, 1.43, 1.0]]).T,
                ),
                axis=1,
            )
            w_mod_stp[w_mod_stp==1] = 0
            self.w_mod_stp = w_mod_stp
            df_stpwmod = pd.DataFrame(data=w_mod_stp, columns=self.net_dict["populations"] + ["Eth"])
            df_stpwmod["populations"] = self.net_dict["populations"]
            self.rdict["results_stpwmod"] = df_stpwmod

    def make_heatmaps(self):
        """Make heatmaps for connection probability, PSC, and STP weight modification."""
        subtypes = self.populations["subtype"].values.tolist()
        # Connection probability
        formatter = lambda x, pos: f"{100*x:.1f}"
        cmap = self.make_cmap()
        plots.plotgrid(
            self.prob_grid,
            subtypes + [r"$\mathrm{Exc_{th}}$"],
            subtypes[::-1],
            "Connection probability (%)",
            bounds=(5e-4, 1),  # Just for better visualizing
            anno_round=-1,
            anno_size=3,
            figsize=(3.3, 2.8),
            pname="conn_probs",
            cmap=cmap,
            spath=self.path,
            cbar_fmt=formatter,
            dpi=800,
            logscale=True,
            alpha=None,
            flags="biology/biology_conn-flags.csv",
        )
        # PSC
        if not self.has_stp:
            plots.plotgrid(
                self.weight_grid,
                subtypes + [r"$\mathrm{Exc_{th}}$"],
                subtypes[::-1],
                "PSC (pA)",
                bounds=(-400, 400),
                anno_round=1,
                anno_size=2.5,
                pname="psc_static",
                spath=self.path,
                cmap_light_factor=0.35,
            )
        # STP weight scaling
        if "w_mod_stp" in self.net_dict:
            plots.plotgrid(
                self.w_mod_stp,
                subtypes + [r"$\mathrm{Exc_{th}}$"],
                subtypes[::-1],
                None,  # scaling factor has no unit
                bounds=(0.5, 100.0),
                anno_exclude=0.0,
                anno_round=2,
                anno_size=4,
                figsize=(3.4, 3.4),
                cmap="Greens",
                pname="w_mod_stp",
                spath=self.path,
                logscale=True,
                plot_pad=0.3,
            )

    def load(self):
        """Load data from recording files."""
        # Read files and load data
        self.read_name()
        self.load_data()
        # Initialize different analysis objects
        self.ai = AI(self)
        self.th = Thalamus(self)
        self.ctype_stim = CtypeStim(self)

    def setup(self, run_sim, suffix, args, pop_fn, lyr_fn):
        """Set up the class instance."""
        # Data path
        self.path = self.sim_dict["data_path"]
        # Devices
        self.device_filenames = {}
        # Data
        self.df = {}
        # Parameters
        self.populations = pd.read_csv(pop_fn)
        self.layers = pd.read_csv(lyr_fn)
        # Parameter dict
        self.pdict = {
            # basic
            "run_sim": run_sim,
            "gids": None,
            # AI state criteria
            "AI_cri": {
                "spike count corr.": {"awake\nmin.": 0.0001, "awake\nmax.": 0.008},
                "CV(ISI)": {
                    "anesth.\nUp state": 0.76,
                    "awake\nmin": 0.95,
                    "awake\nmax": 1.2,
                },
            },
            # colors for plots
            "colors": self.populations["colors"].values.tolist(),
            # default figure size
            "figsize": (10, 8),
            # for error bar plotting
            "err_kw": dict(capsize=6, capthick=2, elinewidth=2, ecolor="gray"),
            # suffic for plot filenames, args for scan analysis
            "suffix": "",
            "args": [],
        }
        # Results dict
        self.rdict = {
            # New format
            "results_pop": copy.deepcopy(self.populations),
            "results_lyr": copy.deepcopy(self.layers),
            "results_frs": {},
            "results_stpwmod": {},
            "results_stprsw": {},
            "results_stpflags": {},
        }
        # Suffix for plot filenames
        if isinstance(suffix, str):
            self.pdict["suffix"] = suffix
        # Args for scan analysis
        if isinstance(args, list):
            self.pdict["args"] = args

    def calc_frs(self, begin, end):
        """Calculate individual neuron firing rates."""
        data_all = self.get_data(begin, end)
        n_total = np.max(self.pdict["gids"])
        df = pd.DataFrame()
        for i, (head_id, tail_id) in enumerate(self.pdict["gids"]):
            data = data_all[i]
            counts = np.bincount(data[:, 0].astype(int), minlength=tail_id + 1)[
                head_id : tail_id + 1
            ]
            frs = counts * 1000.0 / (end - begin)  # S/ms = 1000.
            df_i = dict(
                id=list(range(head_id, tail_id + 1)),
                pop_idx=[self.populations["pop_idx"][i]] * len(frs),
                layer=[self.populations["layer"][i]] * len(frs),
                subtype=[self.populations["subtype"][i]] * len(frs),
                fr=frs.tolist(),
                fr_cri_mu=[self.populations["fr_cri_mu"][i]] * len(frs),
                fr_cri_se=[self.populations["fr_cri_se"][i]] * len(frs),
            )
            df = pd.concat((df, pd.DataFrame(df_i)), ignore_index=True)
        self.rdict["results_frs"] = df

    def calc_pop(self, plot=False):
        """Calculate population firing rates."""
        df_frs = self.rdict["results_frs"]
        df_pop = self.rdict["results_pop"]
        if len(df_frs) == 0:
            print("no firing rate data in self.rdict!")
            return
        pop_fr = []
        for i, (head_id, tail_id) in enumerate(self.pdict["gids"]):
            df_i = df_frs[df_frs["pop_idx"] == i]
            fr_std = df_i["fr"].std()
            fr_25 = df_i["fr"].quantile(0.25)
            fr_median = df_i["fr"].median()
            fr_75 = df_i["fr"].quantile(0.75)
            pop_fr.append(
                [df_i["fr"].mean(), fr_std, fr_std / np.sqrt(len(df_i)), fr_25, fr_median, fr_75, len(df_i)]
            )
        df_pop_ = pd.DataFrame(
            data=np.array(pop_fr),
            columns=["fr_data_mu", "fr_data_sig", "fr_data_se", "fr_data_25", "fr_data_median", "fr_data_75", "fr_data_n"],
        )
        df_pop = pd.concat((df_pop, df_pop_), axis=1)
        self.rdict["results_pop"] = df_pop
        if plot:
            df_tmp = self.rdict["results_pop"]
            suffix = "_stp" if self.has_stp else "_static"
            plots.plotfr(
                df_tmp, df_tmp["colors"], spath=self.path, suffix=suffix
            )
            plots.plot_fr_median(
                df_tmp, df_tmp["colors"], spath=self.path, suffix=suffix
            )

    def calc_estimate_inputs(self):
        # Recurrent input
        pop_frs = self.rdict["results_pop"]["fr_data_mu"].values
        conn_probs = np.array(self.net_dict["conn_probs"])
        N_full = self.net_dict["N_full"]
        # PSP
        psp_means = self.net_dict["psp_means"]
        mv_per_s_exc = np.zeros(len(N_full))
        mv_per_s_inh = np.zeros(len(N_full))
        mv_per_s_bg = np.zeros(len(N_full))
        exc_pops = [0, 4, 7, 10]
        inh_pops = list(set(range(len(N_full))) - set(exc_pops))
        for j in range(len(N_full)):  # postsynaptic
            mv_per_s_bg[j] = self.net_dict["K_ext"][j]*self.net_dict["PSP_ext"]
            for i in exc_pops:  # presynaptic
                 mv_per_s_exc[j] += N_full[i]*conn_probs[j, i]*psp_means[j, i]*pop_frs[i]
            for i in inh_pops:  # presynaptic
                 mv_per_s_inh[j] += N_full[i]*conn_probs[j, i]*psp_means[j, i]*pop_frs[i]
        self.rdict["results_pop"]["mv_per_s_exc"] = mv_per_s_exc.tolist()
        self.rdict["results_pop"]["mv_per_s_inh"] = mv_per_s_inh.tolist()
        self.rdict["results_pop"]["mv_per_s_bg"] = mv_per_s_bg.tolist()
        if self.has_stp:
            return
        # PSC
        psc_means = self.network.psc_means
        pC_per_s_exc = np.zeros(len(N_full))
        pC_per_s_inh = np.zeros(len(N_full))
        pC_per_s_bg = np.zeros(len(N_full))
        ms_per_s = 1000
        tau_syn_exc_in_s = self.net_dict["neuron_params"]["tau_syn_ex"]/ms_per_s
        tau_syn_inh_in_s = self.net_dict["neuron_params"]["tau_syn_in"]/ms_per_s
        for j in range(len(N_full)):  # postsynaptic
            pC_per_s_bg[j] = self.net_dict["K_ext"][j]*self.net_dict["PSC_ext"][j]*tau_syn_exc_in_s
            for i in exc_pops:  # presynaptic
                 pC_per_s_exc[j] += N_full[i]*conn_probs[j, i]*psc_means[j, i]*tau_syn_exc_in_s*pop_frs[i]
            for i in inh_pops:  # presynaptic
                 pC_per_s_inh[j] += N_full[i]*conn_probs[j, i]*psc_means[j, i]*tau_syn_inh_in_s*pop_frs[i]
        self.rdict["results_pop"]["pC_per_s_exc"] = pC_per_s_exc.tolist()
        self.rdict["results_pop"]["pC_per_s_inh"] = pC_per_s_inh.tolist()
        self.rdict["results_pop"]["pC_per_s_bg"] = pC_per_s_bg.tolist()


    def wrap_raster(self, bounds):
        """Wrap function for raster plot."""
        suffix = "_" + str(int(bounds[0])) + "," + str(int(bounds[1]))
        if self.has_stp:
            suffix += "_stp"
        else:
            suffix += "_static"
        plots.plotraster(
            self.get_data(bounds[0], bounds[1]),
            self.pdict["gids"],
            self.rdict["results_lyr"].layer.values,
            self.pdict["colors"],
            suffix=suffix,
            spath=self.sim_dict["data_path"],
            pad=0.2
        )

    def save_results(self):
        """Save results to .csv files."""
        # Loop by keys
        for key in self.rdict.keys():
            # Only save "results_..."
            if "results" not in key:
                continue
            # Skip individual firing rates
            if not self.save_frs and key == "results_frs":
                continue
            # Change to DataFrame
            if not isinstance(self.rdict[key], pd.DataFrame):
                try:
                    self.rdict[key] = pd.DataFrame(self.rdict[key])
                except:
                    print("self.rdict[{}] error!".format(key))
                    continue
            # Assign scan parameters, if any
            if isinstance(self.pdict["args"], list):
                for i, arg in enumerate(self.pdict["args"]):
                    self.rdict[key]["var{}".format(i)] = arg
            # Save
            if self.multiple_seed:
                self.rdict[key]["seed"] = self.sim_dict['master_seed']
                self.rdict[key].to_csv(os.path.join(self.path, f"{key}_{self.sim_dict['master_seed']}.csv"), index=False)
            else:
                self.rdict[key].to_csv(os.path.join(self.path, key + ".csv"), index=False)

    def get_data(self, begin=0.0, end=None, dev_type="spike_recorder"):
        """Get recording data by given time window."""
        if dev_type not in self.df:
            return []
        data_all, df = [], self.df[dev_type]
        columns = df.columns.tolist()
        end = end if isinstance(end, float) else self.sim_dict["t_sim"]
        df = df[(df.time >= begin) & (df.time < end)]
        # get data by population
        for i in range(len(self.rdict["results_pop"])):
            data = df[df.population == i].values[:, :-2]
            # sort by time
            if "time" in columns:
                data = data[np.argsort(data[:, columns.index("time")])]
            data_all.append(data)
        return data_all

    def read_name(self):
        """Get names of recording files of each device type."""
        for file in os.listdir(self.path):
            for i, name in enumerate(self.net_dict["rec_dev"]):
                if name not in self.device_filenames:
                    self.device_filenames[name] = []
                if file.startswith(name):
                    device = file.split("-")[0] + "-" + file.split("-")[1]
                    if device not in self.device_filenames[name]:
                        self.device_filenames[name].append(device)
        for key, value in self.device_filenames.items():
            self.device_filenames[key] = sorted(self.device_filenames[key])

        # Import GIDs
        gidfile = open(os.path.join(self.path, "population_GIDs.dat"), "r")
        self.pdict["gids"] = np.loadtxt(gidfile).astype(int)

    def get_threadfns(self, device_type, device):
        """Get thread-specific file names."""
        all_fns = os.listdir(self.path)
        thread_fns = [
            all_fns[x]
            for x in list(range(len(all_fns)))
            if all_fns[x].startswith(device_type)
            and (all_fns[x].split("-")[0] + "-" + all_fns[x].split("-")[1]) == device
        ]
        return thread_fns

    def load_data(self):
        """Load data from recording devices."""
        t0 = time.time()
        # population: 0~12
        df_columns = {
            "spike_recorder": ["id", "time", "population", "layer_idx"],
            "weight_recorder": [
                "sender",
                "time_ms",
                "weights",
                "targets",
                "receptors",
                "ports",
                "population",
                "layer_idx",
            ],
            "thalamus_recorder": ["id", "time", "population", "layer_idx"],
        }
        # Loop device type
        for i, dev_type in enumerate(self.net_dict["rec_dev"]):
            # Load from pickle file, if already there
            pkl = os.path.join(self.path, "load-{}.pkl".format(dev_type))
            if self.pdict["run_sim"] is False and os.path.isfile(pkl):
                self.df[dev_type] = pd.read_pickle(pkl, compression="gzip")
                continue
            # Skip if no recording file
            if (
                dev_type not in self.device_filenames
                or len(self.device_filenames[dev_type]) == 0
                or len(self.pdict["gids"]) == 0
            ):
                print("load_data(): {} devices or gids not found".format(i))
                continue
            if dev_type not in self.df:
                self.df[dev_type] = pd.DataFrame(columns=df_columns[dev_type])
            # Loop device/population
            for j, device in enumerate(self.device_filenames[dev_type]):
                data, thread_fns = [], self.get_threadfns(dev_type, device)
                for k, fn in enumerate(thread_fns):
                    data_thread, abs_fn = [], os.path.join(self.path, fn)
                    if os.path.isfile(abs_fn) and os.stat(abs_fn).st_size > 0:
                        data_thread = np.loadtxt(abs_fn, skiprows=3)
                    if isinstance(data_thread, np.ndarray) and len(data_thread) > 0:
                        if data_thread.ndim == 1:
                            data.append(np.array([data_thread]))
                        elif data_thread.ndim == 2:
                            data.append(data_thread)
                        else:
                            print("bug: data_thread.ndim != 1 or 2")
                if len(data) > 0:
                    data = np.concatenate(data)
                if isinstance(data, np.ndarray) and data.ndim == 2:
                    lyr = self.rdict["results_pop"].layer_idx.values[j]
                    data = np.concatenate(
                        (
                            data,
                            np.full((len(data), 1), j),
                            np.full((len(data), 1), lyr),
                        ),
                        axis=1,
                    )
                    df = pd.DataFrame(data=data, columns=df_columns[dev_type])
                    if len(self.df[dev_type]) == 0:
                        self.df[dev_type] = copy.deepcopy(df)
                    else:
                        self.df[dev_type] = pd.concat(
                            [self.df[dev_type], df], axis=0, ignore_index=True
                        )
            if self.save_data:
                self.df[dev_type].to_pickle(pkl, compression="gzip")
        print("load_data() running time = {:.3f} s".format(time.time() - t0))

    def calc_stp_steady_weight(self):
        """Calculate and plot STP steady state weights."""
        if len(self.net_dict["stp_dict"]) == 0 or "weight_recorder" not in self.df:
            print("No STP steady weights to report.")
            return
        # get data from self.df
        df = self.df["weight_recorder"]
        df["spop"] = 0
        df["tpop"] = 0
        for i, gids in enumerate(self.pdict["gids"]):
            df["spop"][(df["sender"] >= gids[0]) & (df["sender"] <= gids[1])] = i
            df["tpop"][(df["targets"] >= gids[0]) & (df["targets"] <= gids[1])] = i
        # calculate and save the means of weights
        df_means = df.groupby(["spop", "tpop"]).mean().reset_index()
        df_means.to_csv(
            os.path.join(self.sim_dict["data_path"], "stp_steady_weight.csv"),
            index=False,
        )
        # STP resting-state synaptic weights
        subtypes = self.populations["subtype"].values.tolist()
        arr = np.full((len(subtypes), len(subtypes)), 0.0)
        for i, (s, t) in enumerate(zip(df_means["spop"], df_means["tpop"])):
            arr[t, s] = df_means["weights"][i]
        # fill in static weights, for projections without STP
        if isinstance(self.weight_grid, np.ndarray):
            weight_grid = copy.deepcopy(self.weight_grid[:arr.shape[0], :arr.shape[1]])
        else:
            weight_grid = self.network.psc_means
        if isinstance(self.net_dict["w_mod_stp"], np.ndarray):
            w_mod_stp = copy.deepcopy(self.net_dict["w_mod_stp"][:arr.shape[0], :arr.shape[1]])
        else:
            w_mod_stp = np.ones(arr.shape)
        mask = (arr==0)&(weight_grid!=0)&(w_mod_stp==1)
        arr[mask] = weight_grid[mask]
        # record for parameter scan case
        df_arr = pd.DataFrame(data=arr, columns=self.net_dict["populations"])
        df_arr["populations"] = self.net_dict["populations"]
        self.rdict["results_stprsw"] = df_arr
        # make flags for *
        flags = np.zeros(arr.shape)
        flags[mask] = 1
        df_flags = pd.DataFrame(data=flags, columns=self.net_dict["populations"])
        df_flags["populations"] = self.net_dict["populations"]
        self.rdict["results_stpflags"] = df_flags
        # plot
        plots.plotgrid(
            arr,
            subtypes,
            subtypes[::-1],
            "PSC (pA)",
            bounds=(-750, 750),
            anno_round=1,
            anno_size=2.5,
            pname="psc_stp",
            spath=self.sim_dict["data_path"],
            flags=flags,
        )
