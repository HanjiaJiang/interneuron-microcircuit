import os
import sys
import copy

import numpy as np
import pandas as pd
import scipy

import plots
from lib import wrap_ctypestim

class Scan:
    """The class for collecting and analyzing data from simulation workflows."""

    def __init__(self, inputs=None, svar_names=["stp", "thalamus", "ctype_stim", "seed"], on_pc=False):
        self.svar_names = svar_names
        self.results = {}
        self.populations = pd.read_csv("populations.csv")
        self.rdir = "result"
        self.on_pc = on_pc if os.cpu_count() > 10 else True
        self.stp = 0
        self.load_scan_dirs(inputs)
        self.load_timer()

    def load_scan_dirs(self, inputs):
        """Load names of scanned directories."""
        assert isinstance(inputs, list), "inputs is not a list!"
        # Save all scan directories
        self.scan_dirs = []
        for input in inputs:
            self.scan_dirs.append(input.replace(".out", ""))
        # Figure out if STP is used
        if os.path.isfile("use_stp.out"):
            self.stp = 1
        # Copy a simulation for reference
        if not self.on_pc:
            os.system(f"cp -pr {self.scan_dirs[0]} result")
        # Copy a raster plot
        os.system(f"cp {self.rdir}/{os.path.basename(self.scan_dirs[0])}/plotraster* {self.rdir}")

    def load_timer(self):
        """Load timer data and print statistics."""
        if self.on_pc:
            return
        columns = pd.read_csv(os.path.join(self.scan_dirs[0], "timers.csv")).columns
        self.timers = None
        for scan_dir in self.scan_dirs:
            # Read to DataFrame object
            read = pd.read_csv(os.path.join(scan_dir, "timers.csv"))
            # Concatenate
            if self.timers is None:
                self.timers = copy.deepcopy(read)
            else:
                self.timers = pd.concat([self.timers, read], ignore_index=True)
        print("Timer means:")
        print(self.timers.mean())
        print("Timer SDs:")
        print(self.timers.std())

    def load(self, out_paths, fn):
        """Load result data from scanned directories."""
        # File name
        key = fn.split(".")[0].split("_")[1]
        # Load all-data file if exists
        if os.path.isfile(fn):
            self.results[key] = pd.read_csv(fn)
            print(f"Read directly from all-data file {fn}.")
            return
        # Load by files
        self.results[key] = None
        for out_path in out_paths:
            # Get paths of different result files
            result_path, read = os.path.join(out_path.replace(".out", ""), fn), None
            # Get values from basename of out_path
            basename = os.path.basename(out_path).replace(".out", "")
            if "," in basename:
                svar_values = basename.split(",")
            elif "_" in basename:
                svar_values = basename.split("_")
            else:
                print("load(): basename error!")
                return
            try:
                read = pd.read_csv(result_path)
            except:
                print(f"Failed reading {result_path}, dropping out.")
                self.results[key] = None
                break
            for name, value in zip(self.svar_names, svar_values[:len(self.svar_names)]):
                read[name] = float(value)
            # Concatenate
            if isinstance(self.results[key], pd.DataFrame):
                self.results[key] = pd.concat(
                    [self.results[key], read], ignore_index=True
                )
            else:
                self.results[key] = copy.deepcopy(read)
        # Save all to one .csv file
        if isinstance(self.results[key], pd.DataFrame):
            self.results[key].to_csv(fn, index=False)
        else:
            print("{} reading empty!".format(key))

    def wrap_stprsw(self):
        """Plot the resting-state synaptic weights for STP model version."""
        if "stprsw" not in self.results or "stpflags" not in self.results \
            or self.results["stprsw"] is None or self.results["stpflags"] is None:
            print("wrap_stprsw(): No data!")
            return
        df_rsw = self.results["stprsw"].copy()
        df_flags = self.results["stpflags"].copy()
        if len(df_rsw) == 0 or len(df_flags) == 0:
            print("wrap_stprsw(): No data!")
            return
        df_rsw[df_rsw==0] = np.nan
        df_rsw_mean = df_rsw.groupby(["populations"]).mean().reset_index()
        df_rsw_plot = keep_df_numbers(df_rsw_mean).drop(columns=self.svar_names)
        df_flags_mean = df_flags.groupby(["populations"]).mean().reset_index()
        df_flags_plot = keep_df_numbers(df_flags_mean).drop(columns=self.svar_names)
        # plot
        subtypes = self.populations["subtype"].values.tolist()
        plots.plotgrid(
            df_rsw_plot.values,
            subtypes,
            subtypes[::-1],
            "PSC (pA)",
            bounds=(-400, 400),
            anno_round=1,
            anno_size=2.5,
            pname="psc_stp",
            spath=self.rdir,
            flags=df_flags_plot.values,
            cmap_light_factor=0.35,
        )

    def wrap_stpwmod(self):
        if "stpwmod" not in self.results or self.results["stpwmod"] is None:
            print("wrap_stpwmod(): No data!")
            return
        df = self.results["stpwmod"].copy()
        df.to_csv(os.path.join(self.rdir, "wrap_stpwmod.csv"), index=False)
        df_mean = df.groupby(["populations"]).mean().reset_index()
        df_plot = keep_df_numbers(df_mean).drop(columns=self.svar_names)
        if "seed" in df_plot.columns:
            df_plot = df_plot.drop(columns=["seed"])
        # plot
        subtypes = self.populations["subtype"].values.tolist()
        formatter = lambda x, pos: f"{x:.1f}"
        plots.plotgrid(
            df_plot.values,
            subtypes + [r"$\mathrm{Exc_{th}}$"],
            subtypes[::-1],
            None,  # scaling factor has no unit
            bounds=(0.3, 30.0),
            anno_exclude=0.0,
            anno_round=2,
            anno_size=4,
            figsize=(3.4, 3.4),
            cmap="Greens",
            pname="w_mod_stp",
            spath=self.rdir,
            cbar_fmt=formatter,
            logscale=True,
            plot_pad=0.3,
            cmap_light_factor=0.35,
        )

    def get_mean_sd_sem(self, df_in, group_variables, data_variables):
        df_out = df_in.groupby(group_variables).mean().reset_index()
        for variable in data_variables:
            if variable not in df_in:
                continue
            df_out[variable + "_sd"] = df_in.groupby(group_variables).std().reset_index()[variable]
            df_out[variable + "_sem"] = df_in.groupby(group_variables).sem().reset_index()[variable]
        return df_out

    def wrap_contributions(self):
        if "pop" not in self.results or self.results["pop"] is None:
            print("wrap_contributions(): No data for pop!")
            return
        columns = self.svar_names
        if "seed" not in self.results["pop"] or "pC_per_s_exc" not in self.results["pop"]:
            return
        df = keep_df_numbers(self.results["pop"], columns + ["seed"])
        save_path = os.path.join(self.rdir, "wrap_contributions")
        os.system(f"mkdir -p {save_path}")
        df_seedavg_list = []
        variable_list = ["pC_per_s_exc", "pC_per_s_inh", "pC_per_s_bg"]
        for i, (levels, group) in enumerate(df.groupby(columns)):
            df_seedavg = self.get_mean_sd_sem(group, ["pop_idx"], variable_list)
            df_seedavg_list.append(df_seedavg)
            levels_str = "-".join(np.array(levels).astype(str).tolist())
            df_seedavg.to_csv(os.path.join(save_path, f"df_seedavg_{levels_str}.csv"), index=False)

            save_path = os.path.join(self.rdir, "wrap_contributions")
            os.system(f"mkdir -p {save_path}")
            plots.plot_contributions(
                df_seedavg, self.populations["colors"].values.tolist(),
                variable_list, error_keys=[x + "_sem" for x in variable_list],
                figure_size=(2, 1.5), save_path=save_path, suffix=levels_str)

    def wrap_fr_median(self):
        """Wrap function for firing rate median plot."""
        if "frs" not in self.results or self.results["frs"] is None:
            print("wrap_fr_median(): No data for frs!")
            return
        # keep only "number" columns + specified column(s)
        df_ = keep_df_numbers(self.results["frs"], ["layer", "subtype"])
        df = df_.groupby(["layer", "subtype"]).mean().reset_index()
        # data
        df["fr_data_sd"] = (df_.groupby(["layer", "subtype"]).std().reset_index()["fr"])
        df["fr_data_25"] = (df_.groupby(["layer", "subtype"]).quantile(0.25).reset_index()["fr"])
        df["fr_data_median"] = (df_.groupby(["layer", "subtype"]).quantile(0.5).reset_index()["fr"])
        df["fr_data_75"] = (df_.groupby(["layer", "subtype"]).quantile(0.75).reset_index()["fr"])
        df["fr_data_max"] = df_.groupby(["layer", "subtype"]).max().reset_index()["fr"]
        df["fr_data_min"] = df_.groupby(["layer", "subtype"]).min().reset_index()["fr"]
        # criteria
        df = pd.concat((df, self.populations[["fr_cri_25", "fr_cri_median", "fr_cri_75"]]), axis=1)
        # save
        df.to_csv(os.path.join(self.rdir, "wrap_fr_median.csv"), index=False)
        # plot
        suffix = "_static" if self.stp == 0 else "_stp"
        plots.plot_fr_median(
            df,
            self.populations["colors"].values,
            spath=self.rdir,
            suffix=suffix,
            ylims=(-5.0, 115.0)
        )

    def wrap_fr_mean(self):
        """Wrap function for firing rate mean plot."""
        if "frs" not in self.results or self.results["frs"] is None:
            print("wrap_fr_mean(): No data for frs!")
            return
        df_ = keep_df_numbers(self.results["frs"], ["layer", "subtype"])
        df = df_.groupby(["layer", "subtype"]).mean().reset_index()
        # data
        df["fr_data_se"] = (df_.groupby(["layer", "subtype"]).sem().reset_index()["fr"])
        df["fr_data_sd"] = (df_.groupby(["layer", "subtype"]).std().reset_index()["fr"])
        df.to_csv(os.path.join(self.rdir, "wrap_fr_mean.csv"), index=False)
        suffix_fr = "_static" if self.stp == 0 else "_stp"
        plots.plotfr(
            df,
            self.populations["colors"].values,
            dkey="fr",
            dekey="fr_data_se",
            ckey="fr_cri_mu",
            cekey="fr_cri_se",
            spath=self.rdir,
            suffix=suffix_fr,
        )

    def wrap_fr_by_group(self, groupby=[0, 1, 2, 3]):
        """Wrap function for firing rate mean plot."""
        if "pop" not in self.results or self.results["pop"] is None:
            print("wrap_fr_by_group(): No data for pop!")
            return
        df_ = keep_df_numbers(self.results["pop"], ["layer", "subtype"])
        # calculate by group
        groupby_names = [self.svar_names[i] for i in groupby]
        if "seed" in groupby_names:
            groupby_names.remove("seed")
        df_by_group = df_.groupby(groupby_names + ["layer", "subtype"]).mean().reset_index()
        df_by_group["fr_data_se"] = df_.groupby(groupby_names + ["layer", "subtype"]).sem().reset_index()["fr_data_mu"]
        # save individual group data and plots
        spath = os.path.join(self.rdir, 'wrap_fr_by_group')
        os.system(f"mkdir -p {spath}")
        df_by_group.to_csv(os.path.join(spath, "wrap_fr_by_group.csv"), index=False)
        for levels, group in df_by_group.groupby(groupby_names):
            plots.plotfr(
                group,
                self.populations["colors"].values,
                dkey="fr_data_mu",
                dekey="fr_data_se",
                ckey="fr_cri_mu",
                cekey="fr_cri_se",
                spath=spath,
                suffix=f"_{','.join([str(x) for x in levels])}",
            )

    def wrap_ai(self):
        """Wrap function for AI state calculation and plotting."""
        if "lyr" not in self.results:
            print("wrap_ai(): No data for lyr!")
            return
        # Data
        df_lyr = self.results["lyr"]
        df_ = keep_df_numbers(df_lyr, ["layer"])
        df_mean = df_.groupby(["layer"]).mean().reset_index()
        df_std = df_.groupby(["layer"]).std().reset_index()
        # Criteria
        corr_criteria = [
            (df_lyr["corr_cri_max"][0], "Awake\nmax"),
            (df_lyr["corr_cri_min"][0], "Awake\nmin"),
        ]
        cvisi_criteria = [
            (df_lyr["cv_cri_max"][0], "Awake\nmax"),
            (df_lyr["cv_cri_min"][0], "Awake\nmin"),
            (df_lyr["cv_cri_upstate"][0], "Anesth.\nUp state"),
        ]
        # Plot
        suffix_ai = "_static" if self.stp == 0 else "_stp"
        plots.plotai(
            df_mean["corr_data_mu"],
            df_std["corr_data_mu"],
            "corr",
            criteria=corr_criteria,
            spath=self.rdir,
            suffix=suffix_ai,
        )
        plots.plotai(
            df_mean["cv_data_mu"],
            df_std["cv_data_mu"],
            "cvisi",
            criteria=cvisi_criteria,
            spath=self.rdir,
            suffix=suffix_ai,
        )

    def get_ctypestim_data(self, key, col_lvl, col_fr):
        if key not in self.results or self.results[key] is None:
            return [], []
        df_in = self.results[key]
        df_stats = pd.DataFrame(data=dict(stimulated=[], observed=[], level=[], diff=[], p=[], p_greater=[], p_less=[]))
        data = {}
        for levels, group in df_in.groupby(["ctype_stim"]):
            # get group data (numbers only)
            df_tmp = keep_df_numbers(group, [])
            # X values: stimulation levels
            xs = group[col_lvl].iloc[0].values
            # Y values: average firing rates in response to stimulation
            ys = df_tmp.groupby(["pop_idx"]).mean().reset_index()[col_fr].values
            # Code for stimulation
            ctype_stim = levels[0]
            # Get target index from data (not necessarily equal to ctype_stim)
            target = int(group["ctypestim-target"].iloc[0])
            # Save data
            dict_target = {}
            dict_target["target"] = target
            dict_target["xs"] = xs
            dict_target["ys"] = ys
            dict_target["sem"] = df_tmp.groupby(["pop_idx"]).sem().reset_index()[col_fr].values
            # Do statistical tests
            sig_data = np.zeros(ys.shape)
            for a, (levels_b, group_b) in enumerate(df_tmp.groupby(["pop_idx"])):
                pop = levels_b[0]
                for i, col in enumerate(col_fr):
                    values = group_b[col].values
                    if i==0:
                        p, p_greater, p_less = 10.0, 10.0, 10.0
                    else:
                        t, p = scipy.stats.ttest_1samp(values, 1.0)
                        t, p_greater = scipy.stats.ttest_1samp(values, 1.0, alternative="greater")
                        t, p_less = scipy.stats.ttest_1samp(values, 1.0, alternative="less")
                    stimulated = self.populations["populations"][target]
                    observed = self.populations["populations"][pop]
                    dict_tmp = dict(stimulated=[stimulated], observed=[observed], level=[col_fr.index(col)], diff=[np.mean(values)-1.0], p=[p], p_greater=[p_greater], p_less=[p_less])
                    df_stats = pd.concat((df_stats, pd.DataFrame(data=dict_tmp)), axis=0)
                    sig_data[a, i] = p
            dict_target["p"] = sig_data
            data[str(int(ctype_stim))] = dict_target
        return data, df_stats

    def define_inset(self):
        inset_locs = [
            [(0.65, 0.2, 0.3, 0.2)], [(0.11, 0.69, 0.3, 0.2)], [0], [(0.15, 0.78, 0.3, 0.2)],
            [(0.3, 0.15, 0.3, 0.2)], [0], [(0.3, 0.15, 0.3, 0.2)]
            ]
        right_arrow = r"$\rightarrow$"
        up_arrow = r"$\uparrow$"
        down_arrow = r"$\downarrow$"
        rbg = "$r_\mathrm{bg}$"
        if self.stp == 0:
            inset_ctypes = [None, ["VIP"], None, ["Exc"], None, None, ["Exc"]]
            ter_l23_pv_string = f"{rbg}{down_arrow} (VIP)"
        else:
            inset_ctypes = [["Exc"], ["VIP"], None, ["Exc"], ["SOM"], None, ["Exc"]]
            ter_l23_pv_string = f"{rbg}{up_arrow} (SOM), Static PV{right_arrow}SOM"
        inset_legends = [
            [{"pri": "Original", "sec": f"Static\nExc{right_arrow}SOM", "ter": ""}],
            [{"pri": "Original", "sec": f"{rbg}{up_arrow} (SOM)", "ter": ter_l23_pv_string}],
            [{"pri": "Original", "sec": "", "ter": ""}],
            [{"pri": "Original", "sec": f"{rbg}{down_arrow} (SOM)", "ter": ""}],
            [{"pri": "Original", "sec": f" Static PV{right_arrow}SOM", "ter": ""}],
            [{"pri": "Original", "sec": "", "ter": ""}],
            [{"pri": "Original", "sec": f" 50% SOM{right_arrow}PV", "ter": ""}],
            ]
        return inset_locs, inset_ctypes, inset_legends

    def wrap_ctypestim(self):
        """Wrap function for the results and plots of cell-type-specific stimulation."""
        # define insets
        inset_locs, inset_ctypes, inset_legends = self.define_inset()
        # Load primary data (df)
        df_primary = self.results["pop"]
        if "ctype_stim" not in df_primary or df_primary["ctype_stim"].values[0] < 0:
            print("wrap_ctypestim(): No cell-type-specific stimulation data.")
            return
        # Headers for firing rate
        col_fr = list(filter(lambda k: "ctypestim_frs-norm_" in k, df_primary.columns))
        # Headers for stimulation level
        col_lvl = list(filter(lambda k: "ctypestim_levels_" in k, df_primary.columns))
        # Load primary data (plot)
        data_primary, df_stats_primary = self.get_ctypestim_data("pop", col_lvl, col_fr)
        # Load secondary data (plot)
        data_sec, df_stats_sec = self.get_ctypestim_data("pop-sec", col_lvl, col_fr)
        # Load tertiary data (plot)
        data_ter, df_stats_ter = self.get_ctypestim_data("pop-ter", col_lvl, col_fr)
        # Save statistical test results
        df_stats_primary.to_csv(os.path.join(self.rdir, f"ctypestim_stats.csv"), index=False, float_format="%.4f")
        df_level8 = df_stats_primary[df_stats_primary["level"]==8]
        df_level8.to_csv(os.path.join(self.rdir, f"ctypestim_stats_level8.csv"), index=False, float_format="%.4f")
        # Plot
        for i, (key, value) in enumerate(data_primary.items()):
            # The target (actually stimulated population) index
            target = value["target"]
            # Set additional elements in the plot
            # 1. inset cell types and positions for different cases
            inset_loc = inset_locs[target] if target < len(inset_locs) else 0
            inset_ctype = inset_ctypes[target] if target < len(inset_ctypes) else None
            inset_legend = inset_legends[target] if target < len(inset_legends) else None
            # Set populations of interest
            if target in [0, 1, 2, 3]:
                poi = [0, 1, 2, 3]
            else:
                poi = [4, 5, 6]
            # Get primary data
            xs = value["xs"]
            ys = value["ys"][poi]
            target_in = poi.index(target)
            err_data = value["sem"][poi]
            sig_data = value["p"][poi]
            # Get secondary data
            if key in data_sec and isinstance(inset_ctypes[i], list):
                ys_sec = data_sec[key]["ys"][poi]
                err_sec = data_sec[key]["sem"][poi]
                sig_sec = data_sec[key]["p"][poi]
            else:
                ys_sec = None
                err_sec = None
                sig_sec = None
            # Get tertiary data
            if key in data_ter and isinstance(inset_ctypes[i], list):
                ys_ter = data_ter[key]["ys"][poi]
                err_ter = data_ter[key]["sem"][poi]
                sig_ter = data_ter[key]["p"][poi]
            else:
                ys_ter = None
                err_ter = None
                sig_ter = None
            # Celltype tags and colors
            ctypes = self.populations["subtype"][poi].values.tolist()
            colors = self.populations["colors"][poi].values.tolist()
            # Tweak labeling
            layer_label = "L2/3" if target < 4 else "L4"
            stp_str = "_static" if self.stp == 0 else "_stp"
            pname = f"ctype_stim_{key}" + stp_str
            # Make plot
            plots.plotctypestim(
                xs, ys, target_in, ctypes, colors, err_data=err_data,
                pname=pname, llabel=layer_label, spath=self.rdir,
                inset_loc=inset_loc, inset_ctype=inset_ctype, inset_legend=inset_legend,
                ys_sec=ys_sec, err_sec=err_sec, ys_ter=ys_ter, err_ter=err_ter,
            )
            # Make plot with broken axis
            os.system(f"mkdir -p {os.path.join(self.rdir, 'broken_axis')}")
            plots.plotctypestim(
                xs, ys, target_in, ctypes, colors, err_data=err_data,
                pname=pname, llabel=layer_label, spath=os.path.join(self.rdir, "broken_axis"),
                inset_loc=inset_loc, inset_ctype=inset_ctype, inset_legend=inset_legend,
                ys_sec=ys_sec, err_sec=err_sec, ys_ter=ys_ter, err_ter=err_ter,
                broken_axis=True
            )
            # Make plot with significance
            os.system(f"mkdir -p {os.path.join(self.rdir, 'significance')}")
            plots.plotctypestim(
                xs, ys, target_in, ctypes, colors, err_data=err_data, sig_data=sig_data,
                pname=pname, llabel=layer_label, spath=os.path.join(self.rdir, "significance"),
                inset_loc=inset_loc, inset_ctype=inset_ctype, inset_legend=inset_legend,
                ys_sec=ys_sec, err_sec=err_sec, sig_sec=sig_sec, ys_ter=ys_ter,
                err_ter=err_ter, sig_ter=sig_ter,
                mark_significance=True
            )


    def wrap_psth(self, groupby=[0, 1, 2]):
        """Wrap function for the PSTH result of thalamic stimulation."""
        # Load data
        if "tha-psth" not in self.results or self.results["tha-psth"] is None:
            print("wrap_psth(): No data for tha-psth!")
            return
        df = self.results["tha-psth"]
        xs = sorted(list(set(df["time"])))
        cols = list(filter(lambda k: "L" in k, df.columns))
        cols_ctype = ["Exc", "PV", "SOM", "VIP"]
        colors = self.populations["colors"].values.tolist()
        lyrs = self.populations["layer_idx"].values.tolist()
        tfl = pd.read_csv("biology/biology_psth-layer.csv")
        tfg = pd.read_csv("biology/biology_psth-grand.csv")
        # Plot lumped
        df_lumped = keep_df_numbers(df, ["time"])
        df_lumped = df_lumped.groupby(["time"]).mean().reset_index()
        suffix = "_static" if self.stp == 0 else "_stp"
        plots.plotpsthlayer(xs, df_lumped[cols].values.T, cols, lyrs, colors, suffix=suffix, cri_df=tfl, spath=self.rdir)
        plots.plotpsthgrand(xs, df_lumped[cols_ctype].values.T, colors[:4], cols_ctype, suffix=suffix, cri_df=tfg, spath=self.rdir)
        # Plot with groupby
        groupby = [self.svar_names[x] for x in groupby]
        save_path_layer = os.path.join(self.rdir, "PSTH_layer")
        save_path_grand = os.path.join(self.rdir, "PSTH_grand")
        os.system(f"mkdir -p {save_path_layer}")
        os.system(f"mkdir -p {save_path_grand}")
        for levels, group in df.groupby(groupby):
            group_ = keep_df_numbers(group, ["time"])
            df_tmp = group_.groupby(["time"]).mean().reset_index()
            ys = df_tmp[cols].values.T
            suffix = "_static" if self.stp == 0 else "_stp"
            # Add levels to suffix
            suffix += "_"
            for level in levels:
                suffix += str(level) + '-'
            suffix = suffix[:-1]
            plots.plotpsthlayer(xs, ys, cols, lyrs, colors, suffix=suffix, cri_df=tfl, spath=save_path_layer)
            ys_ctype = df_tmp[cols_ctype].values.T
            plots.plotpsthgrand(xs, ys_ctype, colors[:4], cols_ctype, suffix=suffix, spath=save_path_grand, cri_df=tfg)

    def wrap_latency(self, groupby=[0, 1, 2]):
        """Wrap function for the latency result of thalamic stimulation."""
        # Load data
        if "tha-lat" not in self.results or self.results["tha-lat"] is None:
            print("wrap_latency(): No data for tha-lat!")
            return
        df = self.results["tha-lat"]
        xs = sorted(list(set(df["time"])))
        cols = ["L23_Exc", "L4_Exc", "L5_Exc", "L6_Exc"]
        colors = ["#FFAABB", "#77AADD", "black", "black"]
        # Plot
        groupby = [self.svar_names[x] for x in groupby]
        save_path = os.path.join(self.rdir, "th-latency")
        os.system(f"mkdir -p {save_path}")
        for levels, group in df.groupby(groupby):
            df_tmp = group.groupby(["time"]).sum().reset_index()
            ys = df_tmp[cols].values.T
            suffix = "_static" if self.stp == 0 else "_stp"
            # Add levels to suffix
            suffix += "_"
            for level in levels:
                suffix += str(level) + '-'
            suffix = suffix[:-1]
            plots.plotthlatency(
                xs,
                ys,
                ["L2/3", "L4", "L5", "L6"],
                colors,
                spath=save_path,
                suffix=suffix,
                ylims=(0.0, 0.2),
            )
        # Calculate peak gaps
        df = pd.read_csv("results_pop.csv")
        df_peak_gap = df[["populations", "th-latency_peak_gap"]]
        df_mean = df_peak_gap.groupby(["populations"]).mean().reset_index()
        df_mean.to_csv("latency_peak_gaps.csv", index=False, float_format="%.2f")

    def heatmap_rmse(self, poi=None, data_name='fr_data_mu', criteria='fr_cri_mu', vmax=1.0, percentage=True, seed_average_at="before"):
        # Prepare data
        df = copy.deepcopy(self.results['pop'])
        df = keep_df_numbers(df, [data_name, criteria])
        svar_names_no_seed = copy.deepcopy(self.svar_names)
        if "seed" in svar_names_no_seed:
            svar_names_no_seed.remove("seed")
        else:
            print("heatmap_rmse(): seed not in scanned variables!")
        # Filter by POI (population of interest)
        if isinstance(poi, list):
            df = df[df['pop_idx'].isin(poi)]
            poi_str = f'poi=' + '-'.join(str(x) for x in poi)
        else:
            print('no filter!!')
            poi_str = "poi=all"
        # Take seed-average before getting RMSE, if specified
        if seed_average_at == "before":
            df = df.groupby(svar_names_no_seed + ["pop_idx"]).mean().reset_index()
        # Calculate RMSE
        if percentage:
            df['MSE'] = ((df[data_name] - df[criteria])/df[criteria]).pow(2)
        else:
            df['MSE'] = (df[data_name] - df[criteria]).pow(2)
        df["RMSE"] = df["MSE"].pow(1/2)
        df = df.groupby(svar_names_no_seed).mean().reset_index()
        file_name = f"RMSE_percentage={percentage}_data={data_name}_{poi_str}"
        save_path = os.path.join(self.rdir, 'heatmap_rmse')
        os.system(f"mkdir -p {save_path}")
        # plots.plot_rbg_heatmap(df, self.svar_names, file_name, save_path, vmax)
        df[self.svar_names + ["RMSE"]].to_csv(os.path.join(save_path, file_name + ".csv"), index=False)
        # Individual RMSE heatmaps
        file_name = "RMSE_rbg"
        save_path = os.path.join(self.rdir, 'heatmaps')
        suffix = "_static" if self.stp == 0 else "_stp"
        plots.plot_rbg_heatmaps(
            df, self.svar_names, file_name, save_path, vmax=vmax,
            var1="$r_\mathrm{bg(Exc)}$", var2="$r_\mathrm{bg(PV)}$",
            var3="$r_\mathrm{bg(SOM)}$ (spikes/s)", var4="$r_\mathrm{bg(VIP)}$ (spikes/s)",
            suffix=suffix
        )

    def get_rmse_df(self, df_in, columns_primary, criteria_primary, poi, columns_second=None, criteria_second=None, percentage=True, suffix=""):
        # copy DataFrame contents
        df_rmse = df_in.copy()
        # get primary columns and criteria by poi
        columns_primary_poi = [x for i, x in enumerate(columns_primary) if i in poi]
        criteria_primary_poi = [x for i, x in enumerate(criteria_primary) if i in poi]
        # (optional) get secondary columns and criteria by poi
        if isinstance(columns_second, list) and isinstance(criteria_second, list):
            columns_second_poi = [x for i, x in enumerate(columns_second) if i in poi]
            criteria_second_poi = [x for i, x in enumerate(criteria_second) if i in poi]
        else:
            columns_second_poi = []
            criteria_second_poi = []
        # combine
        columns = columns_primary_poi + columns_second_poi
        criteria = criteria_primary_poi + criteria_second_poi
        # square error columns (to get RMSE)
        square_error_columns = []
        # get square errors
        for i, col in enumerate(columns):
            tmp_col_name = col + "_SE"
            square_error_columns.append(tmp_col_name)
            if percentage:
                if criteria[i] != 0.0:
                    df_rmse[tmp_col_name] = ((df_rmse[col] - criteria[i])/criteria[i])**2
                else:
                    df_rmse[tmp_col_name] = 0.0
            else:
                df_rmse[tmp_col_name] = (df_rmse[col] - criteria[i])**2
        # get RMSE
        df_rmse["SSE"] = df_rmse[square_error_columns].sum(axis=1)
        df_rmse["RMSE" + suffix] = (df_rmse["SSE"]/len(square_error_columns))**(1/2)
        return df_rmse

    def calc_peak(self, df_in, groupby_list, variable_list):
        df_out = None
        for levels, group in df_in.groupby(groupby_list):
            df_max = pd.DataFrame(group.max()).T
            for variable in variable_list:
                df_max[variable + "_peak_time"] = group["time"].loc[group[variable].idxmax()]
            if df_out is None:
                df_out = df_max.copy()
            else:
                df_out = pd.concat((df_out, df_max), axis=0)
        return df_out

    def wrap_th_heatmap(self, poi=None, seed_average_at="waveform", peak_time_filter=(0.0, 50.0), value_filter=None, dimension_dict=None):
        """Wrap function for the thalamic data heatmap."""
        # Load data
        if "tha-psth" not in self.results or self.results["tha-psth"] is None:
            print("wrap_th_heatmap(): No data for tha-psth!")
            return
        df = copy.deepcopy(self.results["tha-psth"])
        populations = self.populations["populations"].values.tolist()
        tfl = pd.read_csv("biology/biology_psth-layer.csv")
        poi_str = '-'.join(np.array(poi).astype(str).tolist())
        folder_name = f"wrap_th_heatmap_{poi_str}"
        os.system(f"mkdir -p {os.path.join(self.rdir, folder_name)}")

        # peak time filter
        if isinstance(peak_time_filter, tuple):
            df = df[(df["time"]>=peak_time_filter[0])&(df["time"]<=peak_time_filter[1])]

        # value filter
        if isinstance(value_filter, dict):
            for k, v in value_filter.items():
                df = df[(df[k]>=v[0])&(df[k]<=v[1])]

        # calculate peaks for all data
        df_peak = self.calc_peak(df, self.svar_names, populations)
        if df_peak is None:
            return
        if isinstance(df_peak, pd.DataFrame):
            df_peak.to_csv(os.path.join(self.rdir, folder_name, "df_peak_all_data.csv"), index=False)

        # determine populations of interest
        poi = poi if isinstance(poi, list) else copy.deepcopy(populations)
        populations_poi = [populations[i] for i in poi]

        # take seed-average of waveform
        if seed_average_at == "waveform":
            print("Take seed-average at waveform!")
            df = df.groupby(self.svar_names[:3] + ["time"]).mean().reset_index()
            df.to_csv("result_tha-psth_averaged.csv", index=False)

        # calculate peaks for data in POI
        df_peak = self.calc_peak(df, self.svar_names, populations_poi)

        # take seed-average of peaks if specified
        if seed_average_at == "peak":
            print("Take seed-average at result of peaks!")
            df_peak = df_peak.groupby(self.svar_names[:3]).mean().reset_index()

        # save peak data
        if isinstance(df_peak, pd.DataFrame):
            df_peak.to_csv(os.path.join(self.rdir, folder_name, "df_peak.csv"), index=False)

        # Calculate RMSE results
        cols_peak_amp = populations
        cols_peak_time = [x + "_peak_time" for x in populations]
        cri_fr = tfl["fr"].values.tolist()
        cri_t = tfl["time"].values.tolist()
        df_peak_rmse_fr = self.get_rmse_df(df_peak, cols_peak_amp, cri_fr, poi, percentage=False, suffix="_fr")
        df_peak_rmse_fr.to_csv(os.path.join(self.rdir, folder_name, "df_peak_rmse_fr.csv"), index=False)
        df_peak_rmse_t = self.get_rmse_df(df_peak, cols_peak_time, cri_t, poi, percentage=False, suffix="_t")
        df_peak_rmse_t.to_csv(os.path.join(self.rdir, folder_name, "df_peak_rmse_t.csv"), index=False)
        df_peak_rmse_both = self.get_rmse_df(df_peak, cols_peak_amp, cri_fr, poi, columns_second=cols_peak_time, criteria_second=cri_t, percentage=True, suffix="_both")
        df_peak_rmse_both.to_csv(os.path.join(self.rdir, folder_name, "df_peak_rmse_both.csv"), index=False)

        # Save RMSE results (fr + t)
        df_peak_rmse = df_peak_rmse_both[self.svar_names]
        df_peak_rmse = pd.concat((df_peak_rmse, df_peak_rmse_fr["RMSE_fr"]), axis=1)
        df_peak_rmse = pd.concat((df_peak_rmse, df_peak_rmse_t["RMSE_t"]), axis=1)
        df_peak_rmse = pd.concat((df_peak_rmse, df_peak_rmse_both["RMSE_both"]), axis=1)
        # average seeds only after getting RMSE
        if seed_average_at != "waveform" and seed_average_at != "peak":
            print("Take seed-average after getting RMSE!")
            df_peak_rmse = df_peak_rmse.groupby(self.svar_names[:3]).mean().reset_index()
        df_peak_rmse.to_csv(os.path.join(self.rdir, folder_name, "df_peak_rmse.csv"), index=False)

        # Do the heatmaps
        plots.plot_th_heatmap_d3(
            df_peak_rmse, self.svar_names[0], self.svar_names[1], self.svar_names[2],
            "RMSE_fr", f"plot_th_heatmap_fr_{poi_str}", "", self.rdir,figsize=(1.25, 4),
            vmin=10.0, vmax=100.0, dimensions=dimension_dict,
            value_unit="spikes/s")
        plots.plot_th_heatmap_d3(
            df_peak_rmse, self.svar_names[1], self.svar_names[0], self.svar_names[2],
            "RMSE_t", f"plot_th_heatmap_t_{poi_str}", "", self.rdir, figsize=(1.25, 4),
            vmin=3.0, vmax=6.0, dimensions=dimension_dict,
            value_unit="ms", ylabelpad=10, tickinterval=2)

def keep_df_numbers(df_in, group_cols=[]):
    """Create a new DataFrame object from the old one, keeping only numbers and specified grouping variables."""
    df_out = df_in.select_dtypes(include=["number"])
    for col in group_cols:
        if col not in df_out.columns:
            df_out = pd.concat([df_in[col], df_out], axis=1)
    return df_out

def main():
    # Prepare
    inputs = sys.argv[5:]
    svar_names = sys.argv[1:5]

    # Initialize and load
    scan = Scan(inputs=sys.argv[5:], svar_names=sys.argv[1:5])
    scan.load(inputs, "results_pop.csv")
    scan.load(inputs, "results_pop-sec.csv")
    scan.load(inputs, "results_pop-ter.csv")
    scan.load(inputs, "results_lyr.csv")
    scan.load(inputs, "results_frs.csv")
    scan.load(inputs, "results_stpwmod.csv")
    scan.load(inputs, "results_stprsw.csv")
    scan.load(inputs, "results_stpflags.csv")

    # Ground state
    scan.wrap_fr_mean()
    scan.wrap_fr_by_group()
    scan.wrap_fr_median()
    scan.wrap_ai()
    scan.wrap_contributions()

    # STP synaptic weights
    scan.wrap_stpwmod()
    scan.wrap_stprsw()

    # RMSE heatmap
    scan.heatmap_rmse(poi=[0, 1, 2, 3, 4, 5, 6])

    # Cell-type-specific stimulation
    if "paradox" in scan.svar_names:
        extra_groupby = scan.svar_names[:3]
    else:
        extra_groupby = []
    wrap_ctypestim(
        scan.results, scan.rdir,
        scan.populations["subtype"],  scan.populations["colors"], scan.stp,
        scan.populations["populations"],
        extra_groupby=extra_groupby,
    )

    # Thalamic stimulation: PSTH
    scan.load(inputs, "results_tha-psth.csv")
    scan.wrap_th_heatmap(
        poi=[0, 1, 2, 3],
        value_filter={svar_names[0]: (0.3, 0.7)},
    )
    scan.wrap_th_heatmap(
        poi=[0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12],
        value_filter={svar_names[0]: (1.0, 1.5), svar_names[2]: (1.0, 1.5)},
        #dimension_dict={svar_names[0]: "time_factor", svar_names[1]: "weight_factor", svar_names[2]: "delay_factor"}
    )

    scan.wrap_psth(groupby=[0, 1, 2])

    # Thalamic stimulation: latency
    #scan.load(inputs, "results_tha-lat.csv")
    #scan.wrap_latency()

    # makefig
    try:
        os.system("rsync -a result/*.png result/*.eps makefig")
    except:
        pass

if __name__ == "__main__":
    main()
