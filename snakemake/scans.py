import os
import sys
import copy

import numpy as np
import pandas as pd
import scipy

import plots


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
        for x in self.scan_dirs:
            if os.path.isdir(os.path.join(x, "static")):
                self.stp = 1
                break
        # Copy a simulation for reference
        if not self.on_pc:
            os.system(f"cp -pr {self.scan_dirs[0]} result")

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

    def wrap_fr_median(self):
        """Wrap function for firing rate median plot."""
        # keep only "number" columns + specified column(s)
        df_ = keep_df_numbers(self.results["frs"], ["layer", "subtype"])
        df = df_.groupby(["layer", "subtype"]).mean().reset_index()
        # data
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
            ylims=(-5.0, 105.0)
        )

    def wrap_fr_mean(self, analysis_groupby=[0, 1, 2]):
        """Wrap function for firing rate mean plot."""
        df_ = keep_df_numbers(self.results["frs"], ["layer", "subtype"])
        df = df_.groupby(["layer", "subtype"]).mean().reset_index()
        # data
        df["fr_data_se"] = (df_.groupby(["layer", "subtype"]).sem().reset_index()["fr"])
        df["fr_data_sd"] = (df_.groupby(["layer", "subtype"]).std().reset_index()["fr"])
        df.to_csv(os.path.join(self.rdir, "wrap_fr_mean.csv"), index=False)
        # ftag_fr = "A2" if self.stp == 0 else "B2"
        suffix_fr = "_static" if self.stp == 0 else "_stp"
        plots.plotfr(
            df,
            self.populations["colors"].values,
            dkey="fr",
            dekey="fr_data_se",
            ckey="fr_cri_mu",
            cekey="fr_cri_se",
            spath=self.rdir,
            ftag="", #ftag_fr,
            suffix=suffix_fr,
        )
        # extra analysis
        groupby = [self.svar_names[i] for i in analysis_groupby]
        df_analysis = df_.groupby(groupby + ["layer", "subtype"]).mean().reset_index()
        df_analysis.to_csv(os.path.join(self.rdir, "wrap_fr_mean_analysis.csv"), index=False)
        #
        for levels, group in df_.groupby(groupby):
            plots.plotfr(
                group.groupby(["layer", "subtype"]).mean().reset_index(),
                self.populations["colors"].values,
                dkey="fr",
                dekey="fr_cri_se",
                ckey="fr_cri_mu",
                cekey="fr_cri_se",
                spath=self.rdir,
                ftag="", #ftag_fr,
                suffix=f"_{','.join([str(x) for x in levels])}",
            )#

    def wrap_ai(self):
        """Wrap function for AI state calculation and plotting."""
        # Data
        df_lyr = self.results["lyr"]
        df_ = keep_df_numbers(df_lyr, ["layer"])
        df_mean = df_.groupby(["layer"]).mean().reset_index()
        df_std = df_.groupby(["layer"]).std().reset_index()
        # Criteria
        corr_criteria = [
            (df_lyr["corr_cri_max"][0], "awake\nmax"),
        ]
        cvisi_criteria = [
            (df_lyr["cv_cri_max"][0], "awake\nmax"),
            (df_lyr["cv_cri_min"][0], "awake\nmin"),
            (df_lyr["cv_cri_upstate"][0], "anesth.\nUp state"),
        ]
        # Plot
        suffix_ai = "_static" if self.stp == 0 else "_stp"
        # ftag_corr = "A4" if self.stp == 0 else "B4"
        plots.plotai(
            df_mean["corr_data_mu"],
            df_std["corr_data_mu"],
            "corr",
            criteria=corr_criteria,
            spath=self.rdir,
            ftag="", #ftag_corr,
            suffix=suffix_ai,
        )
        # ftag_cvisi = "A5" if self.stp == 0 else "B5"
        plots.plotai(
            df_mean["cv_data_mu"],
            df_std["cv_data_mu"],
            "cvisi",
            criteria=cvisi_criteria,
            spath=self.rdir,
            ftag="", #ftag_cvisi,
            suffix=suffix_ai,
        )

    def wrap_ctypestim(self, shaded="SEM"):
        """Wrap function for the results and plots of cell-type-specific stimulation."""
        # Load data
        df = self.results["pop"]
        if "ctype_stim" not in df or df["ctype_stim"].values[0] < 0:
            print("No cell-type-specific stimulation data.")
            return
        # Headers for firing rate
        col_fr = list(filter(lambda k: "ctypestim_frs-norm_" in k, df.columns))
        # Headers for stimulation level
        col_lvl = list(filter(lambda k: "ctypestim_levels_" in k, df.columns))
        # Loop groups and plot
        # df: for statistical test
        dict_empty = dict(stimulated=[], observed=[], level=[], diff=[], p=[], p_greater=[], p_less=[])
        df_stats = pd.DataFrame(data=dict_empty)
        for levels, group in df.groupby(["ctype_stim"]):
            # get group data (numbers only)
            df_target = keep_df_numbers(group, [])
            #df_target = keep_df_numbers(group, ["pop_idx"])
            # X values: stimulation levels
            xlevels = group[col_lvl].iloc[0].values
            # Y values: average firing rates in response to stimulation
            y_data_in = df_target.groupby(["pop_idx"]).mean().reset_index()[col_fr].values
            # L4 SOM test code
            ctype_stim = int(group["ctype_stim"].iloc[0])
            # Get target index from data (not necessarily equal to ctype_stim)
            target = int(group["ctypestim-target"].iloc[0])
            # Do statistical tests
            stim = int(levels[0])
            for levels_b, group_b in df_target.groupby(["pop_idx"]):
                pop = levels_b[0]
                for i, col in enumerate(col_fr[1:]):
                    values = group_b[col].values
                    t, p = scipy.stats.ttest_1samp(values, 1.0)
                    t, p_greater = scipy.stats.ttest_1samp(values, 1.0, alternative="greater")
                    t, p_less = scipy.stats.ttest_1samp(values, 1.0, alternative="less")
                    dict_tmp = dict(stimulated=[stim], observed=[pop], level=[col_fr.index(col)], diff=[np.mean(values)-1.0], p=[p], p_greater=[p_greater], p_less=[p_less])
                    df_stats = pd.concat((df_stats, pd.DataFrame(data=dict_tmp)), axis=0)
            # Settings and labeling
            legend = True if target == 0 else False
            plot_label, layer_label = "", ""
            normline = False
            # Set populations of interest
            if target in [0, 1, 2, 3]:
                poi = [0, 1, 2, 3]
            else:
                poi = [4, 5, 6]
            y_data_in = y_data_in[poi]
            target_in = poi.index(target)
            # Determine shaded area
            if shaded == "SD":
                # Standard deviation (shaded area)
                stds = df_target.groupby(["pop_idx"]).std().reset_index()[col_fr].values
                stds = stds[poi]
                y_maxs = y_data_in + stds
                y_mins = y_data_in - stds
            elif shaded == "SEM":
                # Standard error (shaded area)
                sems = df_target.groupby(["pop_idx"]).sem().reset_index()[col_fr].values
                sems = sems[poi]
                y_maxs = y_data_in + sems
                y_mins = y_data_in - sems
            else:
                # Max and min (shaded area)
                maxs = df_target.groupby(["pop_idx"]).max().reset_index()[col_fr].values
                mins = df_target.groupby(["pop_idx"]).min().reset_index()[col_fr].values
                y_maxs = maxs[poi]
                y_mins = mins[poi]
            # Celltype tags and colors
            ctypes = self.populations["subtype"][poi].values.tolist()
            colors = self.populations["colors"][poi].values.tolist()
            # Tweak labeling
            if target == 0:
                plot_label = "A" if self.stp == 0 else "B"
                layer_label = "L2/3"
            elif target == 4:
                layer_label = "L4"
            stp_str = "_static" if self.stp == 0 else "_stp"
            suffix = f"ctype_stim_{target}" + stp_str
            # L4 SOM test settings
            if ctype_stim == 101 or ctype_stim == 102:
                normline = True
                suffix += f"_adjust={ctype_stim-101}"
                if ctype_stim == 101:
                    legend = True
            # Make plot
            plots.plotctypestim(
                xlevels,
                y_data_in,
                target_in,
                ctypes,
                colors,
                frs_max=y_maxs,
                frs_min=y_mins,
                suffix=suffix,
                normline=normline,
                plabel=plot_label,
                llabel=layer_label,
                legend=legend,
                spath=self.rdir
            )
        # Calculate percentage changes from baseline
        cols = []
        for col in df.columns:
            if "ctypestim_frs-norm" in col:
                cols.append(col)
        df_ = keep_df_numbers(df, ["ctypestim-target", "populations"] + cols)
        df_mean = (
            df_[["ctypestim-target", "populations"] + cols]
            .groupby(["ctypestim-target", "populations"])
            .mean()
            .reset_index()
        )
        df_mean[cols] -= 1.0
        df_mean[cols] *= 100.0
        df_mean.to_csv("ctypestim_fr_changes.csv", index=False, float_format="%.1f")
        # Save statistical test results
        save_path_stats = os.path.join(self.rdir, f"ctypestim_stats.csv")
        df_stats.to_csv(save_path_stats, index=False, float_format="%.4f")

    def wrap_psth(self, groupby=[0, 1, 2]):
        """Wrap function for the PSTH result of thalamic stimulation."""
        # Load data
        if self.results["tha-psth"] is None:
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
        # Plot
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
            # plabel_layer = "A3" if self.stp == 0 else "B3"
            plots.plotpsthlayer(
                xs,
                ys,
                cols,
                lyrs,
                colors,
                suffix=suffix,
                cri_df=tfl,
                spath=save_path_layer,
                # plabel=plabel_layer,
            )
            ys_ctype = df_tmp[cols_ctype].values.T
            # plabel_grand = "A2" if self.stp == 0 else "B2"
            plots.plotpsthgrand(
                xs,
                ys_ctype,
                colors[:4],
                cols_ctype,
                suffix=suffix,
                spath=save_path_grand,
                # plabel=plabel_grand,
                cri_df=tfg,
            )

    def wrap_latency(self, groupby=[0, 1, 2]):
        """Wrap function for the latency result of thalamic stimulation."""
        # Load data
        if self.results["tha-lat"] is None:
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
            plabel = "A" if self.stp == 0 else "B"
            plots.plotthlatency(
                xs,
                ys,
                ["L2/3", "L4", "L5", "L6"],
                colors,
                spath=save_path,
                suffix=suffix,
                ylims=(0.0, 0.2),
                plabel=plabel,
            )
        # Calculate peak gaps
        df = pd.read_csv("results_pop.csv")
        df_peak_gap = df[["populations", "th-latency_peak_gap"]]
        df_mean = df_peak_gap.groupby(["populations"]).mean().reset_index()
        df_mean.to_csv("latency_peak_gaps.csv", index=False, float_format="%.2f")

    def heatmap_rmse(self, poi=None, data_name='fr_data_mu', criteria='fr_cri_mu', n_dim=3, vmax=1.0, percentage=True):
        # Prepare data
        df = self.results['pop'][self.svar_names + ['pop_idx', data_name, criteria]]
        # Filter by POI (population of interest)
        if isinstance(poi, list):
            df = df[df['pop_idx'].isin(poi)]
            poi_str = f'poi=' + '-'.join(str(x) for x in poi)
        else:
            print('no filter!!')
            poi_str = "poi=all"
        # Handle dimension
        #if n_dim == 3:
            #df = df.groupby(self.svar_names[:3] + ['pop_idx']).mean().reset_index()
        # Calculate RMSE
        print(df.iloc[:20, :])
        if percentage:
            df['MSE'] = ((df[data_name] - df[criteria])/df[criteria]).pow(2)
        else:
            df['MSE'] = (df[data_name] - df[criteria]).pow(2)
        print(df.iloc[:20, :])
        df = df.groupby(self.svar_names).mean().reset_index()
        print(df.iloc[:20, :])
        df["RMSE"] = df["MSE"].pow(1/2)
        print(df.iloc[:20, :])
        if n_dim == 3:
            df = df.groupby(self.svar_names[:3]).mean().reset_index()
        print(df.iloc[:20, :])
        file_name = f"RMSE_percentage={percentage}_data={data_name}_{poi_str}"
        plots.plot_rbg_heatmap(df, self.svar_names, file_name, self.rdir, vmax)
        df[self.svar_names + ["RMSE"]].to_csv(os.path.join(self.rdir, file_name) + ".csv", index=False)

    def get_rmse_df(self, df_in, columns, baseline_values, poi, percentage=True):
        # get RMSE of given columns
        assert len(columns) == len(baseline_values), "get_rmse_df(): lengths do not match!"
        df_rmse = df_in.copy()
        for i, col in enumerate(columns):
            if i not in poi:
                continue
            if baseline_values[i] != 0.0 or percentage == False:
                if percentage:
                    df_rmse[col] = ((df_in[col] - baseline_values[i])/baseline_values[i])**2
                else:
                    df_rmse[col] = (df_in[col] - baseline_values[i])**2
            else:
                df_rmse[col] = 0.0
        columns_poi = [columns[i] for i in poi]
        df_rmse["SSE"] = df_rmse[columns_poi].sum(axis=1)
        df_rmse["RMSE"] = (df_rmse["SSE"]/len(columns_poi))**(1/2)
        return df_rmse

    def wrap_th_heatmap(self, main_dim=[0, 1], sub_dim=[2, 3], poi=None):
        """Wrap function for the thalamic data heatmap."""
        # Load data
        if self.results["tha-psth"] is None:
            print("wrap_th_heatmap(): No data for tha-psth!")
            return
        df = self.results["tha-psth"]
        populations = self.populations["populations"].values.tolist()
        tfl = pd.read_csv("biology/biology_psth-layer.csv")
        model_suffix = "_static" if self.stp == 0 else "_stp"

        # Get averaged waveform
        groupby = [self.svar_names[i] for i in main_dim + sub_dim]
        df_averaged = df.groupby(groupby + ["time"]).mean().reset_index()[self.svar_names + ["time"] + populations]

        # Populations of interest
        poi = poi if isinstance(poi, list) else copy.deepcopy(populations)
        populations_poi = [populations[i] for i in poi]

        # Calculate peak data
        df_peak = None
        init_flag = True
        for levels, group in df_averaged.groupby(self.svar_names):
            df_max = pd.DataFrame(group.max()).T
            for pop_name in populations_poi:
                max_index = group[pop_name].idxmax()
                df_max[pop_name + "_peak_time"] = group["time"].loc[max_index]
            if init_flag:
                df_peak = df_max.copy()
                init_flag = False
            else:
                df_peak = pd.concat((df_peak, df_max), axis=0)
        df_peak = df_peak.drop(columns=["time"])
        df_peak.to_csv(os.path.join(self.rdir, "df_peak.csv"), index=False)

        df_peak_rmse_fr = self.get_rmse_df(df_peak, populations, tfl["fr"].values, poi)
        df_peak_rmse_fr.to_csv(os.path.join(self.rdir, "df_peak_rmse_fr.csv"), index=False)
        cols_peak_time = [x + "_peak_time" for x in populations]
        df_peak_rmse_t = self.get_rmse_df(df_peak, cols_peak_time, tfl["time"].values, poi, percentage=False)
        df_peak_rmse_t.to_csv(os.path.join(self.rdir, "df_peak_rmse_t.csv"), index=False)

        main_svar_names = [self.svar_names[x] for x in main_dim]
        sub_svar_names = [self.svar_names[x] for x in sub_dim]
        for levels, group in df_peak_rmse_fr.groupby(main_svar_names):
            df_tmp = group.groupby(sub_svar_names).max().reset_index() # to be improved
            levels_str = np.array(levels).astype(str).tolist()
            plots.plot_th_heatmap(
                df_tmp, sub_svar_names[0], sub_svar_names[1], "RMSE", "RMSE_fr",
                "RMSE_fr_" + "_".join(main_svar_names) + "=" + "_".join(levels_str), model_suffix, self.rdir)
        for levels, group in df_peak_rmse_t.groupby(main_svar_names):
            df_tmp = group.groupby(sub_svar_names).max().reset_index() # to be improved
            levels_str = np.array(levels).astype(str).tolist()
            plots.plot_th_heatmap(df_tmp, sub_svar_names[0], sub_svar_names[1], "RMSE", "RMSE_t",
            "RMSE_t_" + "_".join(main_svar_names) + "=" + "_".join(levels_str), model_suffix, self.rdir)

def keep_df_numbers(df_in, group_cols):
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
    scan.load(inputs, "results_lyr.csv")
    scan.load(inputs, "results_frs.csv")

    # Ground state
    scan.wrap_fr_mean()
    scan.wrap_fr_median()
    scan.wrap_ai()

    # RMSE heatmap
    scan.heatmap_rmse(poi=[0, 1, 2, 3, 4, 5, 6])
    scan.heatmap_rmse(poi=[7, 8, 9, 10, 11, 12])

    # Cell-type-specific stimulation
    scan.wrap_ctypestim(shaded="SEM")

    # Thalamic stimulation
    scan.load(inputs, "results_tha-psth.csv")
    scan.wrap_th_heatmap(poi=[0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12])
    scan.wrap_psth(groupby=[0, 1, 2])
    scan.load(inputs, "results_tha-lat.csv")
    scan.wrap_latency()


if __name__ == "__main__":
    main()
