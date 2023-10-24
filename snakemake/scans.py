import os
import sys
import copy
import inspect

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

from analysis.tools import *
import tools
import plots


class Scan:
    def __init__(
        self,
        svar_names=["A", "B", "C", "D"],
        plot_only=False,
        rdir="result",
        stp=0,
        inputs=None,
    ):
        self.svar_names = svar_names
        self.debug = ""
        self.results = {}
        self.plot_only = plot_only
        self.populations = pd.read_csv("microcircuit/populations_S1.csv")
        self.rdir = rdir
        self.stp = stp
        self.load_scan_dirs(inputs)
        self.load_timer()

    # Load scan directories
    def load_scan_dirs(self, inputs):
        assert isinstance(inputs, list), "inputs is not a list!"
        self.scan_dirs = []
        for input in inputs:
            self.scan_dirs.append(input.replace(".txt", ""))

    # Load timer data and print statistics
    def load_timer(self):
        columns = pd.read_csv(os.path.join(self.scan_dirs[0], "timers.csv")).columns
        self.timers = pd.DataFrame(columns=columns)
        for scan_dir in self.scan_dirs:
            # Read to DataFrame object
            read = pd.read_csv(os.path.join(scan_dir, "timers.csv"))
            # Concatenate
            self.timers = pd.concat([self.timers, read], ignore_index=True)
        print("Timer means:")
        print(self.timers.mean())
        print("Timer SDs:")
        print(self.timers.std())

    # Load result data
    def load(self, svar_strs, fn):
        # File name
        try:
            key = fn.split(".")[0].split("_")[1]
        except:
            print("load(): File name wrong!")
            return
        # Load
        if self.plot_only and os.path.isfile(fn):
            # Load if already read
            self.results[key] = pd.read_csv(fn)
        else:
            # Read by files
            self.results[key] = None
            for svar_str in svar_strs:
                # Get paths of different result files
                fpath, read = os.path.join(svar_str.replace(".txt", ""), fn), None
                # Get values from svar_str
                svar_values = os.path.basename(svar_str).replace(".txt", "")
                svar_values = svar_values.split(",")
                try:
                    read = pd.read_csv(fpath)
                    for name, value in zip(svar_names, svar_values):
                        read[name] = int(value)
                except:
                    print("{} reading failed!".format(fpath))
                    continue
                # Concatenate
                if isinstance(self.results[key], pd.DataFrame):
                    self.results[key] = pd.concat(
                        [self.results[key], read], ignore_index=True
                    )
                else:
                    self.results[key] = copy.deepcopy(read)
            # Rename column keys
            if isinstance(self.results[key], pd.DataFrame):
                self.results[key].to_csv(fn, index=False)
            else:
                print("{} reading empty!".format(key))

    def heatmap_rmse(
        self,
        result="pop",
        by="pop_idx",
        filter=None,
        filteriskeep=False,
        dstr="fr_data_mu",
        cstr="fr_cri_mu",
        vmax=1.0,
        figsize=(20, 20),
    ):
        sns.set_context("poster", font_scale=0.75)
        # Prepare
        varA, varB = self.svar_names[0], self.svar_names[1]
        varC, varD = self.svar_names[2], self.svar_names[3]
        df = self.results[result][[by, varA, varB, varC, varD, dstr, cstr]]
        df_csv = df.groupby([varA, varB, varC, varD]).mean().reset_index()
        # Filter
        if isinstance(filter, list):
            print("filter!!")
            if filteriskeep:
                df = df[df[by].isin(filter)]
            else:
                df = df[~df[by].isin(filter)]
            print(df[:10])
        else:
            print("no filter!!")
            print(df[:10])
        # Calculate RMSE
        df["RMSE"] = ((df[dstr] - df[cstr]) / df[cstr]).pow(2)
        df = df.groupby([varA, varB, varC, varD]).mean().pow(1 / 2).reset_index()
        df_csv["RMSE"] = df["RMSE"]
        print(df[:100])
        print(df_csv[:100])
        # Plot
        fig, axs = plt.subplots(
            len(set(df[varA])),
            len(set(df[varB])),
            sharex=True,
            sharey=True,
            figsize=figsize,
        )
        for i, A in enumerate(sorted(set(df[varA]))):
            for j, B in enumerate(sorted(set(df[varB]))):
                df_tmp = df[(df[varA] == A) & (df[varB] == B)]
                df_tmp = df_tmp.pivot(index=varC, columns=varD, values="RMSE")
                sns.heatmap(
                    df_tmp,
                    vmin=0.0,
                    vmax=vmax,
                    cmap="RdBu_r",
                    ax=axs[i, j],
                    annot=True,
                    fmt=".2f",
                )
                axs[i, j].set_title("{}={}\n{}={}".format(varA, A, varB, B))
        plt.tight_layout()
        # Suffix for filter
        if isinstance(filter, list):
            tag = "keep" if filteriskeep else "exclude"
            fstr = "_{}=".format(tag) + "-".join(str(x) for x in filter)
        else:
            fstr = ""
        pname = os.path.join(
            self.rdir, "RMSE-by-{}_{}{}".format(by, dstr.replace("_", ""), fstr)
        )
        # plt.savefig(pname + '.svg')
        plt.savefig(pname + ".png")
        plt.close()
        df_csv.to_csv(
            os.path.join(
                self.rdir, "RMSE-by-{}_{}{}.csv".format(by, dstr.replace("_", ""), fstr)
            ),
            index=False,
        )

    def wrap_fr(self, ylims=None):
        df_pop = self.results["pop"]
        colors = self.populations["colors"].values
        df = df_pop.groupby(["populations"]).mean().reset_index()
        df["fr_data_mu_sd"] = (
            df_pop.groupby(["populations"]).std().reset_index()["fr_data_mu"]
        )
        df["layer"] = self.populations["layer"].values
        df["subtype"] = self.populations["subtype"].values
        ftag_fr = "A2" if self.stp == 0 else "B2"
        suffix_fr = "_static" if self.stp == 0 else "_stp"
        plots.plotfr(
            df,
            colors,
            dkey="fr_data_mu",
            dekey="fr_data_mu_sd",
            ckey="fr_cri_mu",
            cekey="fr_cri_se",
            spath=self.rdir,
            ylims=ylims,
            ftag=ftag_fr,
            suffix=suffix_fr,
        )

    def wrap_ai(self):
        # Data
        df_lyr = self.results["lyr"]
        colors = self.populations["colors"].values
        df_mean = df_lyr.groupby(["layer"]).mean().reset_index()
        df_std = df_lyr.groupby(["layer"]).std().reset_index()
        # Criteria
        corr_criteria = [
            (df_lyr["corr_cri_max"][0], "awake\nmax"),
            # (df_lyr['corr_cri_min'][0], 'awake\nmin')
        ]
        cvisi_criteria = [
            (df_lyr["cv_cri_max"][0], "awake\nmax"),
            (df_lyr["cv_cri_min"][0], "awake\nmin"),
            (df_lyr["cv_cri_upstate"][0], "anesth.\nUp state"),
        ]
        # Plot
        suffix_ai = "_static" if self.stp == 0 else "_stp"
        ftag_corr = "A3" if self.stp == 0 else "B3"
        plots.plotai(
            df_mean["corr_data_mu"],
            df_std["corr_data_mu"],
            "corr",
            criteria=corr_criteria,
            spath=self.rdir,
            ftag=ftag_corr,
            suffix=suffix_ai,
        )
        ftag_cvisi = "A4" if self.stp == 0 else "B4"
        plots.plotai(
            df_mean["cv_data_mu"],
            df_std["cv_data_mu"],
            "cvisi",
            criteria=cvisi_criteria,
            spath=self.rdir,
            ftag=ftag_cvisi,
            suffix=suffix_ai,
        )

    def plotptb(
        self,
        xs,
        frs,
        target,
        ctypes,
        colors,
        frs_max=None,
        frs_min=None,
        ylims=(None, None),
        suffix="",
        figsize=(1.25, 2),
        normline=False,
        plabel="",
        llabel="",
    ):
        # Data: x is dimension 0
        if len(frs) != len(xs) and len(frs[0]) == len(xs):
            frs = frs.T
        df = pd.DataFrame(data=frs, columns=ctypes, index=xs)
        # Style
        plt.figure(figsize=figsize)
        # Set dashes for stimulated target
        dashes = [(1, 0) for i in range(len(df.columns))]
        if isinstance(target, int):
            dashes[target] = (2, 2)
        # Plot main lines and dots
        ax = sns.lineplot(data=df, dashes=dashes, palette=colors, markers=False, lw=1)
        sns.scatterplot(
            data=df,
            palette=colors,
            s=8,
            legend=False,
            linewidth=0,
            ax=ax,
            markers=["o"] * len(df.columns),
        )
        if normline:
            ax.hlines(
                1,
                ax.get_xlim()[0],
                ax.get_xlim()[1],
                colors=["k"],
                linestyles="dotted",
                linewidths=0.75,
            )
        # Plot filled areas
        try:
            for i, (fmax, fmin) in enumerate(zip(frs_max, frs_min)):
                ax.fill_between(xs, fmax, fmin, color=colors[i], alpha=0.2, linewidth=0)
        except:
            print("plotptb(): fill_between() failed")
        # Add legend
        ax.set_xlabel(
            "$r_\mathrm{stim}$" + f" on {ctypes[target]}\n(spikes/s)",
            fontsize=6,
            labelpad=0,
        )
        ax.set_ylabel("$r_\mathrm{norm}$", fontsize=6, labelpad=0)
        ax.set_ylim(ylims)
        if plabel != "":
            plt.legend(frameon=False, fontsize=5, loc="upper left")
        else:
            plt.legend().set_visible(False)
        # Set tick label font size
        ax.tick_params(axis="both", labelsize=6)
        # Figure and layer labels
        plt.figtext(0.0, 1.0, plabel, ha="left", va="top")
        plt.figtext(0.0, 0.6, llabel, ha="left", fontsize=7)
        # Tweak axes positions
        ax.set_position([0.44, 0.2, 0.5, 0.75])
        pname = os.path.join(self.rdir, "ptb{}".format(suffix))
        # Save
        plt.savefig(pname + ".png", dpi=300)
        plt.close()

    def wrap_ptb(
        self,
        groupby=[0],
        cross_dict=None,
        assign=(None, None),
        cross_var=None,
        ylim_dict=None,
    ):
        # Load data
        df = self.results["pop"]
        # Headers for firing rate
        col_fr = list(filter(lambda k: "ptb_frs-norm_" in k, df.columns))
        # Headers for stimulation level
        col_lvl = list(filter(lambda k: "ptb_levels_" in k, df.columns))
        # Headers for grouping
        groupby_len = min(len(groupby), len(self.svar_names))
        groupby_vars = [self.svar_names[x] for x in groupby[:groupby_len]]

        # Filter
        def take_median(df_in, crossed):
            median = np.median(list(set(df_in[crossed].values)))
            return df_in[df_in[crossed] == median]

        # Loop groups and plot
        for groupby_levels, group in df.groupby(groupby_vars):
            # X values: levels
            xlevels = group[col_lvl].iloc[0].values
            # Y values:
            ## By assignment
            if isinstance(assign[0], int) and isinstance(assign[1], int):
                main = group[group[self.svar_names[assign[0]]] == assign[1]]
            ## Median of "crossed"
            elif isinstance(cross_var, int):
                main = take_median(group, self.svar_names[cross_var])
            ## Just mean, no further filter
            else:
                main = group
            main_in = main.groupby(["pop_idx"]).mean().reset_index()[col_fr].values
            # Get target from results
            plabel = ""
            llabel = ""
            target = int(group["ptb-target"].iloc[0])
            # Set populations of interest
            if target in [0, 1, 2, 3]:
                poi = [0, 1, 2, 3]
            else:
                poi = [4, 5, 6]
            main_in = main_in[poi]
            # Shade between max and min values
            stds = group.groupby(["pop_idx"]).std().reset_index()[col_fr].values
            stds = stds[poi]
            maxs = main_in + stds
            mins = main_in - stds
            # Celltype tags and colors
            ctypes = self.populations["subtype"][poi].values.tolist()
            colors = self.populations["colors"][poi].values.tolist()
            # Labels
            if target == 0:
                plabel = "A" if self.stp == 0 else "B"
                llabel = "L2/3"
            if target == 4:
                llabel = "L4"
            target_in = poi.index(target)
            # Get ylims
            #            try:
            #                ylims = ylim_dict[str(target_in)]
            #            except:
            #                ylims = (None, None)
            # Plot
            stp_str = "_static" if self.stp == 0 else "_stp"
            suffix = self.get_suffix_from_vars(groupby_vars, groupby_levels) + stp_str
            self.plotptb(
                xlevels,
                main_in,
                target_in,
                ctypes,
                colors,
                frs_max=maxs,
                frs_min=mins,
                suffix=suffix,
                plabel=plabel,
                llabel=llabel,
            )

    def wrap_psth(self, groupby=[0, 1, 2]):
        # Load data
        df = self.results["tha-psth"]
        xs = sorted(list(set(df["time"])))
        cols = list(filter(lambda k: "L" in k, df.columns))
        cols_ctype = ["Exc", "PV", "SOM", "VIP"]
        colors = self.populations["colors"].values.tolist()
        lyrs = self.populations["layer_idx"].values.tolist()
        tfl = pd.read_csv("microcircuit/thalamic/cortex/data_cortex-layer_manual.csv")
        tfg = pd.read_csv("microcircuit/thalamic/cortex/data_cortex-grand_manual.csv")
        # Plot
        groupby = [self.svar_names[x] for x in groupby]
        for levels, group in df.groupby(groupby):
            df_tmp = group.groupby(["time"]).mean().reset_index()
            ys = df_tmp[cols].values.T
            suffix = "_static" if self.stp == 0 else "_stp"
            plabel_layer = "A3" if self.stp == 0 else "B3"
            plots.plotpsthlayer(
                xs,
                ys,
                cols,
                lyrs,
                colors,
                suffix=suffix,
                cri_df=tfl,
                spath=self.rdir,
                plabel=plabel_layer,
            )
            ys_ctype = df_tmp[cols_ctype].values.T
            plabel_grand = "A2" if self.stp == 0 else "B2"
            plots.plotpsthgrand(
                xs,
                ys_ctype,
                colors[:4],
                cols_ctype,
                suffix=suffix,
                spath=self.rdir,
                plabel=plabel_grand,
                cri_df=tfg,
            )

    def wrap_latency(self, groupby=[0, 1, 2]):
        # Load data
        df = self.results["tha-lat"]
        xs = sorted(list(set(df["time"])))
        cols = ["L23_Exc", "L4_Exc", "L5_Exc", "L6_Exc"]
        colors = ["#FFAABB", "#77AADD", "black", "black"]
        # Plot
        groupby = [self.svar_names[x] for x in groupby]
        for levels, group in df.groupby(groupby):
            df_tmp = group.groupby(["time"]).sum().reset_index()
            ys = df_tmp[cols].values.T
            suffix = "_static" if self.stp == 0 else "_stp"
            plabel = "A" if self.stp == 0 else "B"
            plots.plotthlatency(
                xs,
                ys,
                ["L2/3", "L4", "L5", "L6"],
                colors,
                spath=self.rdir,
                suffix=suffix,
                ylims=(0.0, 0.2),
                plabel=plabel,
            )
        # Report peak gap of sim. vs. exp.
        df_peak = self.results["pop"]
        df_peak_mean = df_peak.groupby(["populations"]).mean().reset_index()
        df_peak_std = df_peak.groupby(["populations"]).std().reset_index()
        print(df_peak_mean)
        print(df_peak_std)

    def get_suffix_from_vars(self, vars, levels):
        return (
            "_"
            + str(vars).replace(" ", "").replace("['", "").replace("']", "")
            + "_"
            + str(levels).replace(" ", "")
        )


if __name__ == "__main__":
    # Prepare
    stp = int(sys.argv[1])
    Ks = np.array(sys.argv[2].split(",")).astype(int).tolist()
    n_thalamic = int(sys.argv[3])
    tasks = sys.argv[4]
    rdir = sys.argv[5]  # 'result'
    plot_only = bool(int(sys.argv[6]))
    svar_names = sys.argv[7].split(",")  # 'a,b,c,master_seed'
    inputs = sys.argv[8:]  # 'scans/{a},{b},{c},{d}.txt'

    # Initialize and load
    scan = Scan(
        svar_names=svar_names, plot_only=plot_only, rdir=rdir, stp=stp, inputs=inputs
    )
    scan.load(inputs, "results_pop.csv")
    scan.load(inputs, "results_lyr.csv")
    scan.load(inputs, "results_frs.csv")
    scan.load(inputs, "results_tha-psth.csv")
    scan.load(inputs, "results_tha-lat.csv")

    # Copy 5 simulations for reference
    for i in range(5):
        os.system(f"cp -pr {scan.scan_dirs[i]} {rdir}")

    # Ground state
    scan.wrap_fr()
    scan.wrap_ai()
    if "rmse" in tasks:
        scan.heatmap_rmse(filter=[0, 1, 2, 4, 5, 6], filteriskeep=True)

    # Cell-type-specific stimulation
    if "set_ptb" in svar_names:
        scan.wrap_ptb(groupby=[0], ylim_dict=None)

    # Thalamic stimulation
    if n_thalamic > 0:
        scan.wrap_psth()
        scan.wrap_latency()
