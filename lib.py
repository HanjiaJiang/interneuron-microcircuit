import os
import sys
import copy

import numpy as np
import pandas as pd
import scipy
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

import plots
from plots import set_frame_invisible

def wrap_ctypestim(results, df_primary, rdir, ctypes_in, colors_in, stp):
    """Wrap function for the results and plots of cell-type-specific stimulation."""
    if "ctypestim-target" not in df_primary:
        print("wrap_ctypestim(): No cell-type-specific stimulation data.")
        return
    # Headers for firing rate
    col_fr = list(filter(lambda k: "ctypestim_frs-norm_" in k, df_primary.columns))
    # Headers for stimulation level
    col_lvl = list(filter(lambda k: "ctypestim_levels_" in k, df_primary.columns))
    # Load primary to tertiary data (plot)
    data_primary, df_stats_primary = get_ctypestim_data(results, "pop", col_lvl, col_fr)
    data_sec, df_stats_sec = get_ctypestim_data(results, "pop-sec", col_lvl, col_fr)
    data_ter, df_stats_ter = get_ctypestim_data(results, "pop-ter", col_lvl, col_fr)
    # Save statistical test results
    df_stats_primary.to_csv(os.path.join(rdir, f"ctypestim_stats.csv"), index=False, float_format="%.4f")
    df_level8 = df_stats_primary[df_stats_primary["level"]==8]
    df_level8.to_csv(os.path.join(rdir, f"ctypestim_stats_level8.csv"), index=False, float_format="%.4f")
    # Define ylims
    ylims_main = define_ylims()
    # Plot
    for i, (key, value) in enumerate(data_primary.items()):
        # The target (actually stimulated population) index
        target = value["target"]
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
        if key in data_sec:
            ys_sec = data_sec[key]["ys"][poi]
            err_sec = data_sec[key]["sem"][poi]
            sig_sec = data_sec[key]["p"][poi]
        else:
            ys_sec = None
            err_sec = None
            sig_sec = None
        # Get tertiary data
        if key in data_ter:
            ys_ter = data_ter[key]["ys"][poi]
            err_ter = data_ter[key]["sem"][poi]
            sig_ter = data_ter[key]["p"][poi]
        else:
            ys_ter = None
            err_ter = None
            sig_ter = None
        # Celltype tags and colors
        ctypes = ctypes_in[poi].values.tolist()
        colors = colors_in[poi].values.tolist()
        # Tweak labeling
        stp_str = "_static" if stp == 0 else "_stp"
        pname = f"ctypestim_{key}" + stp_str
        # Make legend
        make_legend(target, ctypes, colors, rdir, pname=f"ctypestim_legend_{key}")
        # Make plot
        ylims_a = ylims_main[i] if i < len(ylims_main) else (None, None)
        plotctypestim(
            xs, ys, target_in, ctypes, colors, err_data=err_data,
            pname=pname, spath=rdir,
            # ys_sec=ys_sec, err_sec=err_sec, ys_ter=ys_ter, err_ter=err_ter,
            ylims=ylims_a,
        )
        os.system(f"mkdir -p {os.path.join(rdir, 'secondary')}")
        legends = define_legends(0) if stp ==0 else define_legends(1)
        legends_i = legends[i] if i < len(legends) else {"pri": None, "sec": None, "ter": None}
        # ylims_b = ylims_compare[i] if i < len(ylims_compare) else (None, None)
        for ctype in ["Exc", "PV", "SOM", "VIP"]:
            xlims = (-50, 550) if stp > 0 and ctype == "VIP" else (None, None)
            ylims = (0.7, 1.15) if stp > 0 and ctype == "VIP" else (None, None)
            ylims = (0.89, 1.01) if stp == 0 and target == 4 and ctype == "SOM" else ylims
            plotctypestim(
                xs, ys, target_in, ctypes, colors, xlims=xlims, ylims=ylims, err_data=err_data,
                pname=pname, spath=os.path.join(rdir, "secondary"),
                ys_sec=ys_sec, err_sec=err_sec, ys_ter=ys_ter, err_ter=err_ter,
                keep=[ctype],
                suffix=f"_{ctype}",
                ax_position=[0.35, 0.18, 0.55, 0.55],
                label_pri=legends_i["pri"],
                label_sec=legends_i["sec"],
                label_ter=legends_i["ter"],
            )

def define_ylims():
    ylims_main = [
        (-0.2, 5.6), (0.2, 1.6), (0, 2.7), (0.1, 1.9),
        (0.9, 1.8), (0, 2.1), (0.5, 2.8)
        ]
    # ylims_compare = [
    #     (None, None), (0.3, 1.7), (None, None), (0.99, 1.15),
    #     (None, None), (None, None), (0.9, 1.15)
    #     ]
    return ylims_main

def define_legends(stp):
    right_arrow = r"$\rightarrow$"
    up_arrow = r"$\uparrow$"
    down_arrow = r"$\downarrow$"
    rbg = "$r_\mathrm{bg}$"
    if stp == 0:
        ter_l23_pv_string = f"{rbg}{down_arrow} (VIP)"
    else:
        ter_l23_pv_string = f"{rbg}{up_arrow} (SOM),\nStatic PV{right_arrow}SOM"
    legends = [
        {"pri": "Original", "sec": f"Static\nExc{right_arrow}SOM", "ter": ""},
        {"pri": "Original", "sec": f"{rbg}{up_arrow} (SOM)", "ter": ter_l23_pv_string},
        {"pri": "Original", "sec": "", "ter": ""},
        {"pri": "Original", "sec": f"{rbg}{down_arrow} (SOM)", "ter": ""},
        {"pri": "Original", "sec": f" Static PV{right_arrow}SOM", "ter": ""},
        {"pri": "Original", "sec": "", "ter": ""},
        {"pri": "Original", "sec": f" 50% SOM{right_arrow}PV", "ter": ""},
        ]
    return legends

EPS_ON = True

def set_frame_thickness(ax_in, lw=0.5):
    plt.setp(ax_in.spines.values(), lw=lw)
    ax_in.tick_params(width=lw)

def plotctypestim(
    xs, ys, target, ctypes, colors,
    err_data=None, sig_data=None,
    xlims=(None, None), ylims=(-0.1, 2.1),
    pname="", figsize=(0.8, 1.4), spath="",
    ys_sec=None, err_sec=None, sig_sec=None,
    ys_ter=None, err_ter=None, sig_ter=None,
    mark_significance=False,
    main_line_width=0.5, eline_width=0.5,
    font_size=5, label_pad=1,
    keep=["Exc", "PV", "SOM", "VIP"],
    suffix="",
    ax_position=[0.35, 0.18, 0.55, 0.75],
    label_pri=None,
    label_sec=None,
    label_ter=None,
):
    """Plot results of cell-type-specific stimulation."""
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    # Control zorder
    zorders = {"Exc": 6, "PV": 5, "SOM": 4, "VIP": 3}
    # Linestyle
    linestyle = "-"
    # Plot main lines (loop for cell types)
    for i in range(len(ys)):
        if ctypes[i] not in keep:
            continue
        # main data
        marker = "o"
        markersize = 1.8
        yerr = err_data[i] if isinstance(err_data, np.ndarray) else None
        ax.errorbar(
            xs, ys[i], yerr=yerr, color=colors[i],
            linewidth=main_line_width, linestyle=linestyle,
            elinewidth=eline_width, capsize=eline_width, capthick=eline_width,
            marker=marker, markersize=markersize,
            zorder=zorders[ctypes[i]],
            label=label_pri,
            )
        if isinstance(ys_sec, np.ndarray) and \
            isinstance(err_sec, np.ndarray) and \
            i < len(ys_sec):
            ax.errorbar(
                xs, ys_sec[i], yerr=err_sec[i], color=colors[i],
                linewidth=main_line_width, #linestyle=":",
                elinewidth=eline_width, capsize=eline_width, capthick=eline_width,
                marker="x", markersize=2.4, markeredgewidth=0.5,
                zorder=zorders[ctypes[i]],
                label=label_sec,
                )
        if isinstance(ys_ter, np.ndarray) and \
            isinstance(ys_ter, np.ndarray) and \
            i < len(ys_ter):
            ax.errorbar(
                xs, ys_ter[i], yerr=err_ter[i], color=colors[i],
                linewidth=main_line_width, #linestyle="--",
                elinewidth=eline_width, capsize=eline_width, capthick=eline_width,
                marker="^", markersize=markersize,
                zorder=zorders[ctypes[i]],
                label=label_ter,
                )
    # legends for adjusted model
    if isinstance(label_pri, str) and isinstance(ys_sec, np.ndarray):
        ax.legend(frameon=False, fontsize=4, bbox_to_anchor=[0.5, 1.25], loc='center', ncol=1)
    # Set xlims
    ax.set_xlim(xlims)
    # Set ylims
    auto_ylims = ax.get_ylim()
    if isinstance(ylims, tuple):
        ax.set_ylim(ylims)
    else:
        y_span = max(1-auto_ylims[0], auto_ylims[1]-1, 0.55)
        ax.set_ylim((1-y_span, 1+y_span))
    # Tweak axes
    ax.set_xlabel("$r_\mathrm{stim}$ (spikes/s)", fontsize=font_size, labelpad=label_pad)
    ax.set_ylabel("$r_\mathrm{norm}$", fontsize=font_size, labelpad=label_pad)
    ax.tick_params(axis="both", labelsize=font_size, pad=1)
    set_frame_invisible(ax)
    ax.set_position(ax_position)
    ax.xaxis.set_major_locator(ticker.MultipleLocator(xs[-1]/2))
    if auto_ylims[1] - auto_ylims[0] < 0.5:
        ax.yaxis.set_major_locator(ticker.MultipleLocator(0.1))
    # ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%0.1f'))
    set_frame_thickness(ax)
    # Save
    pname = os.path.join(spath, f"{pname}")
    pname += suffix
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()

# make stand-alone legend panel
def make_legend(
    target, ctypes, colors, spath, pname="ctypestim_legend", ncol=1,
    figsize=(0.8, 1.4), main_line_width=0.5, eline_width=0.5, fontsize="x-small"):
    fig, ax = plt.subplots(figsize=figsize)
    for i, ctype in enumerate(ctypes):
        marker = "o"
        markersize = 1.8
        label_str = "L2/3 " + ctype if target < 4 else "L4 " + ctype
        # ax.plot([], [], color=colors[i], linewidth=main_line_width, label=label_str)
        ax.errorbar(
            [], [], yerr=[], color=colors[i],
            linewidth=main_line_width, linestyle="-",
            elinewidth=eline_width, capsize=eline_width, capthick=eline_width,
            marker=marker, markersize=markersize,
            label=label_str
            )
    ax.legend(
        frameon=False, fontsize=fontsize, bbox_to_anchor=[0.5, 0.5], loc='center',
        ncol=ncol, columnspacing=1.0)
    set_frame_invisible(ax, ["top", "bottom", "left", "right"])
    ax.set_axis_off()
    # Save
    pname_ = os.path.join(spath, pname)
    plt.savefig(pname_ + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname_ + ".eps", dpi=400)
    plt.close()

def get_ctypestim_data(results, key, col_lvl, col_fr):
    if key not in results or results[key] is None:
        return [], []
    df_in = results[key]
    populations = list(set(df_in["populations"]))
    df_stats = pd.DataFrame(data=dict(stimulated=[], observed=[], level=[], diff=[], p=[], p_greater=[], p_less=[]))
    data = {}
    groupby_var = "ctype_stim" if "ctype_stim" in df_in else "ctypestim-target"
    for levels, group in df_in.groupby([groupby_var]):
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
                stimulated = populations[target]
                observed = populations[pop]
                dict_tmp = dict(stimulated=[stimulated], observed=[observed], level=[col_fr.index(col)], diff=[np.mean(values)-1.0], p=[p], p_greater=[p_greater], p_less=[p_less])
                df_stats = pd.concat((df_stats, pd.DataFrame(data=dict_tmp)), axis=0)
                sig_data[a, i] = p
        dict_target["p"] = sig_data
        data[str(int(ctype_stim))] = dict_target
    return data, df_stats

def keep_df_numbers(df_in, group_cols):
    """Create a new DataFrame object from the old one, keeping only numbers and specified grouping variables."""
    df_out = df_in.select_dtypes(include=["number"])
    for col in group_cols:
        if col not in df_out.columns:
            df_out = pd.concat([df_in[col], df_out], axis=1)
    return df_out
