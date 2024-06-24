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

def define_filter(df, stp, data_type):
    """This function defines the data filter used in ctypestim figures."""
    # The filter will not take effect, if the key(s) is not in the target df.
    if data_type == "primary":
        conn = 1 if stp == 0 else 2
        dict_out = dict(rbg_som_plus=0, rbg_vip_plus=0, conn=conn)
    else:
        # 1: Static, 2: STP, 3: KO Exc=>SOM, 4: KO PV=>SOM, 5: 50% Static, 6: 50% STP
        target = str(df["ctypestim-target"][0])
        if stp == 0:
            if data_type == "secondary":
                dict_filter = {
                    "1": {"rbg_som_plus": 50, "rbg_vip_plus": 0},
                    "3": {"rbg_som_plus": -200},
                    "6": {"conn": 5}
                }
            else:
                dict_filter = {
                    # "1": {"rbg_som_plus": 0, "rbg_vip_plus": -50}
                }
        else:
            if data_type == "secondary":
                dict_filter = {
                    "0": {"conn": 3},
                    "1": {"rbg_som_plus": 175, "rbg_vip_plus": 0, "conn": 2},
                    "3": {"rbg_som_plus": -400},
                    "4": {"conn": 4},
                    "6": {"conn": 6}
                }
            else:
                dict_filter = {
                    "1": {"rbg_som_plus": 175, "rbg_vip_plus": 0, "conn": 4}
                }
        dict_out = dict_filter[target] if target in dict_filter else {}
    return dict_out

def save_ctypestim_stats(stats_list, labels, save_path):
    for i, stats in enumerate(stats_list):
        if not isinstance(stats, pd.DataFrame):
            continue
        stats.to_csv(
            os.path.join(save_path, f"ctypestim_stats_{labels[i]}.csv"), index=False,
            float_format="%.4f")
        level8 = stats[stats["level"]==8]
        level8.to_csv(
            os.path.join(save_path, f"ctypestim_stats_{labels[i]}_level8.csv"), index=False,
            float_format="%.4f")

def wrap_ctypestim(results, rdir, ctypes_in, colors_in, stp, populations, extra_groupby=[]):
    """Wrap function for the results and plots of cell-type-specific stimulation."""
    df_primary = results["pop"]
    if "ctypestim-target" not in df_primary:
        print("wrap_ctypestim(): No cell-type-specific stimulation data.")
        return
    # Headers for firing rate
    col_fr = list(filter(lambda k: "ctypestim_frs-norm_" in k, df_primary.columns))
    # Headers for stimulation level
    col_lvl = list(filter(lambda k: "ctypestim_levels_" in k, df_primary.columns))
    # Load primary to tertiary data (plot)
    filter_1 = define_filter(None, stp, "primary")
    data_primary, df_stats_primary = get_ctypestim_data(
        results, "pop", col_lvl, col_fr, populations, extra_groupby, filter_positive=filter_1)
    filter_2 = define_filter(results["pop"], stp, "secondary")
    data_sec, df_stats_sec = get_ctypestim_data(
        results, "pop", col_lvl, col_fr, populations, extra_groupby, filter_positive=filter_2)
    filter_3 = define_filter(results["pop"], stp, "tertiary")
    data_ter, df_stats_ter = get_ctypestim_data(
        results, "pop", col_lvl, col_fr, populations, extra_groupby, filter_positive=filter_3)
    # Save statistical test results
    stats_list = [df_stats_primary, df_stats_sec, df_stats_ter]
    labels = ["primary", "secondary", "tertiary"]
    save_ctypestim_stats(stats_list, labels, rdir)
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
        make_legend(target, ctypes, colors, rdir, pname=f"ctypestim_legend_{key}_ncol=1")
        make_legend(
            target, ctypes, colors, rdir, pname=f"ctypestim_legend_{key}_ncol=4", ncol=4,
            figsize=(3.2, 0.2), fontsize="x-small"
        )
        # Make plot for primary data
        ylims_a = ylims_main[str(target)] if str(target) in ylims_main else (None, None)
        plotctypestim(
            xs, ys, target_in, ctypes, colors, err_data=err_data,
            pname=pname, spath=rdir,
            ylims=ylims_a,
        )
        # Make plot with broken axis
        os.system(f"mkdir -p {os.path.join(rdir, 'broken_axis')}")
        plotctypestim(
            xs, ys, target_in, ctypes, colors, err_data=err_data,
            pname=pname, spath=os.path.join(rdir, "broken_axis"),
            ylims=ylims_a,
            broken_axis=True
        )
        # Make plot for secondary data
        os.system(f"mkdir -p {os.path.join(rdir, 'secondary')}")
        legends = define_legends(0) if stp ==0 else define_legends(1)
        legends_i = legends[str(target)] if str(target)in legends else {"pri": None, "sec": None, "ter": None}
        for ctype in ["Exc", "PV", "SOM", "VIP"]:
            xlims, ylims = (None, None), (None, None)
            # xlims = (-50, 550) if stp > 0 and ctype == "VIP" else (None, None)
            # ylims = (0.7, 1.15) if stp > 0 and ctype == "VIP" else (None, None)
            # ylims = (0.89, 1.01) if stp == 0 and target == 4 and ctype == "SOM" else ylims
            # ylims = (0.89, 1.05) if stp > 0 and target == 6 and ctype == "Exc" else ylims
            plotctypestim(
                xs, ys, target_in, ctypes, colors, xlims=xlims, ylims=ylims, err_data=err_data,
                pname=pname, spath=os.path.join(rdir, "secondary"),
                ys_sec=ys_sec, err_sec=err_sec, ys_ter=ys_ter, err_ter=err_ter,
                keep=[ctype],
                suffix=f"_{ctype}",
                ax_position=[0.4, 0.18, 0.5, 0.55],
                label_pri=legends_i["pri"],
                label_sec=legends_i["sec"],
                label_ter=legends_i["ter"],
            )

def define_ylims():
    ylims_main = {
        "0": (-0.1, 3.1), "1": (-0.1, 2.1), "2": (-0.1, 2.1), "3": (-0.1, 2.1),
        "4": (-0.1, 2.1), "5": (-0.1, 2.1), "6": (-0.1, 2.1)
        # "0": (-0.2, 5.6), "1": (0.2, 1.6), "2": (0, 2.7), "3": (0.1, 1.9),
        # "4": (0.9, 1.8), "5": (0, 2.1), "6": (0.5, 3.0)
        }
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
    legends = {
        "0": {"pri": "Original", "sec": f"Static\nExc{right_arrow}SOM", "ter": ""},
        "1": {"pri": "Original", "sec": f"{rbg}{up_arrow} (SOM)", "ter": ter_l23_pv_string},
        "2": {"pri": "Original", "sec": "", "ter": ""},
        "3": {"pri": "Original", "sec": f"{rbg}{down_arrow} (SOM)", "ter": ""},
        "4": {"pri": "Original", "sec": f" Static PV{right_arrow}SOM", "ter": ""},
        "5": {"pri": "Original", "sec": "", "ter": ""},
        "6": {"pri": "Original", "sec": f" 50% SOM{right_arrow}PV", "ter": ""},
    }
    return legends

EPS_ON = True

def set_frame_thickness(ax_in, lw=0.5):
    plt.setp(ax_in.spines.values(), lw=lw)
    ax_in.tick_params(width=lw)

def set_broken_axis(xs, ys, err_data, colors, ax, ax_top, font_size, main_line_width, eline_width, cut=0.1):
    # Broken axis
    print("Setting broken axis.")
    # parameters
    y_bottom = ax.get_ylim()[0]
    y_top = ax.get_ylim()[1]
    ax_span, ax_top_span = 0.85, 0.13
    gap = 1 - ax_span - ax_top_span
    # new ylims for main plot
    new_main_top = y_bottom + ax_span*(y_top - y_bottom)
    print(f"new_main_top={new_main_top}")
    ax.set_ylim((y_bottom, new_main_top))
    bbox = ax.get_position()
    # new position and legend for main plot
    ax.set_position([bbox.x0, bbox.y0, bbox.width, bbox.height*ax_span])
    # ax.legend(frameon=False, fontsize=legend_fontsize, bbox_to_anchor=[0.5, 1.4], loc='center')
    # new position for top plot
    ax_top.set_position([bbox.x0, bbox.y1-bbox.height*(ax_top_span-gap), bbox.width, bbox.height*ax_top_span])
    # xlims and ylims for top plot
    ax_top.set_xlim((ax.get_xlim()[0], ax.get_xlim()[1]))
    ax_top.set_xticks([])
    # do top plot
    for i in range(len(ys)):
        linestyle = "-"
        yerr = err_data[i] if isinstance(err_data, np.ndarray) else None
        ax_top.errorbar(
            xs, ys[i], yerr=yerr, color=colors[i], marker="o", markersize=1.0,
            linewidth=main_line_width, linestyle=linestyle,
            elinewidth=eline_width, capsize=eline_width, capthick=eline_width
        )
    top_panel_top = ax_top.get_ylim()[1]
    span = (top_panel_top - new_main_top)
    ax_top.set_ylim(bottom=new_main_top+span*cut)
    ax_top.tick_params(axis="y", labelsize=font_size)
    top_ytick_bottom = np.ceil(new_main_top+span*cut)
    top_ytick_top = np.floor(top_panel_top)
    top_ytick_top = top_ytick_top if top_ytick_top > top_ytick_bottom else top_ytick_bottom + 0.5
    ax_top.set_yticks([top_ytick_bottom, top_ytick_top])
    # ax_top.yaxis.set_major_locator(plt.MaxNLocator(2))
    # slants
    d = .5  # proportion of vertical to horizontal extent of the slanted line
    kwargs = dict(marker=[(-1, -d), (1, d)], markersize=4,
          linestyle="none", color='k', mec='k', mew=0.5, clip_on=False)
    ax_top.plot([0], [0], transform=ax_top.transAxes, **kwargs)
    ax.plot([0], [1], transform=ax.transAxes, **kwargs)
    set_frame_thickness(ax_top)
    set_frame_invisible(ax_top, sides=["top", "bottom", "right"])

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
    broken_axis=False,
):
    """Plot results of cell-type-specific stimulation."""
    # Create figure
    fig, (ax, ax_top) = plt.subplots(2, 1, figsize=figsize)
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
        ax.legend(frameon=False, fontsize=4, bbox_to_anchor=[0.45, 1.25], loc='center', ncol=1)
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
    ylim_span = auto_ylims[1] - auto_ylims[0]
    if ylim_span < 0.5:
        ax.yaxis.set_major_locator(ticker.MultipleLocator(0.1))
    if ylim_span < 0.25:
        ax.yaxis.set_major_locator(ticker.MultipleLocator(0.05))
    # ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%0.1f'))
    set_frame_thickness(ax)
    # Set broken axis
    if broken_axis and np.max(ys) >= ax.get_ylim()[1]:
        set_broken_axis(xs, ys, err_data, colors, ax, ax_top, font_size, main_line_width, eline_width)
    else:
        ax_top.set_axis_off()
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

def wrap_ttest_1samp(df, col_fr, shape, populations, target, label="none"):
    sig_data = np.zeros(shape)
    df_stats = None
    for a, (levels, group) in enumerate(df.groupby(["pop_idx"])):
        pop = levels[0]
        for i, col in enumerate(col_fr):
            values = group[col].values
            if i==0:
                p, p_greater, p_less = 10.0, 10.0, 10.0
            else:
                t, p = scipy.stats.ttest_1samp(values, 1.0)
                t, p_greater = scipy.stats.ttest_1samp(values, 1.0, alternative="greater")
                t, p_less = scipy.stats.ttest_1samp(values, 1.0, alternative="less")
            stimulated = populations[target]
            observed = populations[pop]
            dict_tmp = dict(
                stimulated=[stimulated], observed=[observed], level=[col_fr.index(col)],
                diff=[np.mean(values)-1.0], p=[p], p_greater=[p_greater], p_less=[p_less],
                label=[label]
            )
            if df_stats is None:
                df_stats = pd.DataFrame(data=dict_tmp)
            else:
                df_stats = pd.concat((df_stats, pd.DataFrame(data=dict_tmp)), axis=0)
            sig_data[a, i] = p
    return sig_data, df_stats

def get_ctypestim_data(
    results, key, col_lvl, col_fr, populations, extra_groupby, filter_positive):
    """This function returns the data for plotting (dictionary) and statistics (DataFrame)."""
    if key not in results or results[key] is None or filter_positive == {}:
        return [], []
    # Raw data
    df_in = copy.deepcopy(results[key])
    for key, value in filter_positive.items():
        if key in df_in:
            df_in = df_in[df_in[key]==value]
    # Objects to be returned
    dict_all, df_stats = {}, None
    # Determine the groupby variable that identifies stimulation target
    # Use "ctype_stim" if exists
    ctypestim_name = "ctype_stim" if "ctype_stim" in df_in else "ctypestim-target"
    # Extra groupby variables, if given
    groupby = [ctypestim_name] + extra_groupby
    for levels, group in df_in.groupby(groupby):
        # Get group data (numbers only)
        df_tmp = keep_df_numbers(group, [])
        # Code for stimulation (0 to 6 + possible 102)
        ctype_stim = levels[0]
        # Get target index from data (0 to 6 only)
        target = int(group["ctypestim-target"].iloc[0])
        # Save data
        dict_target = {}
        dict_target["target"] = target
        # X values: stimulation levels
        dict_target["xs"] = group[col_lvl].iloc[0].values
        # Y values: average firing rates in response to stimulation
        dict_target["ys"] = df_tmp.groupby(["pop_idx"]).mean().reset_index()[col_fr].values
        dict_target["sem"] = df_tmp.groupby(["pop_idx"]).sem().reset_index()[col_fr].values
        # Do statistical tests
        label = ",".join([f"{var_name}={level}" for level, var_name in zip(levels, groupby)])
        sig_data, df_stats_group = wrap_ttest_1samp(
            group, col_fr, dict_target["ys"].shape, populations, target, label=label)
        if df_stats is None:
            df_stats = copy.deepcopy(df_stats_group)
        else:
            df_stats = pd.concat((df_stats, df_stats_group), axis=0)
        # significance data for plotting only
        dict_target["p"] = sig_data
        # Determine the key for data; if there is extra groupby variables, use it
        key_group = str(int(ctype_stim)) if len(extra_groupby) == 0 else label
        dict_all[key_group] = dict_target
    return dict_all, df_stats

def keep_df_numbers(df_in, group_cols):
    """Create a new DataFrame object from the old one, keeping only numbers and specified grouping variables."""
    df_out = df_in.select_dtypes(include=["number"])
    for col in group_cols:
        if col not in df_out.columns:
            df_out = pd.concat([df_in[col], df_out], axis=1)
    return df_out
