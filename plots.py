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
import copy
import math

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mplcolors
from matplotlib.colors import ListedColormap
import matplotlib.patches as patches
import matplotlib.ticker as ticker
from scipy.signal import savgol_filter
from matplotlib.ticker import FuncFormatter
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import seaborn as sns

EPS_ON = True

def set_colorbar(
        object_in, aspect=10, label="", labelsize="xx-small", labelrotation=270, labelpad=6,
        ticklabelsize="xx-small", ticklabelrotation=0, tick_min=1.0, tick_max=10.0, round=True,
        shrink=1.0):
    ticks = np.linspace(tick_min, tick_max, 4)
    cbar = plt.colorbar(object_in, aspect=aspect, ticks=ticks, shrink=shrink)
    cbar.set_label(label=label, size=labelsize, labelpad=labelpad, rotation=labelrotation)
    cbar.ax.tick_params(labelsize=ticklabelsize, pad=1, rotation=ticklabelrotation)
    cbar.ax.minorticks_off()
    if round:
        cbar.ax.set_yticklabels([f"{i:.0f}" for i in cbar.get_ticks()])
    else:
        cbar.ax.set_yticklabels([f"{i:.1f}" for i in cbar.get_ticks()])

def reset_ticklabel_interval(labels, interval):
    if float(labels[0]) < float(labels[-1]):
       idx_out = np.arange(0, len(labels), interval).tolist()
    else:
       idx_out = np.arange(len(labels)-1, -1, -interval).tolist()[::-1]
    labels_out = [labels[x] for x in idx_out]
    return idx_out, labels_out

def set_heatmap_annotation(ax, values, len_indice, len_column, note_size, color="w"):
    for i in range(len_indice):
        for j in range(len_column):
            value_ = values[i, j]
            if value_ < 1:
                value_str = f"{value_:.2f}"
            elif value_ < 10:
                value_str = f"{value_:.1f}"
            else:
                value_str = f"{value_:.0f}"
            if note_size > 0:
                ax.text(j, i, value_str, ha="center", va="center", color=color, fontsize=note_size)

def legend_cell_type(ax_in, labels, colors, ncol=4, legend_fontsize=5, marker='s', marker_size=4, bbox_to_anchor=(0.5, 1.2)):
    for i in range(len(labels)):
        ax_in.scatter([], [], marker=marker, s=marker_size, label=labels[i], color=colors[i])
    ax_in.legend(loc="upper center", ncol=ncol, fontsize=legend_fontsize, frameon=False, bbox_to_anchor=bbox_to_anchor, columnspacing=1.5)

def mark_layers(ax_in, layer_borders):
    xlims = ax_in.get_xlim()
    ylims = ax_in.get_ylim()
    height = ylims[1]-ylims[0]
    padding = height/15
    ax_in.add_patch(patches.Rectangle((layer_borders[0], ylims[0]), layer_borders[1]-layer_borders[0], height, color="lightgray", zorder=0))
    ax_in.add_patch(patches.Rectangle((layer_borders[2], ylims[0]), layer_borders[3]-layer_borders[2], height, color="lightgray", zorder=0))
    plt.text((layer_borders[1]+layer_borders[0])/2, ylims[0]-padding, "L2/3", ha="center", va="center", fontsize="xx-small")
    plt.text((layer_borders[2]+layer_borders[1])/2, ylims[0]-padding, "L4", ha="center", va="center", fontsize="xx-small")
    plt.text((layer_borders[3]+layer_borders[2])/2, ylims[0]-padding, "L5", ha="center", va="center", fontsize="xx-small")
    plt.text((layer_borders[4]+layer_borders[3])/2, ylims[0]-padding, "L6", ha="center", va="center", fontsize="xx-small")

def plot_contributions(
    df_in, colors, data_keys, error_keys=None, figure_size=(2, 1.5), save_path="", suffix="", ylims=None, xlims=None,
    bar_width=0.2, layer_borders=None):
    fig, ax = plt.subplots(figsize=figure_size)
    xs = list(range(len(df_in)))
    border_shift = (1 - len(data_keys)*bar_width)/2
    if not isinstance(layer_borders, list):
        layer_borders = [-0.5+border_shift, 3.5+border_shift, 6.5+border_shift, 9.5+border_shift, 12.5+border_shift]
    for i, key in enumerate(data_keys):
        ys = df_in[key]
        error_key = error_keys[i] if isinstance(error_keys, list) else "none"
        errors = df_in[error_key].values.tolist() if error_key in df_in else None
        for j, (x, y, color) in enumerate(zip(xs, ys, colors)):
            x_shift = bar_width*i
            ax.bar(x+x_shift, y, color=color, edgecolor="none", width=bar_width, zorder=3)
            if isinstance(errors, list):
                ax.errorbar(x+x_shift, y, errors[j], color=color, lw=0.5, mew=0.3, capsize=0.5, marker="", zorder=3)
    plt.xticks(ticks=[])
    ax.tick_params(axis='y', which='major', labelsize="xx-small", pad=1)
    if isinstance(xlims, tuple):
        ax.set_xlim(xlims)
    else:
        ax.set_xlim((layer_borders[0], layer_borders[-1]))
    if isinstance(ylims, tuple):
        ax.set_ylim(ylims)
    legend_cell_type(ax, ["Exc", "PV", "SOM", "VIP"], colors=colors)
    mark_layers(ax, layer_borders)
    # Tweak plot and save
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.set_ylabel("pC/s", fontsize="x-small", labelpad=1)
    #plt.title("Input", fontsize="x-small", pad=10)
    ax.set_position([0.23, 0.1, 0.7, 0.7])
    #plt.tight_layout(pad=0.8)
    pname = os.path.join(save_path, "plot_contributions" + suffix)
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()

def plot_th_heatmap_d3(
    df_in, plot_dimension, index_dimension, column_dimension, value_name, file_name, suffix, save_path,
    figsize=(2.5, 4), note_size=0, n_rows=5, n_columns=1, n_plots=None,
    vmin=10.0, vmax=100.0, dimensions=None, value_unit="",
    ylabelpad=None, tickinterval=3):
    # determine number of plots demanded
    n_plots = n_plots if isinstance(n_plots, int) else len(set(df_in[plot_dimension]))
    # determine figure size
    fig, axes = plt.subplots(n_rows, n_columns, figsize=figsize)
    # get the axes to plot with
    axes_flat = axes.flatten() if isinstance(axes, np.ndarray) else axes
    n_axes = len(axes_flat) if isinstance(axes_flat, np.ndarray) else 1
    # determine vmin and vmax of heatmap
    vmin = vmin if isinstance(vmin, float) else df_in[value_name].min()
    vmax = vmax if isinstance(vmax, float) else df_in[value_name].max()
    # determine best-fit point
    best_fit_value = df_in[value_name].min()
    # loop data to plot
    for i, (levels, group) in enumerate(df_in.groupby([plot_dimension])):
        # get the individual axes object
        if isinstance(axes_flat, np.ndarray):
            if i >= len(axes_flat):
                continue
            ax = axes_flat[i]
        else:
            ax = axes_flat
        # skip if more than number of plots demanded
        if i >= n_plots:
            ax.set_axis_off()
            continue
        # pivot data
        matrix = group.pivot_table(index=index_dimension, columns=column_dimension, values=value_name)
        values = matrix.iloc[::-1].values
        # plot heatmap and its colorbar
        if vmax <= 10.0:
            im = ax.imshow(values, cmap="Reds", vmin=vmin, vmax=vmax)
        else:
            norm = mplcolors.LogNorm(vmin, vmax)
            im = ax.imshow(values, cmap="Reds", norm=norm)
        set_colorbar(im, label=value_unit, ticklabelsize=4, tick_min=vmin, tick_max=vmax)
        # get data for labeling
        indices = matrix.index.to_list()[::-1]
        columns = matrix.columns.to_list()
        # set subplot title
        ax_label = dimensions[plot_dimension] if isinstance(dimensions, dict) else plot_dimension
        ax.set_title(f"{ax_label} = {levels[0]:.1f}", fontsize="x-small")
        # set X and Y labels
        if (i+1) > n_axes - n_columns:
            xlabel = dimensions[column_dimension] if isinstance(dimensions, dict) else column_dimension
            ax.set_xlabel(xlabel, fontsize="x-small")
        ylabel = dimensions[index_dimension] if isinstance(dimensions, dict) else index_dimension
        ax.set_ylabel(ylabel, fontsize="x-small", labelpad=ylabelpad)
        # set X and Y ticklabels
        xticks, xticklabels = reset_ticklabel_interval(columns, tickinterval)
        yticks, yticklabels = reset_ticklabel_interval(indices, tickinterval)
        ax.set_xticks(xticks, labels=xticklabels)
        ax.set_yticks(yticks, labels=yticklabels)
        ax.tick_params(axis='both', which='major', pad=1)
        plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor", fontsize="xx-small")
        plt.setp(ax.get_yticklabels(), fontsize="xx-small")
        # set heatmap annotation
        set_heatmap_annotation(ax, values, len(indices), len(columns), note_size)
        # mark best-fit point
        if best_fit_value in values:
            best_index = np.where(values==best_fit_value)[0][0]
            best_column = np.where(values==best_fit_value)[1][0]
            ax.scatter(best_column, best_index, marker="*", s=18, c="yellow", edgecolor="k", linewidth=0.5)
    # tweak figure and save
    plt.tight_layout(pad=0.5)
    pname = os.path.join(save_path, file_name + suffix)
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()

def plot_rbg_heatmap(df, var_names, file_name, spath, vmax):
    len_A = len(set(df[var_names[0]]))
    len_B = len(set(df[var_names[1]]))
    # Plot
    figsize = (len_B*6, len_A*3)
    fig, axs = plt.subplots(len_A, len_B, sharex=True, sharey=True, figsize=figsize)
    # Try flatten, otherwise 1-dimensional
    try:
        axs_flat = axs.flatten()
    except:
        axs_flat = None
    for i, (levels, group) in enumerate(df.groupby(var_names[0:2])):
        df_pivot = group.pivot(index=var_names[2], columns=var_names[3], values='RMSE')
        if axs_flat is None:
            ax = axs
        else:
            ax = axs_flat[i]
        sns.heatmap(df_pivot, vmin=0., vmax=vmax, cmap='RdBu_r', ax=ax, annot=True, fmt='.2f')
        ax.set_title(f'{var_names[0]}={levels[0]}\n{var_names[1]}={levels[1]}')
    plt.tight_layout()
    plt.savefig(os.path.join(spath, file_name) + '.png')
    if EPS_ON:
        plt.savefig(os.path.join(spath, file_name) + '.eps')
    plt.close()

def plot_rbg_heatmaps(
    df, var_names, file_name, spath, vmax=1.0, figsize=(1.5, 1.5),
    var1="exc", var2="pv", var3="som", var4="vip", suffix=""):
    os.system(f"mkdir -p {spath}")
    for i, (levels, group) in enumerate(df.groupby(var_names[0:2])):
        # get data
        matrix = group.pivot(index=var_names[2], columns=var_names[3], values='RMSE')
        # set figure
        fig, ax = plt.subplots(figsize=figsize)
        # get values and indices and columns
        values = matrix.iloc[::-1].values
        indices = matrix.index.to_list()[::-1]
        columns = matrix.columns.to_list()
        # plot and set colorbar
        im = plt.imshow(values, cmap="Reds", vmin=0.0, vmax=vmax)
        set_colorbar(im, aspect=10, tick_min=0.0, tick_max=1.0, round=False, shrink=0.8, ticklabelsize="x-small")
        # mark best-fit point
        best_fit_value = np.min(values)
        best_index = np.where(values==best_fit_value)[0][0]
        best_column = np.where(values==best_fit_value)[1][0]
        ax.scatter(best_column, best_index, marker="*", s=18, c="yellow", edgecolor="k", linewidth=0.5)
        # tweak labels
        plt.xlabel(var4, fontsize="x-small", labelpad=1)
        plt.ylabel(var3, fontsize="x-small", labelpad=1)
        xticks, xticklabels = reset_ticklabel_interval(columns, 2)
        yticks, yticklabels = reset_ticklabel_interval(indices, 2)
        xticklabels = np.array(xticklabels).astype(int)
        yticklabels = np.array(yticklabels).astype(int)
        ax.set_xticks(xticks, labels=xticklabels)
        ax.set_yticks(yticks, labels=yticklabels)
        ax.tick_params(axis='both', pad=1)
        plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor", fontsize="xx-small")
        plt.setp(ax.get_yticklabels(), rotation=45, ha="right", rotation_mode="anchor", fontsize="xx-small")
        # set title
        plot_title = f"{var1} = {levels[0]:.0f} spikes/s\n{var2} = {levels[1]:.0f} spikes/s"
        plt.title(plot_title, fontsize="x-small")
        # save file
        plt.tight_layout(pad=0.5)
        file_suffix = suffix + f"_var1={levels[0]:.0f}_var2={levels[1]:.0f}"
        plt.savefig(os.path.join(spath, file_name + file_suffix) + ".png", dpi=400)
        plt.savefig(os.path.join(spath, file_name + file_suffix) + ".eps", dpi=400)
        plt.close()

def plotctypestim(
    xs,
    ys,
    target,
    ctypes,
    colors,
    err_data=None,
    sig_data=None,
    xlims=None,
    ylims=(-0.1, 2.1),
    pname="",
    figsize=(1.5, 2.5),
    normline=False,
    llabel="",
    spath="",
    inset_loc=None,
    inset_ctype=None,
    ys_sec=None,
    err_sec=None,
    sig_sec=None,
    ys_ter=None,
    err_ter=None,
    sig_ter=None,
    mark_significance=False,
    title=None,
    main_line_width=0.5,
    eline_width=0.5,
    inset_legend={},
    broken_axis=False,
    main_marker="o", # "o" or None
    legend_fontsize=5,
):
    """Plot results of cell-type-specific stimulation."""
    # Plot inset
    def plot_inset(ax_in, xs_in, ys_in, err_in, sig_in, errorbar=True, color="k", lw=0.5, elw=0.5, ms=0.5, ls="-", legend=""):
        # data
        if isinstance(xs_in, np.ndarray) and isinstance(ys_in, np.ndarray):
            yerr = err_in if errorbar else None
            axin.errorbar(
                xs_in, ys_in, yerr=yerr, color=color,
                linewidth=lw, elinewidth=elw, linestyle=ls, label=legend,
                capsize=eline_width, capthick=eline_width,
                )
        # significance
        ylims = ax_in.get_ylim()
        dy = (ylims[1] - ylims[0])/20
        if isinstance(sig_in, np.ndarray):
            pos = ys_in + err_in if errorbar else ys_in
            for i in range(len(sig_in)):
                if sig_in[i] <= 0.05:
                    ax_in.scatter(xs_in[i], pos[i]+dy, s=3, c=color, marker="$*$", linewidth=0.2)

    # Create figure
    fig, (ax, ax_top) = plt.subplots(2, 1, figsize=figsize)
    # fig, ax = plt.subplots(figsize=figsize)
    # Population labels
    pop_labels = []
    for i, x in enumerate(ctypes):
        if i == target:
            pop_labels.append(rf"$\bf{{{llabel}\ {x}}}$" + "\n" + r"$\bf{{(stimulated)}}$")
        else:
            pop_labels.append(f"{llabel} {x}")
    # Control zorder
    zorders = {"Exc": 6, "PV": 5, "SOM": 4, "VIP": 3}
    # Plot main lines (loop for cell types)
    for i in range(len(ys)):
        # main data
        linestyle = "-"
        # linestyle = "--" if i == target else "-"
        marker= "x" if i == target else main_marker
        markersize= 3 if i == target else 1.5
        yerr = err_data[i] if isinstance(err_data, np.ndarray) else None
        ax.errorbar(
            xs, ys[i], yerr=yerr, color=colors[i],
            linewidth=main_line_width, linestyle=linestyle,
            elinewidth=eline_width, capsize=eline_width, capthick=eline_width,
            marker=marker, markersize=markersize,
            label=pop_labels[i],
            zorder=zorders[ctypes[i]],
            )
        # inset
        if isinstance(inset_ctype, list) and ctypes[i] in inset_ctype and isinstance(inset_loc, list):
            # set inset axe
            inset_index = inset_ctype.index(ctypes[i])
            loc_ = inset_loc[inset_index]
            if isinstance(loc_, int):
                axin = inset_axes(ax, width="30%", height="30%", loc=loc_)
            elif isinstance(loc_, tuple):
                axin = inset_axes(ax, width="100%", height="100%", bbox_to_anchor=loc_, bbox_transform=ax.transAxes)
            else:
                axin = inset_axes(ax, width="30%", height="30%", loc=3)
            ys_sec_i = ys_sec[i] if isinstance(ys_sec, np.ndarray) else None
            ys_ter_i = ys_ter[i] if isinstance(ys_ter, np.ndarray) else None
            err_data_i = err_data[i] if isinstance(err_data, np.ndarray) else None
            err_sec_i = err_sec[i] if isinstance(err_sec, np.ndarray) else None
            err_ter_i = err_ter[i] if isinstance(err_ter, np.ndarray) else None
            sig_data_i = sig_data[i] if isinstance(sig_data, np.ndarray) and mark_significance else None
            sig_sec_i = sig_sec[i] if isinstance(sig_sec, np.ndarray) and mark_significance else None
            sig_ter_i = sig_ter[i] if isinstance(sig_ter, np.ndarray) and mark_significance else None
            plot_inset(axin, xs, ys[i], err_in=err_data_i, sig_in=sig_data_i, color=colors[i], legend=inset_legend[inset_index]["pri"])
            plot_inset(axin, xs, ys_sec_i, err_in=err_sec_i, sig_in=sig_sec_i, errorbar=False, color=colors[i], ls=":", legend=inset_legend[inset_index]["sec"])
            plot_inset(axin, xs, ys_ter_i, err_in=err_ter_i, sig_in=sig_ter_i, errorbar=False, color=colors[i], ls="--", legend=inset_legend[inset_index]["ter"])
            axin.legend(loc="best", bbox_to_anchor=(0.0, 0.9, 1.0, 0.1), fontsize=4, frameon=False)
            plt.setp(axin.spines.values(), lw=0.5)
            axin.tick_params(axis='both', which='major', labelsize=4, width=0.5, pad=1)
            axin.yaxis.tick_right()
            axin.yaxis.set_label_position("right")
    # Plot normline
    if normline:
        ax.hlines(1, xs[0], xs[-1], colors=["k"], linestyles="dotted", linewidths=0.75)
    # Title (if given)
    if isinstance(title, str):
        ax.set_title(title, pad=47, fontsize="x-small")
    # Legend
    ax.legend(frameon=False, fontsize=legend_fontsize, bbox_to_anchor=[0.5, 1.25], loc='center')
    # Set xlims
    if isinstance(xlims, tuple):
        ax.set_xlim(xlims)
    else:
        x_span = xs[-1] - xs[0]
        ax.set_xlim(xs[0]-0.25*x_span, xs[-1]+0.25*x_span)
    # Set ylims
    if isinstance(ylims, tuple):
        ax.set_ylim(ylims)
    else:
        auto_ylims = ax.get_ylim()
        y_span = max(1-auto_ylims[0], auto_ylims[1]-1, 0.55)
        ax.set_ylim((1-y_span, 1+y_span))
    # Tweak axes
    ax.set_xlabel("$r_\mathrm{stim}$ (spikes/s)", fontsize="x-small", labelpad=2)
    ax.set_ylabel("$r_\mathrm{norm}$", fontsize="x-small", labelpad=2)
    ax.tick_params(axis="both", labelsize="x-small")
    set_frame_invisible(ax)
    ax.set_position([0.3, 0.15, 0.6, 0.6])
    ax.xaxis.set_major_locator(ticker.MultipleLocator(xs[-1]/2))
    ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
    ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%0.1f'))
    # Broken axis
    if broken_axis and np.max(ys) >= ax.get_ylim()[1]:
        print(f"plotctypestim(): Setting broken axis for target={target}")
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
        ax.legend(frameon=False, fontsize=legend_fontsize, bbox_to_anchor=[0.5, 1.4], loc='center')
        # new position for top plot
        ax_top.set_position([bbox.x0, bbox.y1-bbox.height*(ax_top_span-gap), bbox.width, bbox.height*ax_top_span])
        # xlims and ylims for top plot
        ax_top.set_xlim((ax.get_xlim()[0], ax.get_xlim()[1]))
        ax_top.set_xticks([])
        # do top plot
        for i in range(len(ys)):
            linestyle = "-"
            # linestyle = "--" if i == target else "-"
            yerr = err_data[i] if isinstance(err_data, np.ndarray) else None
            ax_top.errorbar(
                xs, ys[i], yerr=yerr, color=colors[i], marker="o", markersize=1.0,
                linewidth=main_line_width, linestyle=linestyle,
                elinewidth=eline_width, capsize=eline_width, capthick=eline_width
            )
        ax_top.set_ylim(bottom=new_main_top)
        ax_top.tick_params(axis="y", labelsize="x-small")
        # slants
        d = .5  # proportion of vertical to horizontal extent of the slanted line
        kwargs = dict(marker=[(-1, -d), (1, d)], markersize=8,
              linestyle="none", color='k', mec='k', mew=1, clip_on=False)
        ax_top.plot([0], [0], transform=ax_top.transAxes, **kwargs)
        ax.plot([0], [1], transform=ax.transAxes, **kwargs)
        set_frame_invisible(ax_top, sides=["top", "bottom", "right"])
    else:
        ax_top.set_axis_off()
    # Save
    pname = os.path.join(spath, f"{pname}")
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()


def plotthlatency(
    xs,
    ys,
    labels,
    colors,
    spath="",
    suffix="",
    xlims=(0.0, 40.0),
    ylims=(0.0, 0.4),
    lw=1,
    figsize=(2, 1.5),
    alpha=1.0,
    lstyles=None,
    smwindow=10,
    smorder=3,
    normalize=True,
    plabel="",
):
    """Plot spike latency data cortical excitatory neurons in response to thalamic stimulation."""
    ys = ys.astype(float)
    if normalize:
        for i in range(len(ys)):
            ys[i] = ys[i] / ys[i].sum()
    ys = savgol_filter(ys, smwindow, smorder)
    fig, ax = plt.subplots(figsize=figsize)
    lstyles = ["-", "-", "-", "--"] if lstyles is None else lstyles
    for i, label in enumerate(labels):
        plt.plot(
            xs,
            ys[i],
            color=colors[i],
            linewidth=lw,
            label=label.replace("L23", "L2/3"),
            zorder=len(labels) - i,
            alpha=alpha,
            linestyle=lstyles[i],
        )
    plt.xlabel("Mean spike latency (ms)", fontsize="small")
    plt.ylabel("Fraction", fontsize="small")
    plt.xlim(xlims)
    plt.ylim(ylims)
    ax.tick_params(axis="both", labelsize="x-small")
    plt.legend(fontsize="xx-small", frameon=False)
    plt.tight_layout()
    pname = os.path.join(spath, "th-latency" + suffix)
    plt.figtext(0.0, 1.0, plabel, ha="left", va="top")
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()


def plotpsthlayer(
    xs,
    ys,
    pop_names,
    pop_lyrs,
    colors,
    cri_df=None,
    suffix="",
    ys_high=None,
    ys_low=None,
    lw=1,
    shade_alpha=0.2,
    plabel="",
    xlims=(-2.0, 42.0),
    ylims=(-20.0, 380.0),
    figsize=(1.5, 4),
    spath="",
    use_filter=True,
    filter_window=10,
    filter_order=4,
    plot_vpm=False,
):
    """Plot cell-type-specific peristimulus time histogram (PSTH) of different cortical layers, in response to thalamic stimulation."""
    # Set figure
    fig, axs = plt.subplots(4, 1, figsize=figsize)
    for i, pop_name in enumerate(pop_names):
        color, lyr_idx = colors[i], pop_lyrs[i]
        pop_label = label_replace(pop_name)
        ax = axs[lyr_idx]
        ys_i = savgol_filter(ys[i], filter_window, filter_order) if use_filter else ys[i]
        ax.plot(xs, ys_i, color=color, linewidth=lw, label=pop_label, zorder=13 - i)
        legend = ax.legend(fontsize=4.5, frameon=False, loc="upper right")
        ax.set_ylabel("Spikes/s", fontsize="x-small", labelpad=1)
        ax.tick_params(axis="both", labelsize="xx-small")
        set_frame_invisible(ax)
        # X and Y limits
        ax.set_xlim(xlims)
        ax.set_ylim(ylims)
        # Mark criteria
        try:
            if "VIP" not in cri_df["subtype"][i]:
                cri_x, cri_y = cri_df["time"][i], cri_df["fr"][i]
                ax.scatter(
                    cri_x, cri_y, s=6, c=color, marker="x", linewidth=lw, zorder=13
                )
        except:
            print("plotpsthlayer(): scatter cri_df failed!")
        # Shaded area
        try:
            ax.fill_between(
                xs,
                ys_high[i],
                ys_low[i],
                color=color,
                alpha=shade_alpha,
                linewidth=0,
                zorder=1,
            )
        except:
            pass
        # VPM course
        if plot_vpm:
            vpm_data = pd.read_csv("./biology/vpm/vpm.csv").values
            ax.plot(
                vpm_data[:, 0],
                vpm_data[:, 1],
                color="gray",
                alpha=0.3,
                linewidth=lw,
                zorder=0,
            )
    plt.xlabel("Time from\nstimulus onset (ms)", fontsize="x-small", labelpad=1)
    plt.figtext(0.0, 1.0, plabel, ha="left", va="top")
    plt.tight_layout(pad=0.5)
    file_name = os.path.join(spath, "psth{}".format(suffix))
    plt.savefig(file_name + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(file_name + ".eps", dpi=400)
    plt.close()


def plotpsthgrand(
    xs,
    ys,
    colors,
    names,
    cri_df=None,
    figsize=(2, 2.5),
    xlims=(-10.0, 40.0),
    ylims=(-10.0, 200.0),
    lw=1.2,
    suffix="",
    spath="",
    plabel="",
    smwindow=10,
    smorder=3,
):
    """Plot cross-layer average cell-type-specific peristimulus time histogram (PSTH), in response to thalamic stimulation."""
    fig, axs = plt.subplots(1, 1, figsize=figsize)
    for i, y in enumerate(ys):
        y_i = savgol_filter(y, smwindow, smorder)
        axs.plot(xs, y_i, color=colors[i], linewidth=lw, label=names[i])
        axs.tick_params(axis="both", labelsize="x-small")
        # Mark criteria
        try:
            if "VIP" not in cri_df["subtype"][i]:
                cri_x, cri_y = cri_df["time"][i], cri_df["fr"][i]
                axs.scatter(
                    cri_x, cri_y, s=12, c=colors[i], marker="x", linewidth=lw, zorder=3
                )
        except:
            pass
    if isinstance(xlims, tuple):
        plt.xlim(xlims)
    if isinstance(ylims, tuple):
        plt.ylim(ylims)
    plt.xlabel("Time from\nstimulus onset (ms)", fontsize="small")
    plt.ylabel("Spikes/s", fontsize="small")
    plt.figtext(0.0, 1.0, plabel, ha="left", va="top")
    plt.legend(fontsize="xx-small", frameon=False)
    plt.tight_layout()
    pname = os.path.join(spath, "psth_grand{}".format(suffix))
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()


def plotgrid(
    data,
    sources,
    targets,
    variable,
    bounds=(-1, 1),
    anno_exclude=0.0,
    anno_abs_thr=0.0,
    anno_round=0,
    anno_size=5,
    cmap="RdBu",
    cmap_light_factor=0.0,
    figsize=(3.3, 3.3),
    alpha=0.5,
    cbar_shrink=0.65,
    layers=None,
    layer_pos=None,
    spath="",
    pname="grid",
    stds=None,
    plabel="",
    tight=True,
    cbar_fmt=None,
    dpi=400,
    lw=0.5,
    logscale=False,
    plot_pad=0.2,
    flags=None,
):
    """Plot heatmaps according to input."""
    layers = ["L2/3", "L4", "L5", "L6"] if layers is None else layers
    layer_pos = [2.0, 5.5, 8.5, 11.5] if layer_pos is None else layer_pos

    plt.figure(figsize=figsize)

    # Plot heatmap
    if logscale:
        norm = mplcolors.LogNorm(bounds[0], bounds[1])
    else:
        norm = mplcolors.Normalize(bounds[0], bounds[1])
    if isinstance(cmap, str):
        cmap_ = mpl.colormaps[cmap]
    elif isinstance(cmap, mplcolors.Colormap):
        cmap_ = cmap
    else:
        cmap_ = mpl.colormaps["binary"]
    # lighten the colormap with a factor between 0 (no change) and 1 (white)
    if cmap_light_factor > 0 and cmap_light_factor < 1:
        arr = cmap_(np.linspace(0, 1, 256))
        arr += (np.ones(arr.shape) - arr) * cmap_light_factor
        cmap_ = ListedColormap(arr)
    cmap_.set_bad(color="white")
    cx = plt.imshow(
        data,
        interpolation="none",
        cmap=cmap_,
        extent=[0, len(data[0]), 0, len(data)],
        norm=norm,
        alpha=alpha,
    )
    set_frame_width(plt.gca(), lw)

    # Colorbar
    formatter = None if cbar_fmt is None else FuncFormatter(cbar_fmt)
    cbar = plt.colorbar(cx, shrink=cbar_shrink, format=formatter)
    cbar.ax.tick_params(labelsize="xx-small")
    cbar.outline.set_linewidth(lw)

    # Set colorbar label
    if isinstance(variable, str):
        cbar.set_label(variable, rotation=270, labelpad=8, fontsize="small")

    # Annotation filter flags
    if isinstance(flags, str):
        tmp = np.loadtxt(flags, delimiter=",")
        flags = np.full(data.shape, 0)
        flags[:tmp.shape[0], :tmp.shape[1]] = tmp
    elif isinstance(flags, np.ndarray):
        pass
    else:
        flags = np.full(data.shape, 0)

    # Add annotation text
    for i in range(len(data)):
        for j in range(len(data[0])):
            value = data[i, j]
            weight = "regular"
            # Filtering
            if np.isnan(value) or np.abs(value) < anno_abs_thr or value == anno_exclude:
                continue
            # Set text
            text = get_rounded_str(value, level=anno_round)
            ## Mark flags with *
            try:
                if flags[i, j] == 1:
                    text += "*"
                elif flags[i, j] == 2:
                    text += "**"
            except:
                pass
            ## Standard deviations
            try:
                std = get_rounded_str(stds[i, j], level=anno_round)
                text += f"\n({std})"
            except:
                pass
            # Add text
            plt.text(
                j + 0.5,
                len(data) - i - 0.5,
                text,
                fontsize=anno_size,
                ha="center",
                va="center",
                weight=weight,
            )

    # Set axis
    ax = plt.gca()
    ax.xaxis.set_ticks_position("top")

    # Set lines
    plt.vlines([4, 7, 10, 13], 0, ax.get_ylim()[1], color="k", lw=lw)
    plt.hlines([3, 6, 9], 0, ax.get_xlim()[1], color="k", lw=lw)

    # Labeling
    ## Presynaptic and postsynaptic
    plt.text(
        0.5,
        1.22,
        "Presynaptic",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize="small",
    )
    plt.text(
        -0.2,
        0.5,
        "Postsynaptic",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize="small",
        rotation=90,
    )

    ## Layers
    space = 1.8
    llp = layer_pos
    for i in range(len(llp)):
        # X-axis
        plt.text(
            llp[i],
            plt.ylim()[1] + space,
            layers[i],
            ha="center",
            va="center",
            fontsize="small",
        )
        # Y-axis
        plt.text(
            -space,
            plt.ylim()[1] - llp[i],
            layers[i],
            ha="center",
            va="center",
            fontsize="small",
            rotation=90,
        )

    ## Populations
    plt.xticks(np.arange(0.5, len(data[0]), 1.0), sources)
    plt.gca().tick_params(pad=0)
    plt.yticks(np.arange(0.5, len(data), 1.0), targets)
    plt.setp(
        ax.get_xticklabels(),
        rotation=30,
        ha="left",
        rotation_mode="anchor",
        fontsize="xx-small",
    )
    plt.setp(
        ax.get_yticklabels(),
        rotation=30,
        ha="right",
        rotation_mode="anchor",
        fontsize="xx-small",
    )

    # Save
    pname = os.path.join(spath, pname)
    if tight:
        plt.tight_layout(pad=plot_pad)
    plt.figtext(0.0, 0.95, plabel, ha="left", va="top")
    plt.savefig(pname + ".png", dpi=dpi)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=dpi)
    plt.close()


def plotraster(data, gids, ylabels, colors, figsize=(2, 1.5), ftag="", suffix="", spath="", s=5, pad=0.5):
    """Create raster plot."""
    gids_ = abs(np.asarray(gids) - gids[-1][-1]) + 1
    label_pos = [
        (gids_[0, 0] + gids_[3, 1]) / 2,
        (gids_[4, 0] + gids_[6, 1]) / 2,
        (gids_[7, 0] + gids_[9, 1]) / 2,
        (gids_[10, 0] + gids_[12, 1]) / 2,
    ]
    fig, ax = plt.subplots(figsize=figsize)
    for i, tmp in enumerate(data):
        if len(tmp) > 0:
            times = tmp[:, 1]
            pos = np.abs(tmp[:, 0] - gids[-1, -1]) + 1
            plt.scatter(times, pos, marker=".", color=colors[i], s=s, lw=0)
    ax.set_xlabel("Time (ms)", fontsize="xx-small", labelpad=1.0)
    set_legend(
        ["Exc", "PV", "SOM", "VIP"], colors[:4], fontsize=5, ncol=4, y=1.2, s=4
    )
    # set top and right frames invisible
    set_frame_invisible(ax)
    plt.xticks(fontsize="xx-small")
    plt.yticks(label_pos, ylabels, rotation=10, fontsize="xx-small")
    ax.set_position([0.15, 0.22, 0.8, 0.6])
    # plt.tight_layout(pad=pad)
    pname = os.path.join(spath, f"plotraster{suffix}")
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()


def plotfr(
    df_in,
    colors,
    dkey="fr_data_mu",
    dekey="fr_data_se",
    ckey="fr_cri_mu",
    cekey="fr_cri_se",
    figsize=(2, 1.5),
    spath="",
    suffix="",
    xlims=None,
    ylims=None,
    ytick_interval=10.0
):
    """Plot population firing rates of cortical neurons (mean)."""
    # Preparation
    df_num = pd.concat([df_in[["layer", "subtype"]], df_in.select_dtypes(include=["number"])], axis=1)
    df = df_num.groupby(["layer", "subtype"]).mean().reset_index()
    fig, ax = plt.subplots(figsize=figsize)
    xs = list(range(len(df[dkey].values)))
    if not isinstance(xlims, tuple):
        xlims = (-0.5, 12.5)
    if not isinstance(ylims, tuple):
        ylims = (-1.0, 51.0)

    # Plot data (bar)
    # (error: average error across simulations)
    hs_d = df[dkey].values
    errs_d = df[dekey].values
    for x, y, err, color in zip(xs, hs_d, errs_d, colors):
        ax.bar(x, y, color=color, edgecolor="none", width=0.7)
        ax.errorbar(x, y, err, color=color, lw=0.6, mew=0.6, capsize=1.5, marker="")

    # Mark criteria and calculate percentage deviation
    if isinstance(ckey, str) and isinstance(cekey, str):
        # mark criteria (cross)
        hs_c = df[ckey].values
        errs_c = df[cekey].values
        for x, y, err in zip(xs, hs_c, errs_c):
            ax.errorbar(
                x, y, err, color="k", marker="x", lw=0.5, ms=3, mew=0.5, capsize=1
            )
        # percentage deviation
        ps = (df[dkey].values / df[ckey].values).round(4)
        xlabels = df["subtype"].values
        np.savetxt(
            os.path.join(spath, "fr_dev.txt"),
            np.concatenate(([xlabels], [ps]), axis=0),
            fmt="%s",
            delimiter=",",
        )

    # Tweak xticks and yticks
    plt.xticks(ticks=[])
    if isinstance(ytick_interval, float):
        plt.yticks(ticks=np.arange(0.0, ylims[1], ytick_interval), fontsize="xx-small")
    else:
        plt.yticks(fontsize="xx-small")

    mark_layers(plt.gca(), [-0.5, 3.5, 6.5, 9.5, 12.5])
    legend_cell_type(plt.gca(), ["Exc", "PV", "SOM", "VIP"], colors)

    # Tweak plot and save
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    plt.ylabel("spikes/s", fontsize="x-small")
    plt.xlim(xlims)
    plt.ylim(ylims)
    plt.gca().set_position([0.23, 0.1, 0.7, 0.7])
    # plt.tight_layout(pad=0.8)
    pname = os.path.join(spath, "fr" + suffix)
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()

def plot_fr_median(
    df_in,
    colors,
    figsize=(2, 1.5),
    spath="",
    suffix="",
    xlims=None,
    ylims=None,
    bw=0.12,
    lw=0.5,
    ytick_interval=20.0
):
    """Plot population firing rates of cortical neurons (median)."""
    # Preparation
    df = df_in
    # df_num = pd.concat([df_in[["layer", "subtype"]], df_in.select_dtypes(include=["number"])], axis=1)
    # df = df_num.groupby(["layer", "subtype"]).mean().reset_index()
    fig, ax = plt.subplots(figsize=figsize)
    xs = list(range(len(df)))
    if not isinstance(xlims, tuple):
        xlims = (-0.5, 12.5)
    if not isinstance(ylims, tuple):
        ylims = (-1.0, 51.0)

    # Plot data and criteria
    data_median = df["fr_data_median"].values
    data_25 = df["fr_data_25"].values
    data_75 = df["fr_data_75"].values
    cri_median = df["fr_cri_median"].values
    cri_25 = df["fr_cri_25"].values
    cri_75 = df["fr_cri_75"].values
    for i, (x, color) in enumerate(zip(xs, colors)):
        # criteria
        ax.plot([x, x+2*bw], [cri_median[i]]*2, '-', color="k", linewidth=lw)
        rect_cri = patches.Rectangle((x, cri_25[i]), bw*2, cri_75[i]-cri_25[i], linewidth=lw, edgecolor='k', facecolor='none')
        ax.add_patch(rect_cri)
        # data
        # median
        ax.plot([x-2*bw, x], [data_median[i]]*2, "-", color=color, linewidth=lw)
        # Q1, Q3
        rect_data = patches.Rectangle((x-bw*2, data_25[i]), bw*2, data_75[i]-data_25[i], linewidth=lw, edgecolor=color, facecolor='none')
        ax.add_patch(rect_data)
        # Q0, Q4 (whisker)
        if "fr_data_max" in df and "fr_data_min" in df:
            # vertical
            ax.plot([x-bw, x-bw], [data_75[i], df["fr_data_max"].values[i]], "-", color=color, linewidth=lw)
            ax.plot([x-bw, x-bw], [df["fr_data_min"].values[i], data_25[i]], "-", color=color, linewidth=lw)
            # horizontal
            ax.plot([x-1.5*bw, x-0.5*bw], [df["fr_data_max"].values[i], df["fr_data_max"].values[i]], "-", color=color, linewidth=lw)
            ax.plot([x-1.5*bw, x-0.5*bw], [df["fr_data_min"].values[i], df["fr_data_min"].values[i]], "-", color=color, linewidth=lw)

    # Handle ticks and tick labels
    plt.xticks(ticks=[])
    plt.yticks(ticks=np.arange(0.0, ylims[1], ytick_interval), fontsize="xx-small")

    # Set limits
    plt.xlim(xlims)
    plt.ylim(ylims)

    # Mark layers
    height = ylims[1]-ylims[0]
    ax.add_patch(patches.Rectangle((xlims[0], ylims[0]), 4.0, height, color="lightgray", zorder=0))
    ax.add_patch(patches.Rectangle((6.5, ylims[0]), 3.0, height, color="lightgray", zorder=0))
    padding = 2
    plt.text(1.5, ylims[1]+padding, "L2/3", ha="center", fontsize="xx-small")
    plt.text(5.0, ylims[1]+padding, "L4", ha="center", fontsize="xx-small")
    plt.text(8.0, ylims[1]+padding, "L5", ha="center", fontsize="xx-small")
    plt.text(11.0, ylims[1]+padding, "L6", ha="center", fontsize="xx-small")

    # Label cell types
    labels = ["Exc", "PV", "SOM", "VIP", "Exp"]
    colors_ctype = colors[:4].tolist() + ["k"]
    for i in range(5):
        plt.scatter([], [], marker='s', facecolors="none", s=4, label=labels[i], color=colors_ctype[i], linewidth=0.6)
    plt.legend(loc="upper left", ncol=1, fontsize=4, frameon=False)

    # Tweak plot and save
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    plt.ylabel("spikes/s", fontsize="x-small")
    plt.title("Neuronal firing rate", fontsize="x-small", pad=10)
    plt.tight_layout(pad=0.8)
    pname = os.path.join(spath, "fr_median{}".format(suffix))
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()

def plotai(
    ys,
    errs,
    subject,
    title="",
    criteria=None,
    figsize=(1.25, 1.5),
    spath="",
    suffix="",
    xlabels=None,
    lw=0.6,
    bw=0.5,
    capsize=1.0
):
    """Plot asynchronous irregular activity measures (pairwise correlation or CV ISI) of cortical layers."""
    xlabels = ["L2/3", "L4", "L5", "L6"] if xlabels is None else xlabels
    fig, ax = plt.subplots(1, figsize=figsize)
    # AI data
    xs = list(range(len(ys)))
    plt.bar(xs, ys, width=bw, color="k", edgecolor="none")
    plt.errorbar(
        xs, ys, errs, color="k", lw=lw, mew=lw, capsize=capsize, marker="", fmt="none"
    )
    plt.xticks(ticks=xs, labels=xlabels, fontsize="xx-small")
    plt.yticks(fontsize="xx-small")
    for tick in ax.xaxis.get_major_ticks():
        tick.tick1line.set_visible(False)
        tick.tick2line.set_visible(False)
    try:
        for cri, text in criteria:
            ax.axhline(y=cri, c="k", linestyle="dotted", lw=0.7)
            ax.text(x=ax.get_xlim()[1]+0.1, y=cri, s=text, va="center", fontsize=4)
    except:
        print("plotai(): No criteria data.")
    # Settings and save
    if subject == "corr":
        title = "Pairwise spike\ncount correlation"
        ax.set_ylim((-0.0002, 0.0102))
        ax.yaxis.set_major_locator(ticker.MultipleLocator(0.005))
        ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%0.3f'))
    elif subject == "cvisi":
        title = "CV ISI"
        ax.set_ylim((-0.02, 1.27))
        ax.yaxis.set_major_locator(ticker.MultipleLocator(0.25))
        ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%0.2f'))
    ax.set_title(title, fontsize="x-small")
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.tick_params(axis="x", which="major", pad=0.1)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right", rotation_mode="anchor")
    # plt.setp(ax.get_yticklabels(), rotation=30, ha="right", rotation_mode="anchor")
    plt.tight_layout(pad=0.5)
    pname = os.path.join(spath, "{}{}".format(subject, suffix))
    plt.savefig(pname + ".png", dpi=400)
    if EPS_ON:
        plt.savefig(pname + ".eps", dpi=400)
    plt.close()


def set_frame_width(ax, lw):
    """Set plot frame width."""
    for axis in ["top", "bottom", "left", "right"]:
        ax.spines[axis].set_linewidth(lw)


def label_replace(label_in):
    """Replace layer label strings with a newer version."""
    label_out = copy.deepcopy(label_in)
    if isinstance(label_out, str):
        label_out = label_out.replace("L23_", "L2/3 ")
        label_out = label_out.replace("L4_", "L4 ")
        label_out = label_out.replace("L5_", "L5 ")
        label_out = label_out.replace("L6_", "L6 ")
    return label_out


def get_rounded_str(value, level=0):
    """Return a string for the given value and rounding level.
    <0: in %
    0: in integer
    1~4: in decimal
    others: default.
    """
    if level < 0:
        text = (
            "{:.1f}".format(value * 100)
            if value >= 0.001
            else "{:.2f}".format(value * 100)
        )
    elif level == 0:
        text = "{:.0f}".format(value)
    elif level == 1:
        text = "{:.1f}".format(value)
    elif level == 2:
        text = "{:.2f}".format(value)
    elif level == 3:
        text = "{:.3f}".format(value)
    elif level == 4:
        text = "{:.4f}".format(value)
    else:
        text = "{}".format(value)
    return text


def set_legend(labels, colors, marker=None, fontsize=30, ncol=2, y=1.2, s=200):
    for i in range(4):
        plt.scatter([], [], marker=marker, s=s, label=labels[i], color=colors[i])
    plt.legend(
        loc="upper center",
        ncol=ncol,
        bbox_to_anchor=(0.5, y),
        fontsize=fontsize,
        frameon=False,
    )


def set_frame_invisible(ax_in, sides=["right", "top"]):
    for side in sides:
        ax_in.spines[side].set_visible(False)
