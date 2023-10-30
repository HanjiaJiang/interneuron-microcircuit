import os
import glob

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter


def plotthlatency(
    xs,
    ys,
    labels,
    colors,
    spath="",
    suffix="",
    xlims=(0.0, 40.0),
    ylims=(0.0, 0.2),
    lw=1,
    figsize=(2, 1.5),
    alpha=1.0,
    lstyles=None,
    smwindow=10,
    smorder=3,
):
    #     ys = savgol_filter(ys, smwindow, smorder)
    fig, ax = plt.subplots(figsize=figsize)
    lstyles = ["-", "-", "-", "--"] if lstyles is None else lstyles
    for i, label in enumerate(labels):
        plt.plot(
            xs[i],
            ys[i],
            color=colors[i],
            linewidth=lw,
            label=label,
            zorder=len(labels) - i,
            alpha=alpha,
            linestyle=lstyles[i],
        )
    plt.xlabel("Mean spike latency (ms)", fontsize="small")
    plt.ylabel("Fraction", fontsize="small")
    plt.xlim(xlims)
    plt.ylim(ylims)
    plt.legend(frameon=False, fontsize="xx-small")
    plt.figtext(0.0, 1.0, "C", ha="left", va="top")
    ax.tick_params(axis="both", labelsize="x-small")
    plt.tight_layout()
    pname = os.path.join(spath, "th-latency_" + suffix)
    plt.savefig(pname + ".tif", dpi=300)
    plt.close()


df = pd.DataFrame()
colors = ["#FFAABB", "#77AADD", "black"]

# Obtain data
fn_list = glob.glob("latency*.csv")
fn_list.sort()
print(fn_list)

xs, ys = [], []

for i, fn in enumerate(fn_list):
    data = np.loadtxt(fn, delimiter=",")
    layer = fn.split("latency_")[1].split(".csv")[0]
    layer = "L2/3" if layer == "L23" else layer
    df_i = pd.DataFrame(
        dict(time=data[:, 0], fraction=data[:, 1], layer=[layer] * len(data))
    )
    df = pd.concat((df, df_i), ignore_index=True)
    print(df_i[:10])

    xs.append(data[:, 0])
    ys.append(data[:, 1])

# record peaks to file
t_peak_l23 = xs[0][xs[0] < 19][
    np.argmax(ys[0][xs[0] < 19])
]  # take data before 19 ms, for the 1st peak
t_peak_l4 = xs[1][np.argmax(ys[1])]
t_peak_l5 = xs[2][np.argmax(ys[2])]
with open("biology_latency-peaks.csv", "w") as f:
    f.write("L2/3,L4,L5\n")
    f.write(f"{t_peak_l23},{t_peak_l4},{t_peak_l5}\n")
    f.write(f"{ys[0].max()},{ys[1].max()},{ys[2].max()}\n")

# make plot
plotthlatency(xs, ys, ["L2/3", "L4", "L5"], colors, suffix="exp")
