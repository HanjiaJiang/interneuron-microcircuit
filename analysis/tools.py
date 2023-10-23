import numpy as np

import seaborn as sns
import matplotlib
import matplotlib.pyplot as plt

default_fontsize = 20.0


def gen_segs(begin, end, seg_len):
    return list(
        zip(np.arange(begin, end, seg_len), np.arange(begin, end, seg_len) + seg_len)
    )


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


def set_frame_invisible(ax_in, all=False):
    ax_in.spines["right"].set_visible(False)
    ax_in.spines["top"].set_visible(False)
    if all:
        ax_in.spines["left"].set_visible(False)
        ax_in.spines["bottom"].set_visible(False)
