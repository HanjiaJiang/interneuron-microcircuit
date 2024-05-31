import os
import json

import numpy as np
import matplotlib.pyplot as plt


class STP:
    """The main class to handle STP with."""

    def __init__(self, network, stp_path, spath):
        with open(stp_path, "r") as jf:
            self.stp_dict = json.load(jf)
        try:
            network.net_dict["stp_dict"] = self.stp_dict
        except:
            pass
        self.spath = spath
        self.plot_params()
        self.plot()

    def plot_params(self):
        self.colors = ["#009988", "#EE7733", "#AA4499"]
        self.legends = ["U", "F", "D"]
        self.EIset = ["E", "PV", "SOM", "VIP", "Eth"]
        self.EEset = ["L23_E", "L4_E", "L5_E", "L6_E"]

    def plot(self, figsize=(3.4, 3.4), rotation=30, w=0.25, ncol=3, anchor=(0.5, 1.25)):
        # loop each STP set
        EIshift = False
        # E to I
        names_ei, Us_ei, Fs_ei, Ds_ei = [], [], [], []
        for i, pre in enumerate(self.EIset):
            for j, post in enumerate(self.EIset):
                name, U, F, D = pre + r"$\rightarrow$" + post, 0.0, 0.0, 0.0
                try:
                    tmp = self.stp_dict[pre][post]
                    U, F, D = (
                        tmp["U"],
                        tmp["tau_fac"] / 1000.0,
                        tmp["tau_rec"] / 1000.0,
                    )
                except KeyError:
                    # get rid of E=>E if layer-specific
                    if pre == "E" and post == "E":
                        EIshift = True
                    continue
                names_ei.append(name.replace("_", "").replace("23", "2/3"))
                Us_ei.append(U)
                Fs_ei.append(F)
                Ds_ei.append(D)

        # E to E
        names_ee, Us_ee, Fs_ee, Ds_ee = [], [], [], []
        for i, pre in enumerate(self.EEset):
            for j, post in enumerate(self.EEset):
                name, U, F, D = pre + r"$\rightarrow$" + post, 0.0, 0.0, 0.0
                try:
                    tmp = self.stp_dict[pre][post]
                    U, F, D = (
                        tmp["U"],
                        tmp["tau_fac"] / 1000.0,
                        tmp["tau_rec"] / 1000.0,
                    )
                except KeyError:
                    continue
                names_ee.append(name.replace("_", " ").replace("23", "2/3"))
                Us_ee.append(U)
                Fs_ee.append(F)
                Ds_ee.append(D)

        # combine
        if EIshift is True:
            xs = [np.arange(len(names_ei)) + 1, np.arange(len(names_ee))]
        else:
            xs = [np.arange(len(names_ei)), np.arange(len(names_ee))]
        names = [names_ei, names_ee]
        Us, Fs, Ds = [Us_ei, Us_ee], [Fs_ei, Fs_ee], [Ds_ei, Ds_ee]

        # plot
        fig, ax = plt.subplots(2, 1, figsize=figsize, sharey=True)
        for i in range(2):
            # bar
            for j, (dx, params) in enumerate(zip([-w, 0.0, w], [Us, Fs, Ds])):
                ax[i].bar(xs[i] + dx, params[i], w, color=self.colors[j])

            # first y axis
            ax[i].set_ylabel("Probability", fontsize="x-small")
            ax[i].set_yticks([0, 0.5, 1.0])
            ax[i].set_yticklabels([0, 0.5, 1.0], fontsize="x-small")

            # second y axis
            secax = ax[i].secondary_yaxis(
                "right", functions=(lambda x: x * 1000.0, lambda x: x / 1000.0)
            )
            secax.set_ylabel("Time (ms)", fontsize="x-small", rotation=270)
            secax.set_yticks([0, 500, 1000])
            secax.set_yticklabels([0, 500, 1000], fontsize="x-small")
            set_frame_width(secax, 0.5)

            # x axis
            ax[i].set_xticks(xs[i])
            names_i = []
            for name in names[i]:
                if "Eth" in name:
                    names_i.append(name.replace("Eth", r"$\mathrm{Exc_{th}}$"))
                else:
                    names_i.append(name.replace("E", "Exc"))
            ax[i].set_xticklabels(names_i, rotation=rotation, fontsize=5)
            plt.setp(
                ax[i].get_xticklabels(),
                rotation=rotation,
                ha="right",
                rotation_mode="anchor",
            )

            # y limits
            ax[i].set_ylim(-0.05, 1.05)

            # set frame width
            set_frame_width(ax[i], 0.5)

            # tweak ticks
            ax[i].tick_params(axis='both', which='major', pad=1)

        # legend
        for i in range(3):
            ax[0].scatter(
                [],
                [],
                s=20,
                marker="s",
                label=self.legends[i],
                color=self.colors[i],
            )
        ax[0].legend(
            loc="upper center",
            ncol=ncol,
            bbox_to_anchor=anchor,
            frameon=False,
            fontsize="x-small",
        )
        # plt.figtext(0.0, 0.95, "B", ha="left", va="top")
        fig.tight_layout(pad=0.5)
        plt.savefig(os.path.join(self.spath, "stp.png"), dpi=400)
        plt.savefig(os.path.join(self.spath, "stp.eps"), dpi=400)
        plt.close()


def set_frame_width(ax, lw):
    for axis in ["top", "bottom", "left", "right"]:
        ax.spines[axis].set_linewidth(lw)


if __name__ == "__main__":
    stp = STP(None, "stp.json", "")
    print("STP parameters plotted to: stp.png")
