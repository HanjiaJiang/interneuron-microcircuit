import os
import copy
import time
import pickle
import inspect

import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats, interpolate, signal, fftpack
import matplotlib
import matplotlib.pyplot as plt

from .tools import *


class Vm:
    def __init__(self, main):
        """Analyze Vm results."""
        self.main = main
        self.vmcorr = None

    def plotvm(
        self,
        df,
        pops=[0, 1, 2, 3],
        ylim=(-80.0, -40.0),
        plotn=4,
        figsize=(10, 10),
        t_len=200.0,
    ):
        t0 = time.time()
        # t_min = df.time.min()
        fig, axs = plt.subplots(plotn, 1, figsize=figsize, sharex=True, sharey=True)
        ts = None
        for pop in pops:
            if pop >= plotn:
                continue
            df_pop = df[df.population == pop]
            if len(df_pop) == 0:
                continue
            arr = []
            for id in sorted(list(set(df_pop.id))):
                arr.append(
                    df_pop[(df_pop.id == id) & (df_pop.time <= 2 * t_len)]["Vm"].values
                )
                if ts is None:
                    ts = df_pop[(df_pop.id == id) & (df_pop.time <= 2 * t_len)][
                        "time"
                    ].values
            axs[pop].plot(ts, np.array(arr).T, color=self.main.pdict["colors"][pop])
            axs[pop].set_ylim(ylim)
            axs[pop].set_xlim((t_len, 2 * t_len))

        plt.tight_layout()
        plt.savefig(
            os.path.join(
                self.main.path,
                "{}{}.png".format(inspect.stack()[0][3], self.main.pdict["suffix"]),
            )
        )
        plt.close()

        print("plotvm() running time = {:.3f} s".format(time.time() - t0))

    def plotvmfft(
        self,
        df,
        ai,
        pops=[0, 1, 2, 3],
        figsize=(8, 6),
        xlim=(-1.0, 100.0),
        ylim=(-100.0, 50000.0),
    ):
        t0 = time.time()
        fig, axs = plt.subplots(1, 1, figsize=figsize)
        starts = np.arange(ai["start"], ai["end"], ai["len_seg"])
        ends = starts + ai["len_seg"]
        spectrum_all = []
        for pop in pops:
            spectrums = []
            df_pop = df[df.population == pop]
            if len(df_pop) == 0:
                continue
            for id in sorted(list(set(df_pop.id))):
                arr_tV = df_pop[df_pop.id == id][["time", "Vm"]].values
                for l, (start, end) in enumerate(zip(starts, ends)):
                    Vs_seg = arr_tV[(arr_tV[:, 0] >= start) & (arr_tV[:, 0] < end)][
                        :, 1
                    ]
                    spectrum_tmp = fftpack.fft(Vs_seg)
                    spectrums.append(np.abs(spectrum_tmp))
            freqs = np.linspace(
                0.0, 1 / (0.001 * self.main.sim_dict["rec_V_int"]), len(Vs_seg) + 1
            )
            # print(freqs)
            spectrum_mean = np.mean(np.array(spectrums), axis=0)
            spectrum_all.append(spectrum_mean[1:])
            plt.plot(
                freqs[:-1],
                spectrum_mean,
                color=self.main.pdict["colors"][pop],
                label=self.main.rdict["results_pop"].subtype.values[pop],
            )
        plt.xlim(xlim)
        plt.ylim(ylim)
        # plt.ylim((-100., np.array(spectrum_all).max()+100.))
        plt.xlabel("Hz")
        plt.title("FFT")
        plt.legend(frameon=False)
        plt.tight_layout()
        plt.savefig(
            os.path.join(
                self.main.path,
                "{}{}.png".format(inspect.stack()[0][3], self.main.pdict["suffix"]),
            )
        )
        # plt.show()
        plt.close()
        print(
            "{}() running time = {:.3f} s".format(
                inspect.stack()[0][3], time.time() - t0
            )
        )

    def calc_vmcorr(self, df, start, end, pops=[0, 1, 2, 3], n_pair=10, range_dt=500.0):
        # get neuron ids of all target populations
        nid_lists = []
        for pop in pops:
            nid_lists.append(list(set(df[df.population == pop].id)))

        # time lags for correlogram
        vs_sample = df[df["id"] == 1]["time"].values
        len_half = len(vs_sample[(vs_sample >= start) & (vs_sample < end)])
        dts = np.arange(-len_half + 1, len_half) * self.main.sim_dict["rec_V_int"]
        # print('dts:')
        # print(len(dts), dts)

        # calculate and plot cross-correlation
        # self.vmcorr = {}
        subtypes = self.main.rdict["results_pop"].subtype.values
        lyrlabels = self.main.rdict["results_pop"]["layer"].values
        check = True
        for i in pops:
            pre_key = lyrlabels[i] + subtypes[i]
            # self.vmcorr[pre_key] = {}
            for j in pops:
                if len(nid_lists[i]) == 0 or len(nid_lists[j]) == 0:
                    continue
                post_key = lyrlabels[j] + subtypes[j]
                # self.vmcorr[pre_key][post_key] = {}
                # self.vmcorr[pre_key][post_key]['dts'] = dts
                # loop neuron pairs
                df_conn = pd.DataFrame(
                    {"dt": dts[(dts >= -range_dt) & (dts <= range_dt)]}
                )
                df_conn["source"] = pre_key
                df_conn["target"] = post_key
                # print('pre_key, post_key:')
                # print(pre_key, post_key)
                for k in range(n_pair):
                    id1, id2 = nid_lists[i][k], nid_lists[j][k + n_pair]
                    df1, df2 = df[df["id"] == id1], df[df["id"] == id2]
                    Vm1 = df1[(df1["time"] >= start) & (df1["time"] < end)]["Vm"].values
                    Vm2 = df2[(df2["time"] >= start) & (df2["time"] < end)]["Vm"].values
                    Vm1 = (Vm1 - Vm1.mean()) / Vm1.std()
                    Vm2 = (Vm2 - Vm2.mean()) / Vm2.std()
                    correls = signal.correlate(Vm1, Vm2) / len(Vm1)
                    df_conn[str(k)] = correls[(dts >= -range_dt) & (dts <= range_dt)]
                    # self.vmcorr[pre_key][post_key][str(k)] = correls

                if isinstance(self.vmcorr, pd.DataFrame):
                    self.vmcorr = pd.concat([self.vmcorr, df_conn], ignore_index=True)
                else:
                    self.vmcorr = copy.deepcopy(df_conn)
        self.main.rdict["results_vmc"] = copy.deepcopy(self.vmcorr)

    def do_Vm_corr(self, start, end, plots=["corr"]):
        df = self.main.df["voltmeter"]
        if "corr" in plots:
            self.calc_vmcorr(df, start, end)
            # Plot
            self.vmcorr["mean"] = self.vmcorr[list("0123456789")].mean(axis=1)
            print(self.vmcorr)
            fig, ax = plt.subplots(figsize=(10, 10))
            # set_sns_style(font_scale=0.75)
            g = sns.FacetGrid(
                self.vmcorr, col="source", row="target", margin_titles=True
            )
            g.map(sns.lineplot, "dt", "mean")
            plt.savefig(os.path.join(self.main.sim_dict["data_path"], "vmcorr.png"))

    def do_Vm(self, ai, plots=["corr"]):
        df = self.main.df["voltmeter"]
        if "vm" in plots:
            self.plotvm(df)
        if "corr" in plots:
            self.calc_vmcorr(df, ai)
            self.plotvmcorr(self.vmcorr["dts"], self.vmcorr["correls"])
        if "fft" in plots:
            self.plotvmfft(df, ai)
