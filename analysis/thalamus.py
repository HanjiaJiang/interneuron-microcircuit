import os
import copy
import time
import pickle
import numpy as np
import pandas as pd
from scipy import stats, interpolate, signal, fftpack

import matplotlib.pyplot as plt

from .tools import *
import plots


class Thalamus:
    def __init__(self, main):
        """Analyze thalamus results."""
        self.main = main
        self.data = main.get_data()
        self.OKflag = False

    # New
    def calc_th(self, stims, bw=0.5, plot=False):
        if len(self.data) > 0 and len(stims) > 1:
            interval = stims[1] - stims[0]
            self.interval = interval
            self.segs = gen_segs(
                stims[0] - interval / 2, stims[-1] + interval / 2, interval
            )
            self.OKflag = True
            self.calc_psth(stims, bw=bw, plot=plot)
            self.calc_latency(stims, bw=bw, plot=plot)
            self.calc_psth_thalamus(stims, bw, plot=plot)
        else:
            print("class Thalamus: No thalamic input!")

    def calc_latency(self, stims, bw=1, roi=50.0, plot=False):
        if self.OKflag == False:
            return
        # Calculation
        interval, segs = self.interval, self.segs
        bins = np.arange(0.0, interval / 2 + bw, bw)
        hists_all = []
        for i, pop_name in enumerate(self.main.net_dict["populations"]):
            data_pop = self.data[i]
            cells_pop = np.array(list(set(data_pop[:, 0])))
            latencies_pop = []
            for j, (head, tail) in enumerate(segs):
                data_seg = data_pop[
                    (data_pop[:, 1] >= stims[j]) & (data_pop[:, 1] < stims[j] + roi)
                ]
                cells_seg = data_seg[:, 0]
                times_seg = data_seg[:, 1]
                latencies_seg = []
                for cell in cells_pop:
                    if cell in cells_seg:
                        latency = times_seg[(cells_seg == cell).argmax()] - stims[j]
                    else:
                        latency = np.nan
                    latencies_seg.append(latency)
                latencies_pop.append(latencies_seg)
            # Cross-segment average latencies of this population
            latencies = np.nanmean(latencies_pop, axis=0)
            # Into Histogram
            hist = np.histogram(latencies, bins=bins)[0]
            # Divide to get fraction
            hists_all.append(hist)
        # Record
        df = pd.DataFrame(
            data=np.array(hists_all).T,
            columns=self.main.net_dict["populations"],
            index=bins[:-1],
        )
        df["time"] = df.index.tolist()
        self.main.rdict["results_tha-lat"] = df
        # Calculate latency gap of sim. vs. exp.
        L23_peak_sim = df["time"].values[df["L23_Exc"].argmax()]
        L4_peak_sim = df["time"].values[df["L4_Exc"].argmax()]
        L5_peak_sim = df["time"].values[df["L5_Exc"].argmax()]
        df_exp_peaks = pd.read_csv("biology/biology_latency-peaks.csv").values[0]
        L23_peak_exp = df_exp_peaks[0]
        L4_peak_exp = df_exp_peaks[1]
        L5_peak_exp = df_exp_peaks[2]
        self.main.rdict["results_pop"]["th-latency_peak_gap"] = 0.0
        self.main.rdict["results_pop"]["th-latency_peak_gap"][0] = (
            L23_peak_sim - L23_peak_exp
        )
        self.main.rdict["results_pop"]["th-latency_peak_gap"][4] = (
            L4_peak_sim - L4_peak_exp
        )
        self.main.rdict["results_pop"]["th-latency_peak_gap"][7] = (
            L5_peak_sim - L5_peak_exp
        )
        # Plot
        if plot:
            plots.plotthlatency(
                df["time"].values,
                df[["L23_Exc", "L4_Exc", "L5_Exc", "L6_Exc"]].values.T,
                ["L2/3", "L4", "L5", "L6"],
                ["#FFAABB", "#77AADD", "black", "black"],
                spath=self.main.path,
                ylims=(0.0, 0.2),
                suffix="_stp" if self.main.has_stp else "_static"
            )

    def calc_psth_by_neuron(self, neurons, senders, times, stims, interval, bw, segs):
        times_pop = None
        sum_pop = []
        psth_pop = []
        for neuron in neurons:
            sum_neuron = None
            times_neuron = times[senders==neuron]
            senders_neuron = senders[senders==neuron]
            for j, (head, tail) in enumerate(segs):
                times_seg = times_neuron[(times_neuron>=head)&(times_neuron<tail)]
                senders_seg = senders_neuron[(times_neuron>=head)&(times_neuron<tail)]
                bins = np.arange(head, tail + bw, bw)
                hist, bins = np.histogram(times_seg, bins=bins)
                if sum_neuron is None:
                    sum_neuron = np.zeros(len(hist))
                sum_neuron = np.add(sum_neuron, hist)
                # Time from stimulus onset
                if times_pop is None:
                    ts = bins[:-1] - stims[j]
                    times_pop = ts.tolist()
            psth_neuron = (1000.0 / bw) * sum_neuron / len(stims)
            sum_pop.append(sum_neuron.tolist())
            psth_pop.append(psth_neuron.tolist())
        mean_psth_pop = (1000.0 / bw) * (np.sum(sum_pop, axis=0) / self.main.stim_dict["n_thal"]) / len(stims)
        sd_psth_pop = np.std(psth_pop, axis=0)
        sem_psth_pop = stats.sem(psth_pop)
        return mean_psth_pop.tolist(), sd_psth_pop.tolist(), sem_psth_pop.tolist(), times_pop

    # Calculate PSTH by segments
    def calc_psth_by_segment(self, data, stims, interval, bw, segs):
        sum = None
        times = None
        for j, (head, tail) in enumerate(segs):
            data_seg = data[(data[:, 1] >= head) & (data[:, 1] < tail)]
            bins = np.arange(head, tail + bw, bw)
            hist, bins = np.histogram(data_seg[:, 1], bins=bins)
            if sum is None:
                sum = np.zeros(len(hist))
            sum = np.add(sum, hist)
            # Time from stimulus onset
            ts = bins[:-1] - stims[j]
            if times is None:
                times = ts.tolist()
        psth = (
            (1000.0 / bw) * (sum / self.main.stim_dict["n_thal"]) / len(stims)
        )
        return psth.tolist(), times

    # Calculate PSTH in thalamus cells
    def calc_psth_thalamus(self, stims, bw, plot=False):
        # load file
        data_ = self.main.get_data(dev_type="thalamus_recorder")
        data = data_[0]
        df = pd.DataFrame(data=data, columns=["ID", "time"])
        # calculate PSTH
        psth, times = self.calc_psth_by_segment(data, stims, self.interval, bw, self.segs)
        df_psth = pd.DataFrame(data=np.array([times, psth]).T, columns=["time", "PSTH"])
        senders = data[:, 0]
        neuron_set = np.arange(np.min(senders), np.max(senders)+1).astype(int)
        psth_mean, psth_sd, psth_sem, psth_times = self.calc_psth_by_neuron(
            neuron_set, senders, data[:, 1],
            stims, self.interval, bw, self.segs)
        df_psth_neuron = pd.DataFrame(
            data=np.array([psth_mean, psth_sd, psth_sem, psth_times]).T, columns=["mean", "SD", "SEM", "time"])
        if plot:
            plt.plot(times, psth)
            plt.xlim((-2.0, 42.0))
            plt.savefig(os.path.join(self.main.path, "thalamus_psth.eps"))
            plt.close()
            file_name_spikes = os.path.join(self.main.path, "thalamus_spikes.csv")
            df.to_csv(file_name_spikes, index=False)
            file_name_psth = os.path.join(self.main.path, "thalamus_psth.csv")
            df_psth.to_csv(file_name_psth, index=False)
            df_psth_neuron.to_csv(os.path.join(self.main.path, "thalamus_psth_neuron.csv"), index=False)

    # Calculate PSTH
    def calc_psth(self, stims, bw=1, plot=False):
        if self.OKflag == False:
            return
        ts, psth_pops = None, {}
        interval, segs = self.interval, self.segs
        data_ctypes = {
            "data": {"Exc": [], "PV": [], "SOM": [], "VIP": []},
            "n": {"Exc": 0, "PV": 0, "SOM": 0, "VIP": 0},
            "psth": {"Exc": None, "PV": None, "SOM": None, "VIP": None},
        }
        # PSTH by population
        for i, pop_name in enumerate(self.main.net_dict["populations"]):
            data = self.data[i]
            # sum of population
            sum_pop = np.zeros(int(interval / bw))
            for j, (head, tail) in enumerate(segs):
                data_seg = data[(data[:, 1] >= head) & (data[:, 1] < tail)]
                bins = np.arange(head, tail + bw, bw)
                hist, bins = np.histogram(data_seg[:, 1], bins=bins)
                sum_pop = np.add(sum_pop, hist)
                # Time from stimulus onset
                if ts is None:
                    ts = bins[:-1] - stims[j]
                    psth_pops["time"] = ts.tolist()
                # For cell type grand average
                for key in data_ctypes["data"].keys():
                    if key in pop_name:
                        data_ctypes["data"][key].append(hist)
            psth_pop = (
                (1000.0 / bw) * (sum_pop / self.main.net_dict["N_full"][i]) / len(stims)
            )
            pop_label = self.main.net_dict["populations"][i]
            psth_pops[pop_label] = psth_pop
            # Cell type
            for key in data_ctypes["data"].keys():
                if key in pop_name:
                    data_ctypes["n"][key] += self.main.net_dict["N_full"][i]
        # Cell type
        for key, value in data_ctypes["data"].items():
            data_ctypes["psth"][key] = (
                (1000.0 / bw)
                * (np.sum(value, axis=0) / data_ctypes["n"][key])
                / len(stims)
            )
        psth_ctypes = pd.DataFrame(data_ctypes["psth"])

        self.main.rdict["results_tha-psth"] = {}
        self.main.rdict["results_tha-psth"].update(psth_pops)
        self.main.rdict["results_tha-psth"].update(psth_ctypes)

        # Plot
        tfl = pd.read_csv("biology/biology_psth-layer.csv")
        tfg = pd.read_csv("biology/biology_psth-grand.csv")
        pp = self.main.populations
        if plot:
            plots.plotpsthlayer(
                psth_pops["time"],
                pd.DataFrame(psth_pops).values.T[1:],
                self.main.net_dict["populations"],
                pp["layer_idx"].values,
                pp["colors"].values,
                cri_df=tfl,
                spath=self.main.path,
                suffix="_stp" if self.main.has_stp else "_static"
            )
            plots.plotpsthgrand(
                ts,
                psth_ctypes.values.T,
                pp["colors"].values,
                pp["subtype"][:4],
                cri_df=tfg,
                spath=self.main.path,
                suffix="_stp" if self.main.has_stp else "_static"
            )
