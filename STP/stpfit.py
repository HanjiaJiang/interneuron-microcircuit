import os
import sys
import copy
import glob
import json
import pickle

import nest
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt


class STPfitHelper:
    """The class to help with STP fittings."""

    def __init__(self, argv, verify=False):
        # Handle arguments
        self.handle_argv(argv)
        # Handle experimental data
        self.handle_exp_dict()
        os.system("mkdir -p fitness/")
        self.verify = verify

    def handle_argv(self, argv):
        # file name
        self.exp_path = argv[0]
        self.exp_fn = os.path.splitext(os.path.basename(self.exp_path))[0]
        self.ulist = np.array([float(argv[1])])
        self.flist = np.arange(0.0, 1000.1, 20.0)
        self.dlist = np.arange(0.0, 1000.1, 20.0)
        # Override, if arguments specified
        if len(argv) == 10:
            self.ulist = np.arange(
                float(argv[1]), float(argv[2]) + (1e-10), float(argv[3])
            )
            self.flist = np.arange(
                float(argv[4]), float(argv[5]) + (1e-10), float(argv[6])
            )
            self.dlist = np.arange(
                float(argv[7]), float(argv[8]) + (1e-10), float(argv[9])
            )

    def handle_exp_dict(self):
        # Split file name for parameters
        params = self.exp_fn.split("_")
        # Check parameter list
        self.okflag = True
        if len(params) < 4:
            self.okflag = False
            print("STPfitHelper: data not valid!!")
            return
        # Determine experimental data parameters
        connection = params[1].split("-")
        intervals = params[2].split("-")
        self.exp_dict = {
            "paper": params[0],
            "connection": {"source": connection[0], "target": connection[1]},
            "intervals": [float(x) for x in intervals],
        }
        if params[3] == "subtracted":
            self.exp_dict["subtracted"] = True
        else:
            self.exp_dict["subtracted"] = False
        # Load PSP data
        psp = np.loadtxt(self.exp_path, delimiter=",")
        if "E" not in self.exp_dict["connection"]["source"]:
            psp = -1 * np.abs(psp)
        if psp.ndim == 1:
            self.exp_dict["psp"] = psp
        elif psp.ndim == 2:
            self.exp_dict["psp"] = psp.T
        else:
            self.okflag = False
            return

    # Run fitting for each (U, F, D) set
    def run_fit(self, U, F, D, D_0=1e-10):
        if self.okflag is not True:
            print("STPfitHelper: data not valid!!")
            return
        D = D_0 if D == 0.0 else D
        fitness = self.stp_fit.run_sim(
            {"synapse_model": "tsodyks_synapse", "U": U, "tau_fac": F, "tau_rec": D}
        )
        df_tmp = pd.DataFrame({"U": [U], "F": [F], "D": [D], "fitness": fitness})
        self.fitness = pd.concat([self.fitness, df_tmp], axis=0, ignore_index=True)

    # Run fitting scan
    def run(self, Us=None, Fs=None, Ds=None):
        if self.okflag is not True:
            print("STPfitHelper: data not valid!!")
            return
        # Initialize STP object; syn_dict does not matter
        self.stp_fit = STPfit(
            {"synapse_model": "tsodyks_synapse"},
            self.exp_dict["connection"]["source"],
            self.exp_dict["connection"]["target"],
            intervals=self.exp_dict["intervals"],
            psp=self.exp_dict["psp"],
            subtracted=self.exp_dict["subtracted"],
            verify=self.verify,
        )
        self.fitness = pd.DataFrame(columns=["U", "F", "D", "fitness"])
        if isinstance(Us, list) and isinstance(Fs, list) and isinstance(Ds, list):
            self.ulist = np.array(Us)
            self.flist = np.array(Fs)
            self.dlist = np.array(Ds)
        for i, U in enumerate(self.ulist):
            for j, F in enumerate(self.flist):
                for k, D in enumerate(self.dlist):
                    self.run_fit(U, F, D)
        self.to_csv()

    def to_csv(self):
        os.system(f"mkdir -p fitness/{self.exp_fn}")
        ulist_str = np.array2string(
            self.ulist, precision=2, separator=",", suppress_small=True
        )
        self.fitness.sort_values(["fitness"]).to_csv(
            f"fitness/{self.exp_fn}/{ulist_str}.csv", index=False, float_format="%10.4f"
        )


def set_frame_width(ax, lw):
    for axis in ["top", "bottom", "left", "right"]:
        ax.spines[axis].set_linewidth(lw)


class STPfit:
    """The class for STP fittings."""

    def __init__(
        self,
        syn_dict,
        pre_type,
        post_type,
        intervals,
        psp,
        spk_n=10,
        subtracted=True,
        verify=False,
        delay=1.0,
        figsize=(1.7, 1.7),
    ):
        self.syn_dict = syn_dict
        self.conn_name = "-".join([pre_type, post_type])
        self.pre_type, self.post_type = self.set_subtype(pre_type, post_type)
        self.intervals = intervals
        self.psp = psp
        self.spk_n = spk_n
        self.subtracted = subtracted
        self.verify = verify
        self.delay = delay
        self.figsize = figsize
        self.sign = 1.0 if "E" in self.pre_type else -1.0
        os.system("mkdir -p plot/")
        self.set_params()

    def sim_setup(self, interval, w=100.0):
        nest.ResetKernel()
        nest.SetKernelStatus({"print_time": False})
        nest.set_verbosity("M_FATAL")
        self.set_neurons(w=w)
        self.set_spkgen(interval)
        self.set_mm()

    # change 'L23E' to 'E'
    def set_subtype(self, pretype, posttype):
        subtypes = ["E", "PV", "SOM", "VIP"]
        for subtype in subtypes:
            if subtype in pretype:
                pretype = subtype
            if subtype in posttype:
                posttype = subtype
        return pretype, posttype

    def set_params(self, ctsp=None):
        # neuron params
        self.neuron_model = "iaf_psc_exp"
        self.subtypes = ["E", "PV", "SOM", "VIP"]

        # CTSP
        def get_ctsp(
            df_in,
            groupby=["ctype"],
            set_index=None,
            items=["E_L", "R_in", "V_th", "tau_m", "C_m"],
        ):
            df = copy.deepcopy(df_in)
            for x in items:
                df[x] = df[x] * df["n"]
            df = df.groupby(groupby).sum().reset_index()
            for x in items:
                df[x] = df[x] / df["n"]
            if isinstance(set_index, str):
                return_dict = df.set_index(set_index).to_dict()
            else:
                return_dict = df.to_dict("list")
            return return_dict

        if isinstance(ctsp, dict):
            self.ctsp = ctsp
        else:
            df_raw = pd.DataFrame(
                {
                    "part": [
                        "infra",
                        "infra",
                        "supra",
                        "infra",
                        "supra",
                        "infra",
                        "supra",
                        "supra",
                    ],
                    "ctype": ["E", "E", "E", "PV", "PV", "SOM", "SOM", "VIP"],
                    "n": [44, 3, 88, 43, 34, 45, 50, 37],
                    "E_L": [-63.5, -59.0, -67.4, -67.1, -66.4, -63.2, -59.9, -65.7],
                    "R_in": [48.0, 27.1, 45.7, 49.4, 33.0, 79.7, 95.7, 126.0],
                    "V_th": [-44.8, -50.5, -41.5, -42.3, -41.6, -48.1, -41.8, -43.7],
                    "tau_m": [11.8, 16.6, 10.5, 4.0, 3.1, 11.7, 11.8, 10.9],
                }
            )
            df_raw["C_m"] = 1000 * df_raw["tau_m"] / df_raw["R_in"]
            neske = get_ctsp(df_raw, set_index="ctype")
            self.ctsp = {
                # Membrane capacitance (in pF).
                "C_m": neske["C_m"],
                # Membrane time constant (in ms).
                "tau_m": neske["tau_m"],
                # Time constant of postsynaptic excitatory currents (in ms).
                "tau_syn_ex": 2.0,
                # Time constant of postsynaptic inhibitory currents (in ms).
                "tau_syn_in": 4.0,
            }
        self.colors = {
            "E": (68 / 255, 119 / 255, 170 / 255),
            "PV": (238 / 255, 102 / 255, 119 / 255),
            "SOM": (34 / 255, 136 / 255, 51 / 255),
            "VIP": (204 / 255, 187 / 255, 68 / 255),
            "TH": (68 / 255, 119 / 255, 170 / 255),
        }

    def set_neurons(self, w=100.0):
        # set neurons
        self.pre_pop = nest.Create("parrot_neuron", self.spk_n)
        self.post_pop = nest.Create(self.neuron_model, self.spk_n)
        params_dict = {
            "E_L": 0.0,
            "V_th": 15.0,
            "C_m": self.ctsp["C_m"][self.post_type],
            "tau_m": self.ctsp["tau_m"][self.post_type],
            "tau_syn_ex": self.ctsp["tau_syn_ex"],
            "tau_syn_in": self.ctsp["tau_syn_in"],
            "V_m": 0.0,
        }
        nest.SetStatus(self.post_pop, params_dict)
        # syn_dict handling
        if "E" in self.pre_type:
            self.syn_dict["weight"] = w
            self.syn_dict["tau_psc"] = params_dict["tau_syn_ex"]
        else:
            self.syn_dict["weight"] = -w
            self.syn_dict["tau_psc"] = params_dict["tau_syn_in"]
        # Connect pre and post
        nest.Connect(
            self.pre_pop,
            self.post_pop,
            conn_spec={"rule": "one_to_one"},
            syn_spec=self.syn_dict,
        )

    def set_spkgen(self, interval):
        self.spk_ts = []
        self.spks = []
        for i in range(self.spk_n):
            self.spk_ts.append(
                np.arange(interval, interval + (i + 1) * interval, interval)
            )
            spk = nest.Create("spike_generator", params={"spike_times": self.spk_ts[i]})
            nest.Connect(spk, self.pre_pop[i])
            self.spks.append(spk)

    def set_mm(self, resol=0.1):
        # for post-synaptic neurons
        self.mm = nest.Create(
            "multimeter", params={"record_from": ["V_m"], "interval": resol}
        )
        nest.Connect(self.mm, self.post_pop)

    def reshape_mm(self, Vms, ts, cell_n, resolution=0.1):
        freq = int(1.0 / resolution)
        Vms = np.reshape(Vms, (int(len(Vms) / (cell_n * freq)), cell_n, freq))
        ts = np.reshape(ts, (int(len(ts) / (cell_n * freq)), cell_n, freq))
        Vms_new = []
        ts_new = []
        for i in range(cell_n):
            tmp_ts = tmp_Vms = None
            for j, k in zip(ts, Vms):
                if tmp_ts is None and tmp_Vms is None:
                    tmp_ts = j[i]
                    tmp_Vms = k[i]
                else:
                    tmp_ts = np.concatenate((tmp_ts, j[i]))
                    tmp_Vms = np.concatenate((tmp_Vms, k[i]))
            ts_new.append(tmp_ts)
            Vms_new.append(tmp_Vms)
        ts_new = np.array(ts_new)
        Vms_new = np.array(Vms_new)
        return Vms_new, ts_new

    def set_data(self, idx):
        if self.psp.ndim == 2:
            psp = self.psp[idx]
        else:
            psp = self.psp
        self.exp_data = {"psp": psp / np.abs(psp[0])}
        self.sim_data = {"psp": np.full(self.spk_n, np.nan)}

    def run_sim(self, syn_dict):
        self.syn_dict = syn_dict
        self.SumSqErr, self.SumSqN, self.fitness = 0.0, 0, np.nan
        self.log = ""
        for i, interval in enumerate(self.intervals):
            self.sim_setup(interval)
            self.set_data(i)
            nest.Simulate(self.spk_n * interval * 1.5)
            Vms, ts = self.handle_data()
            self.calc_psp(Vms, ts, interval)
            self.collect_fitness()
        self.conclude_fitness()
        os.system(f"mkdir -p log && mkdir -p log/{self.conn_name}")
        u = round(syn_dict["U"], 2)
        f = round(syn_dict["tau_fac"])
        d = round(syn_dict["tau_rec"])
        log_fn = f"log/{self.conn_name}/{u}-{f}-{d}.log"
        with open(log_fn, "w") as h:
            h.write(self.log)
        print(f"{self.conn_name}, fitness = {self.fitness}")
        return self.fitness

    def handle_data(self):
        # data for principle STP evaluation
        dmm = nest.GetStatus(self.mm)[0]
        Vms, ts = self.reshape_mm(
            dmm["events"]["V_m"], dmm["events"]["times"], len(self.post_pop)
        )
        return Vms, ts

    def calc_psp(self, vs_raw, ts_raw, interval, exp_lim=True):
        # Get labels
        exp_label = "Experiment"
        sim_label = raw_label = "Simulation"
        if self.subtracted:
            exp_label += "\n(subtracted)"
            sim_label += "\n(subtracted)"

        # Subtraction
        vs_subtracted = np.concatenate(
            (np.array([vs_raw[0]]), np.diff(vs_raw, axis=0)), axis=0
        )
        ts = np.array(ts_raw)
        if vs_subtracted.shape != ts.shape:
            print("calc_psp(): error in data shape!")
            return

        # Plot start
        if self.verify:
            fig, ax = plt.subplots(figsize=self.figsize)

        # Calculation and plot subtracted data
        first_amp, ts_peaks = None, []
        # Loop by spikes
        n_pulse = len(self.exp_data["psp"]) if exp_lim else self.spk_n
        # The t and V traces with complete pulses
        ts_max = ts[-1]
        vs_max = vs_raw[-1]
        for i in range(n_pulse):
            # Time mask: from the start of this pulse to the start of next
            # To be improved
            mask = (ts[i] >= self.spk_ts[i][i] + self.delay * 2) & (
                ts[i] < self.spk_ts[i][i] + interval + self.delay * 2
            )
            # Times of this pulse
            ts_i = ts[i][mask]
            # Subtracted Vs of this pulse
            vs_subtracted_i = vs_subtracted[i][mask]
            # Raw Vs of this pulse
            vs_raw_i = vs_raw[i][mask]
            # Get PSP amplitudes
            if self.subtracted:
                psp = self.sign * (
                    np.max(np.abs(vs_subtracted_i)) - np.abs(vs_subtracted_i[0])
                )
                peak_i = self.sign * (np.max(np.abs(vs_subtracted_i)))
                # Get the first value that = peak_i, as the peak
                ts_peaks.append(ts_i[vs_subtracted_i == peak_i][0])
            else:
                psp = self.sign * (np.max(np.abs(vs_raw_i)))
                ts_peaks.append(ts_i[vs_raw_i == psp][0])
            # Amplitude of first pulse
            if first_amp is None:
                first_amp = np.abs(psp)
                if self.subtracted:
                    ts_ = ts_max
                    vs_ = vs_max / first_amp
                    mask_ = (
                        ts_ < self.spk_ts[-1][n_pulse - 1] + interval + self.delay * 2
                    )
                    plt.plot(
                        ts_[mask_],
                        vs_[mask_],
                        color="grey",
                        zorder=1,
                        label=raw_label,
                        lw=1,
                    )
            # Plot
            if self.verify:
                if self.subtracted:
                    ts_ = ts_i
                    vs_ = vs_subtracted_i / first_amp
                else:
                    ts_ = ts_max
                    vs_ = vs_max / first_amp
                if i == 0:
                    plt.plot(ts_, vs_, color="b", zorder=2, label=sim_label, lw=1)
                else:
                    if self.subtracted:
                        plt.plot(ts_, vs_, color="b", zorder=2, lw=1)
            # save result
            self.sim_data["psp"][i] = psp / first_amp

        # Plot
        if self.verify:
            xs = ts_peaks
            ys = self.exp_data["psp"]
            plt.scatter(xs[: len(ys)], ys, color="r", label=exp_label, s=2, zorder=3)
            loc = "upper right" if self.post_type == "PV" else "upper left"
            handles, labels = ax.get_legend_handles_labels()
            plt.legend(handles[::-1], labels[::-1], frameon=False, fontsize=4, loc=loc)
            ax.spines["right"].set_visible(False)
            ax.spines["top"].set_visible(False)
            plt.ylabel("Relative voltage", fontsize="xx-small", labelpad=1)
            # if "L4E" in self.conn_name.split("-")[0]:
                # plt.figtext(0.0, 1.0, "A", ha="left", va="top")
                # plt.ylabel("Relative voltage", fontsize="xx-small")
            conn_name = self.conn_name.replace("-", r"$\rightarrow$")
            conn_name = conn_name.replace("Eth", r"E$_{th}$")
            conn_name = conn_name.replace("L23", "L2/3 ")
            conn_name = conn_name.replace("L4", "L4 ")
            conn_name = conn_name.replace("L5", "L5 ")
            conn_name = conn_name.replace("L6", "L6 ")
            conn_name = conn_name.replace("E", "Exc")
            plt.title(
                conn_name
                + "\nU={:.2f}, F={:.0f} ms, D={:.0f} ms".format(
                    self.syn_dict["U"],
                    self.syn_dict["tau_fac"],
                    self.syn_dict["tau_rec"],
                ),
                fontsize="xx-small",
            )
            plt.xlabel("Time (ms)", fontsize="xx-small", labelpad=1)
            plt.xticks(fontsize="xx-small")
            plt.yticks(fontsize="xx-small")
            # plt.tight_layout(pad=0.5)
            ax.set_position([0.22, 0.2, 0.72, 0.6])
            pname = f"plot/stpfit_{self.conn_name}"
            plt.savefig(pname + ".png", dpi=400)
            plt.savefig(pname + ".eps", dpi=400)
            plt.close()

    def collect_fitness(self, plotit=False):
        # Prepare
        psp_exp = np.abs(self.exp_data["psp"])
        psp_sim = np.abs(self.sim_data["psp"])
        # Calculate RMSE
        for i, peak in enumerate(psp_exp):
            if i == 0 or peak == 0 or np.isnan(peak):
                continue
            self.SumSqErr += (psp_sim[i] - peak) ** 2
            self.SumSqN += 1
        # Print
        self.log += ("Connection:\n\t" + self.conn_name) + "\n"
        self.log += ("exp_data:") + "\n"
        self.log += "\t{}".format(self.exp_data["psp"]) + "\n"
        self.log += "sim_data:" + "\n"
        self.log += "\t{}".format(self.sim_data["psp"]) + "\n"
        self.log += ("SumSqErr = {:.3f}".format(self.SumSqErr)) + "\n"
        self.log += ("SumSqN = {}".format(self.SumSqN)) + "\n\n"

    def conclude_fitness(self):
        self.fitness = np.sqrt(self.SumSqErr / self.SumSqN)


if __name__ == "__main__":
    with open("stp.json", "r") as js:
        stp = json.load(js)

    for fn in glob.glob("exp/*.csv"):
        stpfit_helper = STPfitHelper([fn, "0"], verify=True)
        for i, source in enumerate(stp.keys()):
            source_dict = stp[source]
            for j, target in enumerate(source_dict.keys()):
                stp_dict = source_dict[target]
                if (
                    source.replace("_", "")
                    == stpfit_helper.exp_dict["connection"]["source"]
                    and target.replace("_", "")
                    == stpfit_helper.exp_dict["connection"]["target"]
                ):
                    stpfit_helper.run(
                        Us=[stp_dict["U"]],
                        Fs=[stp_dict["tau_fac"]],
                        Ds=[stp_dict["tau_rec"]],
                    )
