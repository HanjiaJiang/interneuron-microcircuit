import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import gamma
import pandas as pd

np.set_printoptions(precision=2, linewidth=500, suppress=True)

# settings
resol = 0.1
func = "lognormal"
datafn = "vpm"


# set top and right borders of the plot to invisible
def set_frame_invisible(ax_in, all=False):
    ax_in.spines["right"].set_visible(False)
    ax_in.spines["top"].set_visible(False)
    if all:
        ax_in.spines["left"].set_visible(False)
        ax_in.spines["bottom"].set_visible(False)


# define functions
# 1: lognormal
def logn(x, mu, sigma, size):
    return (
        size
        * np.exp(-((np.log(x) - mu) ** 2) / (2 * sigma**2))
        / ((x) * sigma * np.sqrt(2 * np.pi))
    )


# 2: lognormal with shifting
def logn_s(x, mu, sigma, size, shift):
    return (
        size
        * np.exp(-((np.log(x + shift) - mu) ** 2) / (2 * sigma**2))
        / ((x + shift) * sigma * np.sqrt(2 * np.pi))
    )


# 3: gamma
def gamma_(x, shape, loc, scale, size=1.0):
    return size * gamma.pdf(x, shape, loc, scale)


# read data
data = np.loadtxt(datafn + ".csv", delimiter=",")
# time alignment
data = data[np.argsort(data[:, 0])]
data[:, 0] = data[:, 0] - data[0, 0] + resol
# centralize
data[:, 1] = data[:, 1] - data[0, 1]

# assgin data to be fitted
xs, ys = data[:, 0], data[:, 1]
print("xs={} ...".format(xs[:10]))
print("ys={} ...".format(ys[:10]))

# variables for fitting
time_limit = 25.0
popt = None
pcov = None
xs_fit = np.arange(min(xs), max(xs), resol)
ys_fit = []

# fitting
if func == "lognormal":
    popt, pcov = curve_fit(logn, xs, ys)
    mu, sigma, size = popt
    ys_fit = logn(xs_fit, mu, sigma, size)
elif func == "lognormal_shift":
    popt, pcov = curve_fit(
        logn_s, xs, ys, bounds=([0.0, 0.0, 0.0, 0.0], [1e3, 1e3, 1e3, 1e3])
    )
    mu, sigma, size, shift = popt
    ys_fit = logn_s(xs_fit, mu, sigma, size, shift)
elif func == "gamma":
    popt, pcov = curve_fit(
        gamma_, xs, ys, bounds=([0.0, 0.0, 0.0, 0.0], [1e1, 1e1, 1e2, 1e3])
    )
    shape, loc, scale, size = popt
    ys_fit = gamma_(xs_fit, shape, loc, scale, size)
else:
    print("no function selected")

# show fitting results
print("\nFitting result of function {}:".format(func))
print("popt = {}".format(popt))
print("pcov =\n{}".format(pcov))

np.savetxt(
    "vpm_fit.csv",
    np.array([xs_fit, ys_fit]).T,
    delimiter=",",
    fmt="%f",
    header="time,rate",
    comments="",
)

fig, axs = plt.subplots(1, 2, figsize=(3.0, 1.5))
# plt.figure(figsize=(1.5, 1.5))
axs[0].scatter(xs[xs < time_limit], ys[xs < time_limit], s=0.5, color="dimgray", label="Experiment")
axs[0].plot(xs_fit[xs_fit < time_limit], ys_fit[xs_fit < time_limit], lw=1, color="k", label="Fitted")
# plt.scatter(xs[xs < time_limit], ys[xs < time_limit], s=0.5, color="dimgray")
# plt.plot(xs_fit[xs_fit < time_limit], ys_fit[xs_fit < time_limit], lw=1, color="k")

# actual PSTH evoked in simulated VPM neurons
df_psth = pd.read_csv("thalamus_psth_neuron.csv")
t_start, t_stop = 0, time_limit
ts = df_psth["time"]
mask = (ts>=t_start)&(ts<=t_stop)
ts = ts[mask]
psth = df_psth["mean"][mask]
psth_sem = df_psth["SEM"][mask]
axs[1].fill_between(ts, psth-psth_sem, psth+psth_sem, color="lightgray", lw=0)
axs[1].plot(ts, psth, lw=1, color="dimgray", label="Generated")

for ax in axs:
    set_frame_invisible(ax)
    ax.set_xticks([0, 10, 20], labels=[0, 10, 20], fontsize="x-small")
    ax.set_yticks([0, 50, 100], labels=[0, 50, 100], fontsize="x-small")
    ax.set_xlabel("Time (ms)", fontsize="x-small", labelpad=1)
    ax.set_xlim((-1, 26))
    ax.set_ylim((-5, 108))
    ax.legend(frameon=False, fontsize=5)
axs[0].set_ylabel("Spikes/s", fontsize="x-small", labelpad=1)

plt.tight_layout(pad=0.2)
plt.savefig("vpm_fit.png", dpi=600)
plt.savefig("vpm_fit.eps", dpi=400)
