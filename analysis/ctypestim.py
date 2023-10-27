import os
import copy
import time
import pickle

import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats, interpolate, signal, fftpack
import matplotlib
import matplotlib.pyplot as plt


class CtypeStim:
    def __init__(self, main):
        """Analyze cell-type-specific stimulation results."""
        self.main = main
        self.data = main.get_data()

    def calc_ctype_stim(self, ctype_stim_dict, ylims=(0.5, 1.5), plot=False):
        """calculate the cell-type-specific responses"""
        if ctype_stim_dict["n_repeat"] <= 0:
            return
        n_repeat, duration = ctype_stim_dict["n_repeat"], ctype_stim_dict["duration"]
        frs_all, frs_all_norm = [], []  # n_pops X n_levels

        # fr calculation
        for i, gids in enumerate(self.main.pdict["gids"]):
            frs, n_pop = [], gids[1] - gids[0] + 1
            ts_pop = self.data[i][:, 1]
            # by stim. level
            for j, (level, starts) in enumerate(ctype_stim_dict["starts"].items()):
                spksum, fr = 0, np.nan
                # by trial
                for k, start in enumerate(starts):
                    if not isinstance(ts_pop, np.ndarray):
                        spksum = np.nan
                        break
                    spksum += len(
                        ts_pop[
                            (ts_pop >= start + duration / 2)
                            & (ts_pop < start + duration)
                        ]
                    )
                fr = 1000 * (spksum / n_pop) / (n_repeat * (duration / 2))
                frs.append(fr)
            frs_all.append(frs)
            norm = (
                np.array(frs) / frs[0]
                if frs[0] != 0
                else np.full(len(ctype_stim_dict["levels"]), np.nan)
            )
            frs_all_norm.append(norm)
        # Plot
        if plot:
            tmp_df = pd.DataFrame(
                data=np.array(frs_all_norm[:4]).T, index=ctype_stim_dict["levels"]
            )
            g = sns.lineplot(data=tmp_df)
            g.set(ylim=ylims)
            plt.savefig(os.path.join(self.main.path, "ctypestim.tif"))
            plt.close()

        # save data for scan analysis
        levels = ctype_stim_dict["levels"].astype(int)
        cols = ["ctypestim_frs-norm_{}".format(i) for i in range(len(levels))]
        cols += ["ctypestim_levels_{}".format(i) for i in range(len(levels))]
        data = np.concatenate(
            (frs_all_norm, np.tile(levels, (len(frs_all_norm), 1))), axis=1
        )
        df_frs_norm = pd.DataFrame(data=data, columns=cols)
        df_frs_norm["ctypestim-target"] = ctype_stim_dict["targets"][0]

        # save data for scan analysis (new)
        if len(self.main.rdict["results_pop"]) == len(df_frs_norm):
            self.main.rdict["results_pop"] = pd.concat(
                [self.main.rdict["results_pop"], df_frs_norm], axis=1
            )
