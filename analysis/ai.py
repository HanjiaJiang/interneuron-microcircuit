import os
import time
import inspect
import numpy as np
import pandas as pd
from random import sample

from .tools import *
import plots


class AI:
    def __init__(self, main):
        """Analyze AI state."""
        self.main = main
        self.data = main.get_data()

    def get_corr(
        self, list1, list2=None, proc_id=None, rtr_dict=None, print_proc=False
    ):
        """get correlations of 1 (auto) or 2 lists of spikes or etc."""
        # multiprocessing
        if proc_id is not None and rtr_dict is not None and print_proc:
            print("get_corr() proc {} start".format(proc_id))

        if type(list2) is not list:  # list2 no data, use the same list
            flg_samepop = True
        else:
            flg_samepop = False

        coef_list = []
        for i, hist1 in enumerate(list1):
            if flg_samepop:
                idxs = list(range(i + 1, len(list1)))
            else:
                idxs = list(range(len(list2)))
            for j in idxs:
                if flg_samepop:
                    hist2 = list1[j]
                else:
                    hist2 = list2[j]
                if np.sum(hist1) != 0 and np.sum(hist2) != 0:
                    coef = np.corrcoef(hist1, hist2)[0, 1]
                    coef_list.append(coef)
                else:
                    print("oops, no data in one/both histograms")

        # multiprocessing
        if proc_id is not None and rtr_dict is not None:
            rtr_dict[str(proc_id)] = coef_list
            if print_proc:
                print("get_corr() proc {} end".format(proc_id))

        return coef_list

    def calc_ai(
        self,
        begin,
        end,
        bw=10,
        seg_len=5000.0,
        n_sample=200,
        n_spk_thr=5,
        n_layer=4,
        plot=False,
    ):
        """Calculate AI scores
        1. Pairwise spike count correlation 2. CV of ISI.
        """
        t0 = time.time()
        # setup
        df = self.main.df["spike_recorder"]
        segs = gen_segs(begin, end, seg_len)
        df_corr = pd.DataFrame(columns=["layer_idx", "segment", "mu", "SD", "SEM", "n"])
        df_cv = pd.DataFrame(columns=["layer_idx", "segment", "mu", "SD", "SEM", "n"])

        return_dict = {}

        # filter and sample
        for i, (head, tail) in enumerate(segs):
            # unfiltered segment data (for corr)
            df_seg = df[(df.time >= head) & (df.time < tail)]
            # filtered segment data (for cv)
            df_seg_cv = (
                df_seg.groupby("id")
                .filter(lambda x: len(x) >= n_spk_thr)
                .reset_index(drop=True)
            )
            # loop layers
            for j, lyr in enumerate(list(range(n_layer))):
                # sample n_sample per layer
                set_corr = list(set(df_seg[df_seg.layer_idx == lyr].id))
                sample_corr = df_seg[
                    df_seg.id.isin(sample(set_corr, min(len(set_corr), n_sample)))
                ]
                set_cv = list(set(df_seg_cv[df_seg_cv.layer_idx == lyr].id))
                sample_cv = df_seg_cv[
                    df_seg_cv.id.isin(sample(set_cv, min(len(set_cv), n_sample)))
                ]

                # corr calculation
                hists = []
                for id in list(set(sample_corr.id)):
                    ts = sample_corr[sample_corr.id == id].time.values
                    hist_bins = np.arange(head, tail + bw, bw)
                    hist = np.histogram(ts, bins=hist_bins)[0]
                    hists.append(hist)

                self.get_corr(
                    hists, proc_id=int(i * n_layer + lyr), rtr_dict=return_dict
                )

                # cv of isi calculation
                cvs = []
                for k, id in enumerate(list(set(sample_cv.id))):
                    ts = sample_cv[sample_cv.id == id].time.values
                    ISIs = np.diff(ts)
                    cvs.append(np.std(ISIs) / np.mean(ISIs))
                df_tmp = pd.DataFrame(
                    {
                        "layer_idx": [lyr],
                        "segment": [i],
                        "mu": [np.mean(cvs)],
                        "SD": [np.std(cvs)],
                        "SEM": [np.std(cvs) / np.sqrt(len(cvs))],
                        "n": [len(cvs)],
                    }
                )
                df_cv = pd.concat([df_cv, df_tmp], axis=0, ignore_index=True)
                # df_cv = df_cv.append(
                #     {
                #         "layer_idx": lyr,
                #         "segment": i,
                #         "mu": np.mean(cvs),
                #         "SD": np.std(cvs),
                #         "SEM": np.std(cvs) / np.sqrt(len(cvs)),
                #         "n": len(cvs),
                #     },
                #     ignore_index=True,
                # )

        # collect corr data
        for i, (head, tail) in enumerate(segs):
            for lyr in range(n_layer):
                try:
                    corrs = return_dict[str(int(i * n_layer + lyr))]
                    df_tmp = pd.DataFrame(
                        {
                            "layer_idx": [lyr],
                            "segment": [i],
                            "mu": [np.mean(corrs)],
                            "SD": [np.std(corrs)],
                            "SEM": [np.std(corrs) / np.sqrt(len(corrs))],
                            "n": [len(corrs)],
                        }
                    )
                    df_corr = pd.concat([df_corr, df_tmp], axis=0, ignore_index=True)
                    # df_corr = df_corr.append(
                    #     {
                    #         "layer_idx": lyr,
                    #         "segment": i,
                    #         "mu": np.mean(corrs),
                    #         "SD": np.std(corrs),
                    #         "SEM": np.std(corrs) / np.sqrt(len(corrs)),
                    #         "n": len(corrs),
                    #     },
                    #     ignore_index=True,
                    # )
                except KeyError:
                    pass

        # save for scan analysis
        corr_mu, corr_se, corr_n, cv_mu, cv_se, cv_n = [], [], [], [], [], []
        for i in self.main.rdict["results_lyr"].layer_idx:
            corr_mu.append(df_corr[df_corr.layer_idx == i].mu.mean())
            corr_se.append(df_corr[df_corr.layer_idx == i].SEM.mean())
            corr_n.append(int(df_corr[df_corr.layer_idx == i].n.mean()))
            cv_mu.append(df_cv[df_cv.layer_idx == i].mu.mean())
            cv_se.append(df_cv[df_cv.layer_idx == i].SEM.mean())
            cv_n.append(int(df_cv[df_cv.layer_idx == i].n.mean()))
        self.main.rdict["results_lyr"]["corr_data_mu"] = corr_mu
        self.main.rdict["results_lyr"]["corr_data_se"] = corr_se
        self.main.rdict["results_lyr"]["corr_data_n"] = corr_n
        self.main.rdict["results_lyr"]["cv_data_mu"] = cv_mu
        self.main.rdict["results_lyr"]["cv_data_se"] = cv_se
        self.main.rdict["results_lyr"]["cv_data_n"] = cv_n

        # print results
        print(
            f"pair. corr. = {np.array(corr_mu).round(3).tolist()}\nCV ISI = {np.array(cv_mu).round(3).tolist()}"
        )

        # print running time
        print(
            "{}() running time = {:.3f} s".format(
                inspect.stack()[0][3], time.time() - t0
            )
        )

        # Criteria
        df_lyr = self.main.rdict["results_lyr"]
        cri_corr = [
            (df_lyr["corr_cri_max"][0], "awake\nmax"),
            # (df_lyr['corr_cri_min'][0], 'awake\nmin')
        ]
        cri_cvisi = [
            (df_lyr["cv_cri_max"][0], "awake\nmax"),
            (df_lyr["cv_cri_min"][0], "awake\nmin"),
            (df_lyr["cv_cri_upstate"][0], "anesth.\nUp state"),
        ]

        # Plot
        if plot:
            ftag = "B3" if self.main.has_stp else "A3"
            suffix = "_stp" if self.main.has_stp else "_static"
            plots.plotai(
                corr_mu,
                corr_se,
                "corr",
                criteria=cri_corr,
                spath=self.main.path,
                ftag=ftag,
                suffix=suffix,
            )
            ftag = "B4" if self.main.has_stp else "A4"
            plots.plotai(
                cv_mu,
                cv_se,
                "cvisi",
                criteria=cri_cvisi,
                spath=self.main.path,
                ftag=ftag,
                suffix=suffix,
            )
