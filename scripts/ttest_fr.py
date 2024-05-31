"""
This file does a t-test for the values in interest of static vs. STP versions
"""
import os
import sys
import copy

import numpy as np
import pandas as pd
import scipy

# get data
file_static = "results_pop_static.csv"
file_stp = "results_pop_stp.csv"
df_static = pd.read_csv(file_static)
df_stp = pd.read_csv(file_stp)

# do statistics by population
dict_p = {}
dict_diff = {}
populations = ["L23_Exc","L23_PV","L23_SOM","L23_VIP","L4_Exc","L4_PV","L4_SOM","L5_Exc","L5_PV","L5_SOM","L6_Exc","L6_PV","L6_SOM"]
for population in populations:
    df_static_pop = df_static[df_static["populations"]==population]
    values_static = df_static_pop["fr_data_mu"].values.tolist()

    df_stp_pop = df_stp[df_stp["populations"]==population]
    values_stp = df_stp_pop["fr_data_mu"].values.tolist()        

    t, p = scipy.stats.ttest_ind(values_static, values_stp)
    dict_p[population] = p
    dict_diff[population] = np.mean(values_stp) - np.mean(values_static)
    mean_static = np.mean(values_static)
    mean_stp = np.mean(values_stp)
    tmp_str = f"{population}:   static={mean_static:.1f},   stp={mean_stp:.1f},   diff={mean_stp-mean_static:.1f},   p={p:.4f}"
    if p <= 0.05:
        tmp_str += f" ({population} significant)"
    print(tmp_str)
