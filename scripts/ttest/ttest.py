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
file_static = "df_peak_all_data_static.csv"
file_stp = "df_peak_all_data_stp.csv"
df_static = pd.read_csv(file_static)
df_stp = pd.read_csv(file_stp)

# do statistics by population
dict_p = {}
dict_diff = {}
variables = ["L23_Exc","L23_PV","L23_SOM","L23_VIP","L4_Exc","L4_PV","L4_SOM","L5_Exc","L5_PV","L5_SOM","L6_Exc","L6_PV","L6_SOM"]
for variable in variables:
    values_static = df_static[variable].values
    values_stp = df_stp[variable].values
    t, p = scipy.stats.ttest_ind(values_static, values_stp)
    dict_p[variable] = p
    dict_diff[variable] = np.mean(values_stp) - np.mean(values_static)
    static = np.mean(values_static)
    stp = np.mean(values_stp)
    tmp_str = f"{variable}:   static={static:.1f},   stp={stp:.1f},   diff={stp-static:.1f},   p={p:.4f}"
    if p <= 0.05:
        tmp_str += f" ({variable} significant)"
    print(tmp_str)
