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
file_static = "results_lyr_static.csv"
file_stp = "results_lyr_stp.csv"
df_static = pd.read_csv(file_static)
df_stp = pd.read_csv(file_stp)

# function for statistics
def do_statistics(values_a, values_b):
    t, p = scipy.stats.ttest_ind(values_a, values_b)
    mean_a = np.mean(values_a)
    mean_b = np.mean(values_b)
    diff = mean_b - mean_a
    return mean_a, mean_b, diff, p

def do_output(item_name, mean_a, mean_b, diff, p, case_a="static", case_b="stp"):
    tmp_str = f"{item_name}:   {case_a}={mean_a:.4f},   {case_b}={mean_b:.4f},   diff={diff:.4f},   p={p:.4f}"
    if p <= 0.05:
        tmp_str += f" ({item_name} significant)"
    print(tmp_str)

# do statistics by layers
def do_all(var_name, df_a, df_b):
    print(f"Doing {var_name}...")
    layers = ["L2/3", "L4", "L5", "L6"]
    for layer in layers:
        # get data
        df_a_tmp = df_a[df_a["layer"]==layer]
        values_a = df_a_tmp[var_name].values.tolist()
        df_b_tmp = df_b[df_b["layer"]==layer]
        values_b = df_b_tmp[var_name].values.tolist()
        # statistics and output
        mean_a, mean_b, diff, p = do_statistics(values_a, values_b)
        do_output(layer, mean_a, mean_b, diff, p)

do_all("corr_data_mu", df_static, df_stp)
do_all("cv_data_mu", df_static, df_stp)

