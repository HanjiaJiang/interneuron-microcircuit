"""
This script is used to gather data from results_pop_*.csv to create an overall RMSE heatmap.
Put the name of the data folder (which contains the .csv files) as the first argument (sys.argv[1]) to run.
plots.py is synchronized with the main code.
"""
import os
import sys
import copy

import numpy as np
import pandas as pd
import scipy

import plots

def load(folder):
    df = None
    for file_name in os.listdir(folder):
        if file_name.endswith(".csv"):
            print(f"reading {file_name}")
            df_tmp = pd.read_csv(os.path.join(folder, file_name))
            if df is None:
                df = copy.deepcopy(df_tmp)
            else:
                df = pd.concat((df, df_tmp), axis=0)
    return df

def keep_df_numbers(df_in, group_cols):
    """Create a new DataFrame object from the old one, keeping only numbers and specified grouping variables."""
    df_out = df_in.select_dtypes(include=["number"])
    for col in group_cols:
        if col not in df_out.columns:
            df_out = pd.concat([df_in[col], df_out], axis=1)
    return df_out

def heatmap_rmse(df, columns, poi=None, data_name='fr_data_mu', criteria='fr_cri_mu', vmax=1.0, percentage=True, seed_average_at="before", save_path="data"):
    if df is None:
        print("heatmap_rmse(): no data!")
        return
    # Prepare data
    df = keep_df_numbers(df, [data_name, criteria])
    # Filter by POI (population of interest)
    if isinstance(poi, list):
        df = df[df['pop_idx'].isin(poi)]
        poi_str = f'poi=' + '-'.join(str(x) for x in poi)
    else:
        poi_str = "poi=all"
    # Take seed-average before getting RMSE, if specified
    if seed_average_at == "before":
        df = df.groupby(columns + ["pop_idx"]).mean().reset_index()
    # Calculate RMSE
    if percentage:
        df['MSE'] = ((df[data_name] - df[criteria])/df[criteria]).pow(2)
    else:
        df['MSE'] = (df[data_name] - df[criteria]).pow(2)
    df["RMSE"] = df["MSE"].pow(1/2)
    df = df.groupby(columns).mean().reset_index()
    file_name = f"RMSE_percentage={percentage}_data={data_name}_{poi_str}"
    os.system(f"mkdir -p {save_path}")
    plots.plot_rbg_heatmap(df, columns, file_name, save_path, vmax)
    df[columns + ["RMSE"]].to_csv(os.path.join(save_path, file_name + ".csv"), index=False)


os.system("rsync -u ../../plots.py .")

folder_in = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()

df_in = load(folder_in)

columns_in = ["rbg_exc", "rbg_pv", "rbg_som", "rbg_vip"]

heatmap_rmse(df_in, columns_in, poi=[0, 1, 2, 3, 4, 5, 6], save_path=folder_in)



