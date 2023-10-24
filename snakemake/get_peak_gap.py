import numpy as np
import pandas as pd

df = pd.read_csv("results_pop.csv")

df_peak_gap = df[["populations", "th-latency_peak_gap"]]

df_mean = df_peak_gap.groupby(["populations"]).mean().reset_index()

print(df_mean)

df_mean.to_csv("peak_gap.csv", index=False, float_format="%.2f")
