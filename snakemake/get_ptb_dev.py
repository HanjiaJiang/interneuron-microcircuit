import numpy as np
import pandas as pd

df = pd.read_csv("results_pop.csv")

cols = []

for col in df.columns:
    if "ptb_frs-norm" in col:
        cols.append(col)

df_mean = (
    df[["ptb-target", "populations"] + cols]
    .groupby(["ptb-target", "populations"])
    .mean()
    .reset_index()
)

print(df_mean)

df_mean[cols] -= 1.0
df_mean[cols] *= 100.0

df_mean.to_csv("ptb_dev.csv", index=False, float_format="%.1f")
