import os
import copy
import json

import numpy as np
import pandas as pd
from scipy import interpolate
import matplotlib.pyplot as plt


# Helpers for recording parameters that include arrays
class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return json.JSONEncoder.default(self, obj)

def save_params(params, fnames, data_path):
    for i, fname in enumerate(fnames):
        fpath = os.path.join(data_path, fname)
        out_file = open(fpath, "w")
        json.dump(params[i], out_file, indent=4, cls=NumpyEncoder)
        out_file.close()

def save_rtf(btime, stime, mtime, spath):
    print(f"Build time & RTF: {btime:.3f} & {1000*btime/mtime:.3f}")
    print(f"Simulate time & RTF: {stime:.3f} & {1000*stime/mtime:.3f}")
    print(f"Total time & RTF: {btime+stime:.3f} & {1000*(btime+stime)/mtime:.3f}")
    with open(spath, "w") as f:
        f.write(
            "build_time,simulate_time,total_time,build_rtf,simulate_rtf,total_rtf\n"
        )
        f.write(
            f"{btime},{stime},{btime+stime},{1000*btime/mtime},{1000*stime/mtime},{1000*(btime+stime)/mtime}\n"
        )

def save_code(data_path):
    os.system(f"rsync -a *.py {data_path}")
    os.system(f"rsync -a model analysis biology {data_path}")


# Interpolation
def interpol(xs, ys, gain=5, kind="quadratic"):
    func = interpolate.interp1d(xs, ys, kind=kind)
    xs = np.linspace(np.min(xs), np.max(xs), int(len(xs) * gain))
    ys = func(xs)
    return xs, ys

# (debug)
def clean(dpath, dev_list):
    if os.path.isdir(dpath):
        for dev in dev_list:
            dev_fname = f"{dev}*.dat"
            os.system(f"rm -f {os.path.join(dpath, dev_fname)}")
            os.system(f"rm -f {os.path.join(dpath, 'static', dev_fname)}")
