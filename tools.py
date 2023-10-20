import os
import copy

import numpy as np
import pandas as pd
from scipy import interpolate
import matplotlib.pyplot as plt


def shift_color(color_in, shift=0.0):
    value = int(color_in.replace("#", ""), 16)
    value += 0x10000 * shift + 0x100 * shift + shift
    return hex(value).replace("0x")


def gen_segs(begin, end, seg_len):
    return list(
        zip(np.arange(begin, end, seg_len), np.arange(begin, end, seg_len) + seg_len)
    )


# Interpolation
def interpol(xs, ys, gain=5, kind="quadratic"):
    func = interpolate.interp1d(xs, ys, kind=kind)
    xs = np.linspace(np.min(xs), np.max(xs), int(len(xs) * gain))
    ys = func(xs)
    return xs, ys
