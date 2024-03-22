import numpy as np

def gen_segs(begin, end, seg_len):
    return list(
        zip(np.arange(begin, end, seg_len), np.arange(begin, end, seg_len) + seg_len)
    )
