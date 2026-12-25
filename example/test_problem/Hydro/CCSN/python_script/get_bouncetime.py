#!/usr/bin/env python3
"""
Get the bounce time from HDF5 snapshots
"""

import os
from glob import glob

import h5py


# Get all available GAMER HDF5 snapshots
path_data = ".."

fn_fmt  = os.path.join(path_data, "Data_" + "[0-9]" * 6)
fn_list = glob(fn_fmt)
fn_list.sort()


# Get the bounce time
if fn_list:
    fn = fn_list[-1]

    with h5py.File(fn, "r") as h5obj:
        time_bounce = h5obj["User"]["UserPara"]["CCSN_BounceTime"]

    print(f"Bounce Time: {time_bounce} code units")
