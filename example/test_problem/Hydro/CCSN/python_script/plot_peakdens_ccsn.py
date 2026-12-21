#!/usr/bin/env python3
"""
Plot the temporal evolution of central density for CCSN simulations.
"""

import matplotlib
matplotlib.use("Agg")

import os
from glob import glob

import numpy as np
import matplotlib.pyplot as plt


# Create the figure object
fig, axes = plt.subplots()
alpha = 0.8


# Retrieve the bounce time from Record__CCSN_BounceTime
fn = "../Record__CCSN_BounceTime"

if os.path.exists(fn):
    with open(fn, "r") as f:
        data = f.read().strip().split()
        time_bounce = float(data[-2]) * 1e3  # in ms
else:
    time_bounce = -1.0


# Load data and plot
fn = "../Record__CCSN_Properties"

time, rhoc = np.genfromtxt(fn, usecols = [0, 5], unpack = True)
time *= 1e3  # in ms

if time_bounce > 0:
    time -= time_bounce  # postbounce time

axes.plot(time, rhoc, label = "GAMER", alpha = alpha)


# Reference solution
reference = ""

if reference:
    # assume FLASH data here
    time, rhoc = np.genfromtxt(reference, usecols = [0, 16], unpack = True)
    time *= 1e3  # in ms

    axes.plot(time, rhoc, label = "FLASH", alpha = alpha)


if time_bounce > 0:
    axes.set_xlabel("Time after Bounce [ms]")
else:
    axes.set_xlabel("Time[ms]")
axes.set_ylabel(r"Central Density [g cm$^{-3}$]")
axes.set_yscale("log")
axes.legend()

fig.tight_layout()
plt.savefig("CCSN_PeakDens.png", dpi = 200)

plt.close(fig)
