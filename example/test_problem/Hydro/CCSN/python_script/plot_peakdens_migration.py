#!/usr/bin/env python
"""
Plot the temporal evolution of central density for the migration test problem.
"""

import matplotlib
matplotlib.use("Agg")

import numpy as np
import matplotlib.pyplot as plt


# Create the figure object
fig, axes = plt.subplots()
alpha = 0.8


# Load GAMER data and plot
fn = "../Record__CCSN_Properties"

time, rhoc = np.genfromtxt(fn, usecols = [0, 5], unpack = True)
time *= 1e3  # in ms

axes.plot(time, rhoc / 1e14, label = "GAMER", alpha = alpha)


# Reference solution (generated using FLASH 1D simulation)
reference = "../ReferenceSolution/MigrationTest/flash_1d.dat"

if reference:
    time, rhoc = np.genfromtxt(reference, unpack = True)
    time *= 1e3  # in ms

    axes.plot(time, rhoc / 1e14, label = "FLASH", alpha = alpha)


axes.set_xlabel("Time [ms]")
axes.set_ylabel(r"Central Density [$10^{14}$ g cm$^{-3}$]")
axes.legend()

fig.tight_layout()
plt.savefig("Migration_PeakDens.png", dpi = 200)

plt.close(fig)
