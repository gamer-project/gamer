#!/usr/bin/env python3
"""
Plot the temporal evolution of GW strains and spectrograms, and the amplitude density spectrum.
"""

import matplotlib
matplotlib.use("Agg")

import numpy as np
from scipy.signal import medfilt
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable

from lib_gw import calc_amplitude, calc_strain, calc_spectrum, calc_spectrogram


# Helper functions
def get_gw_strain(fn, theta, phi, dist = 10.0, mode = "plus"):
    """
    Get the GW strain from the given viewing angle.

    Parameters
    ----------
    phi : float
        Azimuthal observation angle, in radians.
    theta : float
        Polar observation angle, in radians.
    dist : float, optional
        Distance to the observer, in kpc.
    mode : str, optional
      - "plus"  : include the plus-polarization mode only.
      - "cross" : include the cross-polarization mode only.
      - "both"  : include both the plus- and cross-polarization.

    Returns
    -------
    time : numpy.ndarray
        Time stamps, in second.
    strain : numpy.ndarray
        GW strain.
    """
    if mode not in ["plus", "cross", "both"]:
        raise ValueError(f"Unsupported mode: {mode}")

    ## Get GW data
    # --> Note the factor G/c^2 is included in the output Ixx, Ixy, Ixz, Iyy, Iyz, and Izz
    data = np.genfromtxt(fn)

    # Remove duplicate using simulation step, retaining the latest occurrence
    _, idx = np.unique(data[::-1, 1], return_index = True)
    data   = data[::-1, :][idx]

    time = data[:, 0]
    Ixx  = data[:, 2]
    Ixy  = data[:, 3]
    Ixz  = data[:, 4]
    Iyy  = data[:, 5]
    Iyz  = data[:, 6]
    Izz  = data[:, 7]

    A_plus, A_cross = calc_amplitude(Ixx, Ixy, Ixz, Iyy, Iyz, Izz, phi, theta)

    if   mode == "plus":
        strain = calc_strain(A_plus, None,    dist = dist)
    elif mode == "cross":
        strain = calc_strain(None,   A_cross, dist = dist)
    else:
        strain = calc_strain(A_plus, A_cross, dist = dist)

    return time, strain


# Setting
fn = "../Record__QuadMom_2nd"

theta = 0.5 * np.pi
phi   = 0.0
dist  = 10.0
mode  = "plus"

#time_bounce = 0.0
time_bounce = 0.468
fs = 1e4
num_smooth = 5

fmin = 100
fmax = 2100

vmin = -23
vmax = -21


# Get GW strain
gw_time, gw_strain = get_gw_strain(fn, theta, phi, dist, mode)


# Plot the GW strain
fig, axes = plt.subplots()

time   = (gw_time - time_bounce) * 1e3  # in ms
strain = gw_strain * 1e21

axes.plot(time, strain)

axes.set_xlabel("Time [ms]")
axes.set_ylabel(r"$10^{21}h$")
axes.set_xlim(-5, None)
axes.axhline(0.0, c = "k", ls = "dashed", zorder = -1)

fig.tight_layout()
fig.savefig("CCSN_GW_strain.png", dpi = 200)

plt.close()


# Plot the GW spectrogram
time, freq, spec = calc_spectrogram(gw_time, gw_strain, fs = fs)

mask     = (freq >= fmin) & (freq <= fmax)
time     = (time - time_bounce) * 1e3  # in ms
freq     = freq[mask]
spec_log = np.log10(spec[mask, :])


fig, axes = plt.subplots()

img = axes.pcolormesh(time, freq, spec_log,
                      vmin = vmin, vmax = vmax, rasterized = True)

axes.set_xlabel("Time [ms]")
axes.set_ylabel("Frequency [Hz]")
axes.set_xlim(-5, None)

axes_divider = make_axes_locatable(axes)
axes_right = axes_divider.append_axes("right", size = "3%", pad = "1%")

cb = fig.colorbar(img, cax = axes_right, orientation = "vertical")
cb_label = r"$\log_{10}($h$)$"
cb.set_label(cb_label, labelpad = 12)

fig.tight_layout()
fig.savefig("CCSN_GW_spectrogram.png", dpi = 300)

plt.close()


# Plot GW ASD
mask   = (gw_time >= time_bounce)
time   = gw_time  [mask]
strain = gw_strain[mask]

freq, asd = calc_spectrum(time, strain, fs = fs)

# Smooth the spectrum
if num_smooth > 1:
    asd = medfilt(asd, num_smooth)

# Customize the output for display
mask = (freq >= fmin) & (freq <= fmax)
freq = freq[mask]
asd  = asd [mask]


fig, axes = plt.subplots()

axes.loglog(freq, asd)
axes.set_xlabel("Frequency [Hz]")
axes.set_ylabel(r"Amplitude Spectral Density [Hz$^{-1/2}$]")

# Save figure
fig.tight_layout()
fig.savefig("CCSN_GW_ASD.png", dpi = 200)

plt.close()
