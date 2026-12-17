#!/usr/bin/env python3
"""
Compute and plot the spherically/azimuthally averaged profiles of the following quantities:

    Density, |Vr|, Ye, Temperature, Pressure, Entropy, Potential
"""

import matplotlib
matplotlib.use("Agg")

import os

import yt
import h5py
import numpy as np
from matplotlib import pyplot as plt

plt.rcParams["font.size"] = 18


## Helper functions
def _yt_addfield_ye(ds):
    """Add the derived electron fraction field ("gas", "ye")"""
    def _ye(field, data):
        return yt.YTArray(data["Ye"].v / data["Dens"].v, "dimensionless")

    ds.add_field(("gas", "ye"), function = _ye,
                 units = "dimensionless", sampling_type = "cell")


def compute_profile(ds, field_list, mode = "spherical",
                    rmin = None, rmax = None, nbin = 128, logscale = True):
    """
    Compute spherically/azimuthally averaged profiles using yt.create_profile().

    The averaging center is assumed to be at the center of the computational domain.

    Parameters
    ----------
    ds : yt.Dataset
        Preloaded yt dataset.
    field_list : list of str
        Names of target fields to profile.
    mode : {"spherical", "azimuthal"}, optional
        Geometry of the profile:
          - "spherical" : spherically averaged profile.
          - "azimuthal" : azimuthally averaged profile around the Z axis.
    rmin : float, optional
        Minimum radial distance for the profile, in code units.
    rmax : float, optional
        Maximum radial distance for the profile, in code units.
    nbin : int, optional
        Number of bins.
    logscale : boolean, optional
        Use logarithmically spaced radial bins.

    Returns
    -------
    radius : numpy.ndarray
        Radial coordinate relative to the domain center, in code units.
    data_cgs : numpy.ndarray
        2D array of mass-weighted profile values in CGS units,
        with shape of (len(radius), len(field_list)).
    """
    ## Checks
    if mode not in ["spherical", "azimuthal"]:
        raise ValueError(f"Unsupported mode: {mode}")

    ## Preparation
    center = ds.domain_center.v

    # Set the maximum radius
    if rmax is None:
        boxsize   = ds.parameters["BoxSize"]

        if mode == "spherical":
            rmax_used = 0.5 * np.sqrt(3) * boxsize
        else:
            rmax_used = 0.5 * np.sqrt(2) * boxsize
    else:
        rmax_used = rmax

    rmax_used = ds.quan(rmax_used, "code_length")

    # Set the coordinate field and source
    if mode == "spherical":
        field_coord = "spherical_radius"
        source      = ds.sphere(center, rmax_used)
    else:
        field_coord = "cylindrical_radius"
        source      = ds.slice(axis = "z", coord = center[2], center = center)

    # Add the Ye derived field
    _yt_addfield_ye(ds)

    ## Set up the parameters passed to yt.create_profile()
    kwargs_profile = dict()

    if rmin is None:
        if logscale:
            rmin = ds.index.get_smallest_dx()
        else:
            rmin = 0.0

    _ = kwargs_profile.setdefault("units",        {field_coord: "code_length"})
    _ = kwargs_profile.setdefault("logs",         {field_coord: logscale})
    _ = kwargs_profile.setdefault("weight_field", ("gas", "cell_mass"))
    _ = kwargs_profile.setdefault("extrema",      {field_coord: (rmin, rmax_used)})
    _ = kwargs_profile.setdefault("n_bins",       nbin)

    ## Create profile, remove empty bins, and convert data into the CGS unit
    profile = yt.create_profile(source, field_coord, field_list, **kwargs_profile)

    mask     = (profile.weight != 0.0)
    radius   = profile.x[mask].v
    data_cgs = np.column_stack([profile[field][mask].in_cgs().v
                                for field in field_list])

    return radius, data_cgs


def plot_profile(fn, field_list, field_label = None, mode = "spherical", time_bounce = None,
                 rmin = None, rmax = None, nbin = 128, logscale = True):
    """
    Plot the spherically/azimuthally averaged profiles of the specified fields, assuming seven fields.

    Parameters
    ----------
    fn : str
        Path to the GAMER HDF5 snapshot.
    field_list : list of str
        Names of target fields to profile.
    field_label : list of str
        Display labels corresponding to the specified fields.
    mode : str, optional
        Geometry of the profile:
          - "spherical" : spherically averaged profile.
          - "azimuthal" : azimuthally averaged profile around the Z axis.
    time_bounce : float, optional
        Bounce time in milliseconds.
    rmin : float, optional
        Minimum radial distance for the profile, in code units.
    rmax : float, optional
        Maximum radial distance for the profile, in code units.
    nbin : int, optional
        Number of bins.
    logscale : boolean, optional
        Use logarithmically spaced radial bins.
    """
    if field_label is None:
        field_label = field_list

    ds = yt.load(fn)

    ## Obtain required quantities
    # Get the physical time in ms
    time_code2ms = ds.time_unit.to("ms").v
    time = ds.parameters["Time"][0] * time_code2ms

    # Get the bounce time in ms
    if time_bounce is None:
        with h5py.File(fn, "r") as h5obj:
            time_bounce = h5obj["User"]["UserPara"]["CCSN_BounceTime"] * time_code2ms

    if time_bounce > 0.0:
        time_pb  = time - time_bounce
        time_str = r"$t_\mathrm{pb}$ = " + "{:>7.2f} ms".format(time_pb)
    else:
        time_str = r"$t$ = " + "{:>7.2f} ms".format(time)

    # Get the snapshot index
    fnidx = os.path.basename(fn).rsplit("_", 1)[1]
    fnidx = int(fnidx)

    ## Compute the profile
    radius, data_profile = compute_profile(ds, field_list, mode, rmin, rmax, nbin, logscale)
    radius_km = radius * ds.length_unit.to("km").v

    ## Visualization
    lw = 3

    fig, axes  = plt.subplots(figsize = (20, 16), ncols = 3, nrows = 3)
    axes_ravel = axes.ravel()

    for ax, data, field in zip(axes_ravel, data_profile.T, field_list):
        # Convert radial velocity to the absolute values
        if field == "radial_velocity":
            data = np.abs(data)

        ax.semilogx(radius_km, data, lw = lw)

    # Add label
    for ax, label in zip(axes_ravel, field_label):
        ax.set_xlabel("Radius (km)")
        ax.set_ylabel(label)

    # Set the yscale of |Vr| to symlog
    axes_ravel[1].set_yscale("symlog")

    # Remove unnecessary axes
    fig.delaxes(axes_ravel[-2])
    fig.delaxes(axes_ravel[-1])

    # Add title
    fig.tight_layout()

    fig.subplots_adjust(top = 0.94)
    fig.suptitle(time_str)

    ## Save figure
    # Linear scale
    fnout = "CCSN_Profile_{}_linear_{:06d}.png".format(mode, fnidx)
    plt.savefig(fnout, dpi = 200)

    # Switch to log scale for density, temperature, and pressure
    for ax, field in zip(axes_ravel, field_list):
        if field in ["density", "Temp", "pressure"]:
            ax.set_yscale("log")

    fnout = "CCSN_Profile_{}_log_{:06d}.png".format(mode, fnidx)
    fig.savefig(fnout, dpi = 200)

    plt.close(fig)


# Setting
fn = "../Data_000000"

field_list = [
    "density",
    "radial_velocity",
    "ye",
    "Temp",
    "pressure",
    "Entr",
    "Pote",
]

field_label = [
    "Density",
    "|Vr|",
    "Ye",
    "Temperature",
    "Pressure",
    "Entropy",
    "Potential",
]

mode = "spherical"
rmin = None  # in code units
rmax = 3000  # in code units
nbin = 128
logscale = True


# Plot
plot_profile(fn, field_list, field_label, mode = "spherical",
             rmin = rmin, rmax = rmax, nbin = nbin, logscale = logscale)

plot_profile(fn, field_list, field_label, mode = "azimuthal",
             rmin = rmin, rmax = rmax, nbin = nbin, logscale = logscale)
