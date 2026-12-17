#!/usr/bin/env python3
"""
Plot 2D field distributions with and without grid annotations.
"""

import matplotlib
matplotlib.use("Agg")

import os
from glob import glob

import yt
import h5py


# Helper functions
def _yt_addfield_ye(ds):
    """Add the derived electron fraction field ("gas", "ye")"""
    def _ye(field, data):
        return yt.YTArray(data["Ye"].v / data["Dens"].v, "dimensionless")

    ds.add_field(("gas", "ye"), function = _ye,
                 units = "dimensionless", sampling_type = "cell")


def plot_slice(fn, field_list, direction, time_bounce = None,
               field_zlim = None, field_logscale = None, zoom = 1,
               fmt_figout = "CCSN_Slice_{}_{}_{:06d}"):
    """
    Generate 2D slice plots with and without grid annotations using yt.SlicePlot()

    Parameters
    ----------
    fn : str
        Path to the GAMER HDF5 snapshot.
    field_list : list of str
        Names of target fields.
    direction : int, str, or 3-element sequence of floats
        Normal vector to the slice.
    time_bounce : float, optional
        Bounce time in milliseconds.
    field_zlim : dict, optional
        Dictionary specifying the display range (vmin, vmax) for each field.
    field_logscale : dict, optional
        Dictionary specifying whether each field should be displayed on a logarithmic scale.
    zoom : float, optional
        Zoom-in factor.
    fmt_figout : str, optional
        Filename format of output figure.
        Placeholders are in order of field, direction, and file index.
    """
    ## Preparation
    if field_zlim is None:
        field_zlim = dict()

    if field_logscale is None:
        field_logscale = dict()

    fontsize = 20

    ds = yt.load(fn)

    # Add the derived Ye field
    if "ye" in field_list:
        _yt_addfield_ye(ds)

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

    ## Plot
    for field in field_list:
        zlim     = field_zlim.get(field, ["min", "max"])
        logscale = field_logscale.get(field, None)

        # Slice plot without grid
        slc = yt.SlicePlot(ds, direction, field, center = "c", fontsize = fontsize)

        slc.annotate_title(time_str)
        slc.zoom(zoom)
        slc.set_zlim(field, *zlim)

        if logscale is not None:
            slc.set_log(field, logscale)

        fnout = fmt_figout.format(field, direction, fnidx) + ".png"
        slc.save(fnout)

        # Slice plot with grid
        slc.annotate_grids()

        fnout = fmt_figout.format(field, direction, fnidx) + "_grid.png"
        slc.save(fnout)

        # Free memory
        del slc

    # Free memory
    del ds


# Setting
path_data = ".."

field_list = [
    "density",
    "ye",
    "Entr",
]

field_zlim = {
    "density": (1.0e8, 5.0e14),
    "ye"     : (0.1, 0.5),
    "Entr"   : (3, 10),
}

field_logscale = {
    "density": True,
    "ye"     : False,
    "Entr"   : False,
}

direction = "z"
zoom = 100

# Get all available GAMER HDF5 snapshots
fn_fmt  = os.path.join(path_data, "Data_" + "[0-9]" * 6)
fn_list = glob(fn_fmt)
fn_list.sort()

# Plot
for fn in fn_list:
    plot_slice(fn, field_list, direction,
               field_zlim = None, field_logscale = field_logscale, zoom = zoom)


# Generate animations
fmt_fnout  = "CCSN_Slice_{}_{}"  # in order of field and direction

framerate = 8
ffmpeg_opt_list = [
    "-vcodec libx264",
    "-pix_fmt yuv420p",
    "-vf pad='ceil(iw/2)*2:ceil(ih/2)*2'",
]

ffmpeg_opt_list_multi = [
    "-filter_complex",
    "'[0:v]pad=ceil(iw/2)*2:ceil(ih/2)*2[left];",
    "[1:v]pad=ceil(iw/2)*2:ceil(ih/2)*2[right];",
    "[left][right]hstack=inputs=2'",
]

if False:
    for field in field_list:
        fnin_wogrid = fmt_fnout.format(field, direction) + "_%06d.png"
        fnin_wgrid  = fmt_fnout.format(field, direction) + "_%06d_grid.png"

        ffmpeg_opt = " ".join(ffmpeg_opt_list)

        # Slice plot without grid
        fnout = fmt_fnout.format(field, direction) + ".mp4"
        cmd = f"ffmpeg -r {framerate} -i {fnin_wogrid} {ffmpeg_opt} {fnout}"
        print(cmd)
        os.system(cmd)

        # Slice plot with grid
        fnout = fmt_fnout.format(field, direction) + "_grid.mp4"
        cmd = f"ffmpeg -r {framerate} -i {fnin_wgrid} {ffmpeg_opt} {fnout}"
        print(cmd)
        os.system(cmd)

        # Slice plot with and without grid
        fnout = fmt_fnout.format(field, direction) + "_both.mp4"
        ffmpeg_opt = " ".join(ffmpeg_opt_list[:2] + ffmpeg_opt_list_multi)

        cmd = f"ffmpeg -r {framerate} -i {fnin_wogrid} -r {framerate} -i {fnin_wgrid} {ffmpeg_opt} {fnout}"
        print(cmd)
        os.system(cmd)
