#!/usr/bin/env python3
"""
Convert progenitor files (KEPLER and MESA) to the format required by GAMER CCSN test problems.
"""

import argparse
import sys

import numpy as np


def convert_KEPLER(file_obj):
    # Read the metadata and column header
    metadata = file_obj.readline()

    column_names = file_obj.readline().strip()
    column_names = [key.strip() for key in column_names.split("  ") if key]

    # Identify the required variables (radius, density, temperature, radial velocity,
    #                                  electron fraction, pressure, and angular velocity)
    keys = [
        "cell outer radius",
        "cell density",
        "cell temperature",
        "cell outer velocity",
        "cell Y_e",
        "cell pressure",
        "cell angular velocity"
    ]
    target_cols = [column_names.index(key) for key in keys]

    # Read the data and extract the required columns
    data_GAMER = []

    for line in file_obj:
        if "wind" in line:
            break

        data_Kepler = [val for val in line.strip().split()]
        data_GAMER.append(
            [float(data_Kepler[idx]) for idx in target_cols]
        )

    data_GAMER = np.array(data_GAMER)

    # Convert cell-face variables to cell-centered values (radius and velocity)
    for key in ["cell outer radius", "cell outer velocity"]:
        idx    = keys.index(key)

        data_GAMER[1:, idx] += data_GAMER[:-1, idx]
        data_GAMER[ :, idx] *= 0.5

    # Add an inner-boundary data point to avoid extrapolation during GAMER IC initialization
    data_GAMER       = np.vstack([data_GAMER[0], data_GAMER])
    data_GAMER[0, 0] = 1.0

    return metadata, data_GAMER


def convert_MESA(file_obj):
    # Physical constants
    R_solar = 6.957e10  # solar radius
    M2CM    = 1e2       # meter to centimeter

    # Read the metadata and column header
    # --> no metadata in MESA files
    metadata = ""

    for _ in range(5):
        file_obj.readline()

    column_names = file_obj.readline().strip().split()

    # Identify the required variables (radius, density, temperature, radial velocity,
    #                                  electron fraction, pressure, and angular velocity)
    keys = [
        "logR",
        "density",
        "temperature",
        "velocity",
        "ye",
        "pressure",
        "omega"
    ]
    target_cols = [column_names.index(key) for key in keys]

    # Read the data and extract the required columns
    data_GAMER = []

    for line in file_obj:
        data_MESA = [val for val in line.strip().split()]
        data_GAMER.append(
            [float(data_MESA[idx]) for idx in target_cols]
        )

    data_GAMER = np.array(data_GAMER)
    data_GAMER = np.flipud(data_GAMER)

    # Convert units (radius and velocity)
    data_GAMER[:, 0]  = R_solar * np.power(10.0, data_GAMER[:, 0])
    data_GAMER[:, 3] *= M2CM

    # Add an inner-boundary data point to avoid extrapolation during GAMER IC initialization
    data_GAMER       = np.vstack([data_GAMER[0], data_GAMER])
    data_GAMER[0, 0] = 1.0

    return metadata, data_GAMER


if __name__ == "__main__":
    # Progenitor model format converter
    converter = {
        "1": convert_KEPLER,
        "2": convert_MESA,
    }

    # Load the command-line parameters
    parser = argparse.ArgumentParser(description="Convert the progenitor model to GAMER-supported format\n")

    parser.add_argument("-f", "--format",    action="store", required=True,  type=str,   dest="format", choices = converter,
                        help="input progenitor model format [1: Heger2005, WH07, Sukhbold2015 2: MESA] [%(default)s]")
    parser.add_argument("-i", "--inputfile", action="store", required=True,  type=str,   dest="input_file",
                        help="path to the input progenitor model [%(default)s]")
    parser.add_argument("-r", "--rmax",      action="store", required=False, type=float, dest="maximum_radius",
                        help="maximum radius to be included, in cm [%(default)e]", default=1e10)

    args=parser.parse_args()

    # Print the command-line arguments
    print("\nCommand-line arguments:")
    print("-" * 50)
    for argv in sys.argv:
        print(argv)
    print("-" * 50 + "\n")

    # Read and store the metadata and data
    with open(args.input_file, "r") as f:
        metadata, data_GAMER = converter[args.format](f)

    # Exclude data beyond the maximum radius
    mask = data_GAMER[:, 0] < args.maximum_radius
    data_GAMER = data_GAMER[mask]

    # Write GAMER-formatted header
    fmt = "{:>21s}" + "{:>25s}" * 6
    header_GAMER  = fmt.format("radius", "density",  "temperature", "radial velocity", "ye",  "pressure", "omega"  ) + "\n"
    header_GAMER += fmt.format("[cm]",   "[g/cm^3]", "[K]",         "[cm/s]",          "[1]", "[bar]",    "[rad/s]")
    header_GAMER  = metadata + header_GAMER

    # Write data to the text file
    fnout = args.input_file + "_GAMER"
    np.savetxt(fnout, data_GAMER, fmt="%23.16e", header=header_GAMER, delimiter="  ")

    print("Progenitor model is converted to the GAMER-formatted file: {}".format(fnout))
