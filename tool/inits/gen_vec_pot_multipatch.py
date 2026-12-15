"""
This file generates a toy vector potential with locally-refined patches for
import into GAMER using the OPT__INIT_BFIELD_BYVECPOT=1 parameter. It is the
multi-patch analogue of gen_vec_pot.py. It does the following:

1. Generates a uniform root-level coordinate grid covering the simulation domain
2. Generates a number of refined patches ("sub-boxes") of the domain, each on its
   own uniform grid with a finer cell size and tagged with its refinement "level"
3. Evaluates an analytic vector potential on every grid
4. Saves everything to a single HDF5 file

File layout:

* Root level: datasets x, y, z, magnetic_vector_potential_{x,y,z} (exactly as
  in gen_vec_pot.py), plus the integer attribute "num_patches"
* One group per patch named patch_0000, patch_0001, ... each containing its own
  x, y, z, magnetic_vector_potential_{x,y,z} datasets and the integer attribute
  "level" (1 = refines the root grid, 2 = refines a level-1 patch, etc.)

Notes on how GAMER uses the patches:

* Patches are flat, independent entries. Nesting is determined purely from
  coordinates, so a level-2 patch should lie inside a level-1 patch.
* Patches at the same level must not overlap.
* At each point GAMER uses the data from the finest patch containing it, with
  no blending. Each patch must therefore hold the final vector potential values
  (not a correction), here evaluated from the same analytic function as the
  root grid so that the data are consistent across patch boundaries.
* Just like the root grid, each patch needs a buffer of cells on every side
  because derivatives are taken to get B. GAMER only uses a patch at points
  at least one cell away from its edge, so the buffer (3 cells of the patch's
  own resolution) is added outside the region you want refined.

The units of the vector potential and the coordinate arrays should be the same
as those used in GAMER. So:

* coordinates are in UNIT_L
* vector potential components are in UNIT_B*UNIT_L = sqrt(4*pi*UNIT_P)*UNIT_L
  where UNIT_P = UNIT_M/UNIT_L/UNIT_T**2

The file should also be named "B_IC" for GAMER to recognize it.

It requires NumPy, h5py, and HDF5 to be installed.
"""

import h5py
import numpy as np

# Number of buffer cells added on each side of every grid

NBUF = 3


def vector_potential(xx, yy, zz):
    """
    Toy vector potential: the smooth polynomial from gen_vec_pot.py plus a
    small-scale Gaussian feature centered in the box, which is the reason to
    refine there.
    """
    s = 0.05
    g = 0.1*np.exp(-((xx-0.5)**2 + (yy-0.5)**2 + (zz-0.5)**2)/(2.0*s*s))

    Ax = 3.0*yy*zz*zz + g
    Ay = 2.0*xx*xx*zz + g
    Az = yy*yy*xx + g
    return Ax, Ay, Az


def make_grid(le, re, ncell):
    """
    Cell-centered coordinates for a uniform grid covering [le, re] with ncell
    cells per dimension, extended by NBUF cells on each side. Returns the 1-D
    coordinate arrays and the cell sizes.
    """
    le = np.asarray(le, dtype='float64')
    re = np.asarray(re, dtype='float64')
    ncell = np.asarray(ncell, dtype='int')
    delta = (re-le)/ncell
    coords = []
    for i in range(3):
        coords.append(le[i] + (np.arange(-NBUF, ncell[i]+NBUF)+0.5)*delta[i])
    return coords, delta


def write_grid(group, coords):
    """Evaluate the vector potential on a grid and write it to an HDF5 group"""
    x, y, z = coords
    xx, yy, zz = np.meshgrid(x, y, z, sparse=False, indexing='ij')
    Ax, Ay, Az = vector_potential(xx, yy, zz)

    group.create_dataset("x", data=x)
    group.create_dataset("y", data=y)
    group.create_dataset("z", data=z)
    group.create_dataset("magnetic_vector_potential_x", data=Ax)
    group.create_dataset("magnetic_vector_potential_y", data=Ay)
    group.create_dataset("magnetic_vector_potential_z", data=Az)


# Left edge and right edge coordinates of the desired simulation domain
# which will be used in GAMER, and the root-level number of cells.

le = np.zeros(3)
re = np.ones(3)
root_dims = np.array([64]*3, dtype='int')

# Refinement patches. Each entry gives the refinement level, the left/right
# edge of the region to be refined, and its resolution as a refinement factor
# relative to the root grid. Patches should be aligned with the cell
# boundaries of the grid they refine to keep the setup tidy, which is the case
# here: the root cell size is 1/64, so [0.25, 0.75] covers cells 16-48.
#
# Here we nest a level-2 patch inside a level-1 patch. Remember that GAMER uses
# a patch only one cell inside its buffered edge, so refined regions should
# sit a few cells inside the patch they are nested in.

patches = [
    dict(level=1, le=[0.25]*3,  re=[0.75]*3,  factor=2),
    dict(level=2, le=[0.375]*3, re=[0.625]*3, factor=4),
]

# Write the ICs to an HDF5 file

with h5py.File("B_IC", "w") as f:

    # Root-level grid, with its buffer

    coords, _ = make_grid(le, re, root_dims)
    write_grid(f, coords)

    # Number of patches

    f.attrs["num_patches"] = np.int32(len(patches))

    # Refinement patches

    for p, patch in enumerate(patches):
        plE = np.array(patch["le"], dtype='float64')
        prE = np.array(patch["re"], dtype='float64')

        # Cell size = root cell size / factor, so the number of cells in the
        # patch is (width of patch) / (cell size)

        dx = (re-le)/root_dims/patch["factor"]
        ncell = np.rint((prE-plE)/dx).astype('int')

        coords, _ = make_grid(plE, prE, ncell)

        g = f.create_group("patch_%04d" % p)
        g.attrs["level"] = np.int32(patch["level"])
        write_grid(g, coords)
