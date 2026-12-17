# This script should run in the same directory as configure.py

PYTHON=python3

${PYTHON} configure.py --model=HYDRO --mhd=false --flu_scheme=MHM --slope=PPM --flux=HLLC \
                       --gravity=true --pot_scheme=SOR --fftw=FFTW3 --unsplit_gravity=false --grep=true \
                       --eos=NUCLEAR --nuc_table=TEMP --nuc_solver=ORIG \
                       --neutrino=LEAKAGE \
                       --hdf5=true --mpi=true --gpu=true --gpu_regcount_flu=255 \
                       --bitwise_reproducibility=true --debug=false --double=false \
                       --libyt=false --libyt_patchgroup=false \
                       "$@"
