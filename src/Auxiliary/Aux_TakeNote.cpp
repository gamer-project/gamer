#include "GAMER.h"
#include "CUFLU.h"
#ifdef GRAVITY
#include "CUPOT.h"
#endif
#include <sched.h>
#include "time.h"

static int get_cpuid();




//-------------------------------------------------------------------------------------------------------
// Function    :  Aux_TakeNote
// Description :  Record simulation parameters and the content in the file "Input__Note" to the
//                note file "Record__Note"
//-------------------------------------------------------------------------------------------------------
void Aux_TakeNote()
{

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "Aux_TakeNote ...\n" );


   FILE *Note;
   char FileName[2*MAX_STRING];
   sprintf( FileName, "%s/Record__Note", OUTPUT_DIR );


   if ( MPI_Rank == 0 )
   {
      if ( Aux_CheckFileExist(FileName) )
         Aux_Message( stderr, "WARNING : file \"%s\" already exists !!\n", FileName );

//    copy the content in the file "Input__Note"
      Note = fopen( FileName, "a" );
      fprintf( Note, "\n\n\nSimulation Notes\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fclose( Note );

      char Command[2*MAX_STRING];
      sprintf( Command, "cat ./Input__Note >> %s/Record__Note", OUTPUT_DIR );
      system( Command );

      Note = fopen( FileName, "a" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the simulation options in the Makefile (numerical schemes)
      fprintf( Note, "Makefile Options (numerical schemes)\n" );
      fprintf( Note, "***********************************************************************************\n" );

//    a. options for all models
#     if   ( MODEL == HYDRO )
      fprintf( Note, "MODEL                           HYDRO\n" );
#     elif ( MODEL == ELBDM )
      fprintf( Note, "MODEL                           ELBDM\n" );
#     elif ( MODEL == PAR_ONLY )
      fprintf( Note, "MODEL                           PAR_ONLY\n" );
#     else
      fprintf( Note, "MODEL                           UNKNOWN\n" );
#     endif // MODEL

#     ifdef GRAVITY
      fprintf( Note, "GRAVITY                         ON\n" );
#     else
      fprintf( Note, "GRAVITY                         OFF\n" );
#     endif

#     ifdef GRAVITY
#     if   ( POT_SCHEME == SOR )
      fprintf( Note, "POT_SCHEME                      SOR\n" );
#     elif ( POT_SCHEME == MG )
      fprintf( Note, "POT_SCHEME                      MG\n" );
#     elif ( POT_SCHEME == OPTION_NONE )
      fprintf( Note, "POT_SCHEME                      OPTION_NONE\n" );
#     else
      fprintf( Note, "POT_SCHEME                      UNKNOWN\n" );
#     endif

#     ifdef STORE_POT_GHOST
      fprintf( Note, "STORE_POT_GHOST                 ON\n" );
#     else
      fprintf( Note, "STORE_POT_GHOST                 OFF\n" );
#     endif

#     ifdef UNSPLIT_GRAVITY
      fprintf( Note, "UNSPLIT_GRAVITY                 ON\n" );
#     else
      fprintf( Note, "UNSPLIT_GRAVITY                 OFF\n" );
#     endif

#     ifdef GREP
      fprintf( Note, "GREP                            ON\n" );
#     else
      fprintf( Note, "GREP                            OFF\n" );
#     endif
#     endif // #ifdef GRAVITY

#     ifdef COMOVING
      fprintf( Note, "COMOVING                        ON\n" );
#     else
      fprintf( Note, "COMOVING                        OFF\n" );
#     endif

#     ifdef PARTICLE
      fprintf( Note, "PARTICLE                        ON\n" );
#     else
      fprintf( Note, "PARTICLE                        OFF\n" );
#     endif

#     ifdef SUPPORT_GRACKLE
      fprintf( Note, "SUPPORT_GRACKLE                 ON\n" );
#     else
      fprintf( Note, "SUPPORT_GRACKLE                 OFF\n" );
#     endif

//    b. options in HYDRO
#     if   ( MODEL == HYDRO )

#     if   ( FLU_SCHEME == RTVD )
      fprintf( Note, "FLU_SCHEME                      RTVD\n" );
#     elif ( FLU_SCHEME == MHM )
      fprintf( Note, "FLU_SCHEME                      MHM\n" );
#     elif ( FLU_SCHEME == MHM_RP )
      fprintf( Note, "FLU_SCHEME                      MHM with Riemann prediction\n" );
#     elif ( FLU_SCHEME == CTU )
      fprintf( Note, "FLU_SCHEME                      CTU\n" );
#     elif ( FLU_SCHEME == OPTION_NONE )
      fprintf( Note, "FLU_SCHEME                      OPTION_NONE\n" );
#     else
      fprintf( Note, "FLU_SCHEME                      UNKNOWN\n" );
#     endif

#     if   ( LR_SCHEME == PLM )
      fprintf( Note, "LR_SCHEME                       PLM\n" );
#     elif ( LR_SCHEME == PPM )
      fprintf( Note, "LR_SCHEME                       PPM\n" );
#     elif ( LR_SCHEME == OPTION_NONE )
      fprintf( Note, "LR_SCHEME                       OPTION_NONE\n" );
#     else
      fprintf( Note, "LR_SCHEME                       UNKNOWN\n" );
#     endif

#     if   ( RSOLVER == EXACT )
      fprintf( Note, "RSOLVER                         EXACT\n" );
#     elif ( RSOLVER == ROE )
      fprintf( Note, "RSOLVER                         ROE\n" );
#     elif ( RSOLVER == HLLE )
      fprintf( Note, "RSOLVER                         HLLE\n" );
#     elif ( RSOLVER == HLLC )
      fprintf( Note, "RSOLVER                         HLLC\n" );
#     elif ( RSOLVER == HLLD )
      fprintf( Note, "RSOLVER                         HLLD\n" );
#     elif ( RSOLVER == OPTION_NONE )
      fprintf( Note, "RSOLVER                         OPTION_NONE\n" );
#     else
      fprintf( Note, "RSOLVER                         UNKNOWN\n" );
#     endif

#     if   ( DUAL_ENERGY == DE_ENPY )
      fprintf( Note, "DUAL_ENERGY                     DE_ENPY\n" );
#     elif ( DUAL_ENERGY == DE_EINT )
      fprintf( Note, "DUAL_ENERGY                     DE_EINT\n" );
#     elif ( DUAL_ENERGY == OPTION_NONE )
      fprintf( Note, "DUAL_ENERGY                     OPTION_NONE\n" );
#     else
      fprintf( Note, "DUAL_ENERGY                     UNKNOWN\n" );
#     endif

#     ifdef MHD
      fprintf( Note, "MHD                             ON\n" );
#     else
      fprintf( Note, "MHD                             OFF\n" );
#     endif

#     ifdef SRHD
      fprintf( Note, "SRHD                            ON\n" );
#     else
      fprintf( Note, "SRHD                            OFF\n" );
#     endif

#     ifdef COSMIC_RAY
      fprintf( Note, "COSMIC_RAY                      ON\n" );
#     ifdef CR_DIFFUSION
      fprintf( Note, "CR_DIFFUSION                    ON\n" );
#     else
      fprintf( Note, "CR_DIFFUSION                    OFF\n" );
#     endif
#     else // #ifdef COSMIC_RAY
      fprintf( Note, "COSMIC_RAY                      OFF\n" );
#     endif // #ifdef COSMIC_RAY ... else ...

#     ifdef VISCOSITY
      fprintf( Note, "VISCOSITY                       ON\n" );
#     else
      fprintf( Note, "VISCOSITY                       OFF\n" );
#     endif

#     ifdef CONDUCTION
      fprintf( Note, "CONDUCITON                      ON\n" );
#     else
      fprintf( Note, "CONDUCTION                      OFF\n" );
#     endif

#     if   ( EOS == EOS_GAMMA )
      fprintf( Note, "EOS                             EOS_GAMMA\n" );
#     elif ( EOS == EOS_ISOTHERMAL )
      fprintf( Note, "EOS                             EOS_ISOTHERMAL\n" );
#     elif ( EOS == EOS_NUCLEAR )
      fprintf( Note, "EOS                             EOS_NUCLEAR\n" );
#     if   ( NUC_TABLE_MODE == NUC_TABLE_MODE_TEMP )
      fprintf( Note, "NUC_TABLE_MODE                  NUC_TABLE_MODE_TEMP\n" );
#     elif ( NUC_TABLE_MODE == NUC_TABLE_MODE_ENGY )
      fprintf( Note, "NUC_TABLE_MODE                  NUC_TABLE_MODE_ENGY\n" );
#     else
      fprintf( Note, "NUC_TABLE_MODE                  UNKNOWN\n" );
#     endif
#     if   ( NUC_EOS_SOLVER == NUC_EOS_SOLVER_ORIG )
      fprintf( Note, "NUC_EOS_SOLVER                  NUC_EOS_SOLVER_ORIG\n" );
#     elif ( NUC_EOS_SOLVER == NUC_EOS_SOLVER_LUT )
      fprintf( Note, "NUC_EOS_SOLVER                  NUC_EOS_SOLVER_LUT\n" );
#     elif ( NUC_EOS_SOLVER == NUC_EOS_SOLVER_DIRECT )
      fprintf( Note, "NUC_EOS_SOLVER                  NUC_EOS_SOLVER_DIRECT\n" );
#     else
      fprintf( Note, "NUC_EOS_SOLVER                  UNKNOWN\n" );
#     endif
#     elif ( EOS == EOS_TAUBMATHEWS )
      fprintf( Note, "EOS                             EOS_TAUBMATHEWS\n" );
#     elif ( EOS == EOS_TABULAR )
      fprintf( Note, "EOS                             EOS_TABULAR\n" );
#     elif ( EOS == EOS_COSMIC_RAY )
      fprintf( Note, "EOS                             EOS_COSMIC_RAY\n" );
#     elif ( EOS == EOS_USER )
      fprintf( Note, "EOS                             EOS_USER\n" );
#     else
      fprintf( Note, "EOS                             UNKNOWN\n" );
#     endif

#     ifdef BAROTROPIC_EOS
      fprintf( Note, "BAROTROPIC_EOS                  ON\n" );
#     else
      fprintf( Note, "BAROTROPIC_EOS                  OFF\n" );
#     endif

#     ifdef NEUTRINO_SCHEME
#     if   ( NEUTRINO_SCHEME == LIGHTBULB )
      fprintf( Note, "NEUTRINO_SCHEME                 LIGHTBULB\n" );
#     elif ( NEUTRINO_SCHEME == IDSA )
      fprintf( Note, "NEUTRINO_SCHEME                 IDSA\n" );
#     elif ( NEUTRINO_SCHEME == M1 )
      fprintf( Note, "NEUTRINO_SCHEME                 M1\n" );
#     elif ( NEUTRINO_SCHEME == LEAKAGE )
      fprintf( Note, "NEUTRINO_SCHEME                 LEAKAGE\n" );
#     else
      fprintf( Note, "NEUTRINO_SCHEME                 UNKNOWN\n" );
#     endif
#     else // #ifdef NEUTRINO_SCHEME
      fprintf( Note, "NEUTRINO_SCHEME                 OFF\n" );
#     endif // #ifdef NEUTRINO_SCHEME ... else ...

//    c. options in ELBDM
#     elif ( MODEL == ELBDM )

//    c1. options in ELBDM_HYBRID
#     if   ( ELBDM_SCHEME == ELBDM_HYBRID )
      fprintf( Note, "ELBDM_SCHEME                    ELBDM_HYBRID\n" );
#     elif ( ELBDM_SCHEME == ELBDM_WAVE )
      fprintf( Note, "ELBDM_SCHEME                    ELBDM_WAVE\n" );
#     else
#     error : ERROR : unsupported ELBDM_SCHEME !!
#     endif

#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
#     if   ( HYBRID_SCHEME == HYBRID_UPWIND )
      fprintf( Note, "HYBRID_SCHEME                   UPWIND\n" );
#     elif ( HYBRID_SCHEME == HYBRID_FROMM )
      fprintf( Note, "HYBRID_SCHEME                   FROMM\n" );
#     elif ( HYBRID_SCHEME == HYBRID_MUSCL )
      fprintf( Note, "HYBRID_SCHEME                   MUSCL\n" );
#     else
#     error : ERROR : unsupported HYBRID_SCHEME !!
#     endif
#     endif // #if ( ELBDM_SCHEME == ELBDM_HYBRID )

//    c2. options in WAVE_GRAMFE
#     if   ( WAVE_SCHEME == WAVE_GRAMFE )
      fprintf( Note, "WAVE_SCHEME                     GRAM FE\n" );

#     if   ( GRAMFE_SCHEME == GRAMFE_FFT )
      fprintf( Note, "GRAMFE_SCHEME                   FFT\n" );

#     elif ( GRAMFE_SCHEME == GRAMFE_MATMUL )
      fprintf( Note, "GRAMFE_SCHEME                   MATMUL\n" );
#     else
#     error : ERROR : unsupported GRAMFE_SCHEME !!
#     endif // GRAMFE_SCHEME

//    c3. options in WAVE_FD
#     elif ( WAVE_SCHEME == WAVE_FD )
      fprintf( Note, "WAVE_SCHEME                     FD\n" );

#     ifdef LAPLACIAN_4TH
      fprintf( Note, "LAPLACIAN_4TH                   ON\n" );
#     else
      fprintf( Note, "LAPLACIAN_4TH                   OFF\n" );
#     endif

#     else // WAVE_SCHEME
#     error : ERROR : unsupported WAVE_SCHEME !!
#     endif // WAVE_SCHEME

//    c4. general ELBDM options
#     ifdef CONSERVE_MASS
      fprintf( Note, "CONSERVE_MASS                   ON\n" );
#     else
      fprintf( Note, "CONSERVE_MASS                   OFF\n" );
#     endif


#     ifdef QUARTIC_SELF_INTERACTION
      fprintf( Note, "QUARTIC_SELF_INTERACTION        ON\n" );
#     else
      fprintf( Note, "QUARTIC_SELF_INTERACTION        OFF\n" );
#     endif

#     else
#     error : ERROR : unsupported MODEL !!
#     endif // MODEL

//    d. options in PARTICLE
#     ifdef PARTICLE

#     ifdef MASSIVE_PARTICLES
      fprintf( Note, "MASSIVE_PARTICLES               ON\n" );
#     else
      fprintf( Note, "MASSIVE_PARTICLES               OFF\n" );
#     endif

#     ifdef TRACER
      fprintf( Note, "TRACER                          ON\n" );
#     else
      fprintf( Note, "TRACER                          OFF\n" );
#     endif

#     ifdef STORE_PAR_ACC
      fprintf( Note, "STORE_PAR_ACC                   ON\n" );
#     else
      fprintf( Note, "STORE_PAR_ACC                   OFF\n" );
#     endif

#     ifdef STORE_PAR_POT
      fprintf( Note, "STORE_PAR_POT                   ON\n" );
#     else
      fprintf( Note, "STORE_PAR_POT                   OFF\n" );
#     endif

#     ifdef STAR_FORMATION
      fprintf( Note, "STAR_FORMATION                  ON\n" );
#     else
      fprintf( Note, "STAR_FORMATION                  OFF\n" );
#     endif

#     ifdef FEEDBACK
      fprintf( Note, "FEEDBACK                        ON\n" );
#     else
      fprintf( Note, "FEEDBACK                        OFF\n" );
#     endif

#     endif // #ifdef PARTICLE

//    e. option in source term
#     ifdef EXACT_COOLING
      fprintf( Note, "EXACT_COOLING                   ON\n" );
#     else
      fprintf( Note, "EXACT_COOLING                   OFF\n" );
#     endif

      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the simulation options in the Makefile (optimization and compilation)
      fprintf( Note, "Makefile Options (optimization and compilation)\n" );
      fprintf( Note, "***********************************************************************************\n" );

#     ifdef GPU
      fprintf( Note, "GPU                             ON\n" );
#     else
      fprintf( Note, "GPU                             OFF\n" );
#     endif

#     ifdef GAMER_DEBUG
      fprintf( Note, "GAMER_DEBUG                     ON\n" );
#     else
      fprintf( Note, "GAMER_DEBUG                     OFF\n" );
#     endif

#     ifdef BITWISE_REPRODUCIBILITY
      fprintf( Note, "BITWISE_REPRODUCIBILITY         ON\n" );
#     else
      fprintf( Note, "BITWISE_REPRODUCIBILITY         OFF\n" );
#     endif

#     ifdef TIMING
      fprintf( Note, "TIMING                          ON\n" );
#     else
      fprintf( Note, "TIMING                          OFF\n" );
#     endif

#     ifdef TIMING_SOLVER
      fprintf( Note, "TIMING_SOLVER                   ON\n" );
#     else
      fprintf( Note, "TIMING_SOLVER                   OFF\n" );
#     endif

#     ifdef FLOAT8
      fprintf( Note, "FLOAT8                          ON\n" );
#     else
      fprintf( Note, "FLOAT8                          OFF\n" );
#     endif

#     ifdef FLOAT8_PAR
      fprintf( Note, "FLOAT8_PAR                      ON\n" );
#     else
      fprintf( Note, "FLOAT8_PAR                      OFF\n" );
#     endif

#     ifdef INT8_PAR
      fprintf( Note, "INT8_PAR                        ON\n" );
#     else
      fprintf( Note, "INT8_PAR                        OFF\n" );
#     endif

#     ifdef SERIAL
      fprintf( Note, "SERIAL                          ON\n" );
#     else
      fprintf( Note, "SERIAL                          OFF\n" );
#     endif

#     ifdef LOAD_BALANCE
#     if   ( LOAD_BALANCE == HILBERT )
      fprintf( Note, "LOAD_BALANCE                    HILBERT\n" );
#     else
      fprintf( Note, "LOAD_BALANCE                    UNKNOWN\n" );
#     endif
#     else // #ifdef LOAD_BALANCE
      fprintf( Note, "LOAD_BALANCE                    OFF\n" );
#     endif // #ifdef LOAD_BALANCE ... else ...

#     ifdef OVERLAP_MPI
      fprintf( Note, "OVERLAP_MPI                     ON\n" );
#     else
      fprintf( Note, "OVERLAP_MPI                     OFF\n" );
#     endif

#     ifdef OPENMP
      fprintf( Note, "OPENMP                          ON\n" );
#     else
      fprintf( Note, "OPENMP                          OFF\n" );
#     endif

#     ifdef GPU
#     if   ( GPU_ARCH == FERMI )
      fprintf( Note, "GPU_ARCH                        FERMI\n" );
#     elif ( GPU_ARCH == KEPLER )
      fprintf( Note, "GPU_ARCH                        KEPLER\n" );
#     elif ( GPU_ARCH == MAXWELL )
      fprintf( Note, "GPU_ARCH                        MAXWELL\n" );
#     elif ( GPU_ARCH == PASCAL )
      fprintf( Note, "GPU_ARCH                        PASCAL\n" );
#     elif ( GPU_ARCH == VOLTA )
      fprintf( Note, "GPU_ARCH                        VOLTA\n" );
#     elif ( GPU_ARCH == TURING )
      fprintf( Note, "GPU_ARCH                        TURING\n" );
#     elif ( GPU_ARCH == AMPERE )
      fprintf( Note, "GPU_ARCH                        AMPERE\n" );
#     elif ( GPU_ARCH == ADA_LOVELACE )
      fprintf( Note, "GPU_ARCH                        ADA_LOVELACE\n" );
#     elif ( GPU_ARCH == HOPPER )
      fprintf( Note, "GPU_ARCH                        HOPPER\n" );
#     elif ( GPU_ARCH == BLACKWELL )
      fprintf( Note, "GPU_ARCH                        BLACKWELL\n" );
#     else
      fprintf( Note, "GPU_ARCH                        UNKNOWN\n" );
#     endif
      fprintf( Note, "GPU_COMPUTE_CAPABILITY          %d\n", GPU_COMPUTE_CAPABILITY );
#     endif // #ifdef GPU

#     ifdef LAOHU
      fprintf( Note, "LAOHU                           ON\n" );
#     else
      fprintf( Note, "LAOHU                           OFF\n" );
#     endif

#     ifdef SUPPORT_HDF5
      fprintf( Note, "SUPPORT_HDF5                    ON\n" );
#     else
      fprintf( Note, "SUPPORT_HDF5                    OFF\n" );
#     endif

#     ifdef SUPPORT_GSL
      fprintf( Note, "SUPPORT_GSL                     ON\n" );
#     else
      fprintf( Note, "SUPPORT_GSL                     OFF\n" );
#     endif

#     if   ( SUPPORT_FFTW == FFTW3 )
      fprintf( Note, "SUPPORT_FFTW                    FFTW3\n" );
#     elif ( SUPPORT_FFTW == FFTW2 )
      fprintf( Note, "SUPPORT_FFTW                    FFTW2\n" );
#     else
      fprintf( Note, "SUPPORT_FFTW                    OFF\n" );
#     endif

#     ifdef SUPPORT_LIBYT
      fprintf( Note, "SUPPORT_LIBYT                   ON\n" );

#     ifdef LIBYT_USE_PATCH_GROUP
      fprintf( Note, "LIBYT_USE_PATCH_GROUP           ON\n" );
#     else
      fprintf( Note, "LIBYT_USE_PATCH_GROUP           OFF\n" );
#     endif

#     ifdef LIBYT_INTERACTIVE
      fprintf( Note, "LIBYT_INTERACTIVE               ON\n" );
#     else
      fprintf( Note, "LIBYT_INTERACTIVE               OFF\n" );
#     endif

#     ifdef LIBYT_RELOAD
      fprintf( Note, "LIBYT_RELOAD                    ON\n" );
#     else
      fprintf( Note, "LIBYT_RELOAD                    OFF\n" );
#     endif

#     ifdef LIBYT_JUPYTER
      fprintf( Note, "LIBYT_JUPYTER                   ON\n" );
#     else
      fprintf( Note, "LIBYT_JUPYTER                   OFF\n" );
#     endif

#     else  // #ifdef SUPPORT_LIBYT
      fprintf( Note, "SUPPORT_LIBYT                   OFF\n" );
#     endif // #ifdef SUPPORT_LIBYT ... else ...

#     if   ( RANDOM_NUMBER == RNG_GNU_EXT )
      fprintf( Note, "RANDOM_NUMBER                   RNG_GNU_EXT\n" );
#     elif ( RANDOM_NUMBER == RNG_CPP11 )
      fprintf( Note, "RANDOM_NUMBER                   RNG_CPP11\n" );
#     else
      fprintf( Note, "RANDOM_NUMBER                   UNKNOWN\n" );
#     endif

#     ifdef SUPPORT_SPECTRAL_INT
      fprintf( Note, "SUPPORT_SPECTRAL_INT            ON\n" );
#     else
      fprintf( Note, "SUPPORT_SPECTRAL_INT            OFF\n" );
#     endif

      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the simulation options in Macro.h, CUFLU.h and CUPOT.h
      fprintf( Note, "Other Options (in Macro.h, CUFLU.h and CUPOT.h)\n" );
      fprintf( Note, "***********************************************************************************\n" );

#     ifdef BIT_REP_FLUX
      fprintf( Note, "BIT_REP_FLUX                    ON\n" );
#     else
      fprintf( Note, "BIT_REP_FLUX                    OFF\n" );
#     endif

#     ifdef MHD
#     ifdef BIT_REP_ELECTRIC
      fprintf( Note, "BIT_REP_ELECTRIC                ON\n" );
#     else
      fprintf( Note, "BIT_REP_ELECTRIC                OFF\n" );
#     endif
#     endif

#     ifdef INTERP_MASK
      fprintf( Note, "INTERP_MASK                     ON\n" );
#     else
      fprintf( Note, "INTERP_MASK                     OFF\n" );
#     endif

#     ifdef FB_SEP_FLUOUT
      fprintf( Note, "FB_SEP_FLUOUT                   ON\n" );
#     else
      fprintf( Note, "FB_SEP_FLUOUT                   OFF\n" );
#     endif

#     ifdef EXTRA_EOS_CHECK
      fprintf( Note, "EXTRA_EOS_CHECK                 ON\n" );
#     else
      fprintf( Note, "EXTRA_EOS_CHECK                 OFF\n" );
#     endif

#     ifdef CHECK_UNPHY_ROUNDING
      fprintf( Note, "CHECK_UNPHY_ROUNDING            ON\n" );
#     else
      fprintf( Note, "CHECK_UNPHY_ROUNDING            OFF\n" );
#     endif
      fprintf( Note, "CHECK_UNPHY_ROUNDING_FACTOR    % 21.14e\n", CHECK_UNPHY_ROUNDING_FACTOR );

#     if   ( MODEL == HYDRO )
#     ifdef CHECK_UNPHYSICAL_IN_FLUID
      fprintf( Note, "CHECK_UNPHYSICAL_IN_FLUID       ON\n" );
#     else
      fprintf( Note, "CHECK_UNPHYSICAL_IN_FLUID       OFF\n" );
#     endif

#     ifdef CHAR_RECONSTRUCTION
      fprintf( Note, "CHAR_RECONSTRUCTION             ON\n" );
#     else
      fprintf( Note, "CHAR_RECONSTRUCTION             OFF\n" );
#     endif

#     ifdef LR_EINT
      fprintf( Note, "LR_EINT                         ON\n" );
#     else
      fprintf( Note, "LR_EINT                         OFF\n" );
#     endif

#     if   ( CHECK_INTERMEDIATE == EXACT )
      fprintf( Note, "CHECK_INTERMEDIATE              EXACT\n" );
#     elif ( CHECK_INTERMEDIATE == HLLE )
      fprintf( Note, "CHECK_INTERMEDIATE              HLLE\n" );
#     elif ( CHECK_INTERMEDIATE == HLLC )
      fprintf( Note, "CHECK_INTERMEDIATE              HLLC\n" );
#     elif ( CHECK_INTERMEDIATE == HLLD )
      fprintf( Note, "CHECK_INTERMEDIATE              HLLD\n" );
#     elif ( CHECK_INTERMEDIATE == OPTION_NONE )
      fprintf( Note, "CHECK_INTERMEDIATE              OFF\n" );
#     else
      fprintf( Note, "CHECK_INTERMEDIATE              UNKNOWN\n" );
#     endif

#     if   ( RSOLVER_RESCUE == EXACT )
      fprintf( Note, "RSOLVER_RESCUE                  EXACT\n" );
#     elif ( RSOLVER_RESCUE == HLLE )
      fprintf( Note, "RSOLVER_RESCUE                  HLLE\n" );
#     elif ( RSOLVER_RESCUE == HLLC )
      fprintf( Note, "RSOLVER_RESCUE                  HLLC\n" );
#     elif ( RSOLVER_RESCUE == HLLD )
      fprintf( Note, "RSOLVER_RESCUE                  HLLD\n" );
#     elif ( RSOLVER_RESCUE == OPTION_NONE )
      fprintf( Note, "RSOLVER_RESCUE                  OFF\n" );
#     else
      fprintf( Note, "RSOLVER_RESCUE                  UNKNOWN\n" );
#     endif

#     ifdef HLL_NO_REF_STATE
      fprintf( Note, "HLL_NO_REF_STATE                ON\n" );
#     else
      fprintf( Note, "HLL_NO_REF_STATE                OFF\n" );
#     endif

#     ifdef HLL_INCLUDE_ALL_WAVES
      fprintf( Note, "HLL_INCLUDE_ALL_WAVES           ON\n" );
#     else
      fprintf( Note, "HLL_INCLUDE_ALL_WAVES           OFF\n" );
#     endif

      fprintf( Note, "HLLC_WAVESPEED                 % d\n",      HLLC_WAVESPEED );
      fprintf( Note, "HLLE_WAVESPEED                 % d\n",      HLLE_WAVESPEED );
#     ifdef MHD
      fprintf( Note, "HLLD_WAVESPEED                 % d\n",      HLLD_WAVESPEED );
#     endif

#     ifdef MHD
#     ifdef EULERY
      fprintf( Note, "EULERY                          ON\n" );
#     else
      fprintf( Note, "EULERY                          OFF\n" );
#     endif
#     endif // #ifdef MHD

#     ifdef MHM_CHECK_PREDICT
      fprintf( Note, "MHM_CHECK_PREDICT               ON\n" );
#     else
      fprintf( Note, "MHM_CHECK_PREDICT               OFF\n" );
#     endif

#     ifdef DUAL_ENERGY_PREDICT
      fprintf( Note, "DUAL_ENERGY_PREDICT             ON\n" );
#     else
      fprintf( Note, "DUAL_ENERGY_PREDICT             OFF\n" );
#     endif

#     elif ( MODEL == ELBDM )

#     if ( WAVE_SCHEME == WAVE_GRAMFE )
      fprintf( Note, "GRAMFE_GAMMA                   % d\n",      GRAMFE_GAMMA   );
      fprintf( Note, "GRAMFE_G                       % d\n",      GRAMFE_G       );
      fprintf( Note, "GRAMFE_NDELTA                  % d\n",      GRAMFE_NDELTA  );
      fprintf( Note, "GRAMFE_ND                      % d\n",      GRAMFE_ND      );
      fprintf( Note, "GRAMFE_ORDER                   % d\n",      GRAMFE_ORDER   );
      fprintf( Note, "GRAMFE_FLU_NXT                 % d\n",      GRAMFE_FLU_NXT );

#     if ( GRAMFE_SCHEME == GRAMFE_FFT )
#     ifdef GRAMFE_FFT_FLOAT8
      fprintf( Note, "GRAMFE_FFT_FLOAT8               ON\n" );
#     else
      fprintf( Note, "GRAMFE_FFT_FLOAT8               OFF\n" );
#     endif
#     endif // #if ( GRAMFE_SCHEME == GRAMFE_FFT )

#     if ( GRAMFE_SCHEME == GRAMFE_MATMUL )
#     ifdef GRAMFE_MATMUL_FLOAT8
      fprintf( Note, "GRAMFE_MATMUL_FLOAT8            ON\n" );
#     else
      fprintf( Note, "GRAMFE_MATMUL_FLOAT8            OFF\n" );
#     endif
#     endif // #if ( GRAMFE_SCHEME == GRAMFE_MATMUL )
#     endif // #if ( WAVE_SCHEME == WAVE_GRAMFE )

#     else
#     error : ERROR : unsupported MODEL !!
#     endif // MODEL

#     if ( defined GRAVITY  &&  POT_SCHEME == SOR  &&  defined GPU )
#     ifdef SOR_RHO_SHARED
      fprintf( Note, "SOR_RHO_SHARED                  ON\n" );
#     else
      fprintf( Note, "SOR_RHO_SHARED                  OFF\n" );
#     endif

#     ifdef SOR_CPOT_SHARED
      fprintf( Note, "SOR_CPOT_SHARED                 ON\n" );
#     else
      fprintf( Note, "SOR_CPOT_SHARED                 OFF\n" );
#     endif

#     ifdef SOR_USE_SHUFFLE
      fprintf( Note, "SOR_USE_SHUFFLE                 ON\n" );
#     else
      fprintf( Note, "SOR_USE_SHUFFLE                 OFF\n" );
#     endif

#     ifdef SOR_USE_PADDING
      fprintf( Note, "SOR_USE_PADDING                 ON\n" );
#     else
      fprintf( Note, "SOR_USE_PADDING                 OFF\n" );
#     endif

      fprintf( Note, "SOR_MOD_REDUCTION              % d\n",      SOR_MOD_REDUCTION );
#     endif // #if ( defined GRAVITY  &&  POT_SCHEME == SOR  &&  defined GPU )

#     ifdef GPU
#     ifdef DT_FLU_USE_SHUFFLE
      fprintf( Note, "DT_FLU_USE_SHUFFLE              ON\n" );
#     else
      fprintf( Note, "DT_FLU_USE_SHUFFLE              OFF\n" );
#     endif
#     ifdef GRAVITY
#     ifdef DT_GRA_USE_SHUFFLE
      fprintf( Note, "DT_GRA_USE_SHUFFLE              ON\n" );
#     else
      fprintf( Note, "DT_GRA_USE_SHUFFLE              OFF\n" );
#     endif
#     endif // #ifdef GRAVITY
#     endif // #ifdef GPU

      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the symbolic constants
      fprintf( Note, "Symbolic Constants\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "#define VERSION                 %s\n",      VERSION               );
      fprintf( Note, "#define NCOMP_FLUID            % d\n",      NCOMP_FLUID           );
      {
      fprintf( Note, "   Field names                 "                                  );
      for (int v=0; v<NCOMP_FLUID; v++)
      fprintf( Note, " %s",                                       FieldLabel[v]         );
      fprintf( Note, "\n" ); }
      fprintf( Note, "#define NCOMP_PASSIVE          % d\n",      NCOMP_PASSIVE         );
      {
      fprintf( Note, "   Field names                 "                                  );
      for (int v=NCOMP_FLUID; v<NCOMP_FLUID+NCOMP_PASSIVE; v++)
      fprintf( Note, " %s",                                       FieldLabel[v]         );
      fprintf( Note, "\n" ); }
      fprintf( Note, "#define FLU_NIN                % d\n",      FLU_NIN               );
      fprintf( Note, "#define FLU_NOUT               % d\n",      FLU_NOUT              );
      fprintf( Note, "#define FLU_NIN_T              % d\n",      FLU_NIN_T             );
      fprintf( Note, "#define FLU_NIN_S              % d\n",      FLU_NIN_S             );
      fprintf( Note, "#define FLU_NOUT_S             % d\n",      FLU_NOUT_S            );
      fprintf( Note, "#define DER_NOUT_MAX           % d\n",      DER_NOUT_MAX          );
      fprintf( Note, "#define NFIELD_STORED_MAX      % d\n",      NFIELD_STORED_MAX     );
      fprintf( Note, "#define NCONREF_MAX            % d\n",      NCONREF_MAX           );
      fprintf( Note, "#define NFLUX_FLUID            % d\n",      NFLUX_FLUID           );
      fprintf( Note, "#define NFLUX_PASSIVE          % d\n",      NFLUX_PASSIVE         );
#     ifdef GRAVITY
      fprintf( Note, "#define GRA_NIN                % d\n",      GRA_NIN               );
#     endif
#     ifdef MHD
      fprintf( Note, "#define NCOMP_MAG              % d\n",      NCOMP_MAG             );
      fprintf( Note, "#define NCOMP_ELE              % d\n",      NCOMP_ELE             );
#     endif
      fprintf( Note, "#define PATCH_SIZE             % d\n",      PATCH_SIZE            );
      fprintf( Note, "#define MAX_PATCH              % d\n",      MAX_PATCH             );
      fprintf( Note, "#define NLEVEL                 % d\n",      NLEVEL                );
      fprintf( Note, "\n" );
      fprintf( Note, "#define FLU_GHOST_SIZE         % d\n",      FLU_GHOST_SIZE        );
#     if ( MODEL == HYDRO  &&  defined LR_GHOST_SIZE )
      fprintf( Note, "#define LR_GHOST_SIZE          % d\n",      LR_GHOST_SIZE         );
#     endif
#     ifdef GRAVITY
      fprintf( Note, "#define POT_GHOST_SIZE         % d\n",      POT_GHOST_SIZE        );
      fprintf( Note, "#define RHO_GHOST_SIZE         % d\n",      RHO_GHOST_SIZE        );
      fprintf( Note, "#define GRA_GHOST_SIZE         % d\n",      GRA_GHOST_SIZE        );
#     ifdef UNSPLIT_GRAVITY
      fprintf( Note, "#define USG_GHOST_SIZE_F       % d\n",      USG_GHOST_SIZE_F      );
      fprintf( Note, "#define USG_GHOST_SIZE_G       % d\n",      USG_GHOST_SIZE_G      );
#     endif
#     ifdef PARTICLE
      fprintf( Note, "#define RHOEXT_GHOST_SIZE      % d\n",      RHOEXT_GHOST_SIZE     );
#     endif
#     endif // #ifdef GRAVITY
      fprintf( Note, "#define SRC_GHOST_SIZE         % d\n",      SRC_GHOST_SIZE        );
      fprintf( Note, "#define DER_GHOST_SIZE         % d\n",      DER_GHOST_SIZE        );
#     ifdef FEEDBACK
      fprintf( Note, "#define FB_GHOST_SIZE          % d\n",      FB_GHOST_SIZE         );
#     endif
#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
      fprintf( Note, "#define HYB_GHOST_SIZE         % d\n",      HYB_GHOST_SIZE        );
#     endif
      fprintf( Note, "#define FLU_NXT                % d\n",      FLU_NXT               );
#     ifdef GRAVITY
      fprintf( Note, "#define POT_NXT                % d\n",      POT_NXT               );
      fprintf( Note, "#define RHO_NXT                % d\n",      RHO_NXT               );
      fprintf( Note, "#define GRA_NXT                % d\n",      GRA_NXT               );
#     ifdef UNSPLIT_GRAVITY
      fprintf( Note, "#define USG_NXT_F              % d\n",      USG_NXT_F             );
      fprintf( Note, "#define USG_NXT_G              % d\n",      USG_NXT_G             );
#     endif
#     endif // #ifdef GRAVITY
#     ifdef MASSIVE_PARTICLES
      fprintf( Note, "#define RHOEXT_NXT             % d\n",      RHOEXT_NXT            );
#     endif
      fprintf( Note, "#define SRC_NXT                % d\n",      SRC_NXT               );
      fprintf( Note, "#define DER_NXT                % d\n",      DER_NXT               );
#     ifdef FEEDBACK
      fprintf( Note, "#define FB_NXT                 % d\n",      FB_NXT                );
#     endif
#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
      fprintf( Note, "#define HYB_NXT                % d\n",      HYB_NXT               );
#     endif
#     if ( MODEL == HYDRO )
      fprintf( Note, "#define EOS_NAUX_MAX           % d\n",      EOS_NAUX_MAX          );
      fprintf( Note, "#define EOS_NTABLE_MAX         % d\n",      EOS_NTABLE_MAX        );
#     endif
#     ifdef GRAVITY
      fprintf( Note, "#define EXT_POT_NAUX_MAX       % d\n",      EXT_POT_NAUX_MAX      );
      fprintf( Note, "#define EXT_ACC_NAUX_MAX       % d\n",      EXT_ACC_NAUX_MAX      );
#     ifdef GREP
      fprintf( Note, "#define EXT_POT_GREP_NAUX_MAX  % d\n",      EXT_POT_GREP_NAUX_MAX );
#     endif
      fprintf( Note, "#define EXT_POT_NGENE_MAX      % d\n",      EXT_POT_NGENE_MAX     );
#     endif
#     if ( MODEL == HYDRO )
      fprintf( Note, "#define SRC_NAUX_DLEP          % d\n",      SRC_NAUX_DLEP         );
      fprintf( Note, "#define SRC_NAUX_LIGHTBULB     % d\n",      SRC_NAUX_LIGHTBULB    );
      fprintf( Note, "#define SRC_NAUX_LEAKAGE       % d\n",      SRC_NAUX_LEAKAGE      );
#     endif
      fprintf( Note, "#define SRC_NAUX_USER          % d\n",      SRC_NAUX_USER         );
#     ifdef GPU
      fprintf( Note, "#define FLU_BLOCK_SIZE_X       % d\n",      FLU_BLOCK_SIZE_X      );
      fprintf( Note, "#define FLU_BLOCK_SIZE_Y       % d\n",      FLU_BLOCK_SIZE_Y      );
#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
      fprintf( Note, "#define FLU_HJ_BLOCK_SIZE_Y    % d\n",      FLU_HJ_BLOCK_SIZE_Y   );
#     endif
#     ifdef GRAVITY
#     if   ( POT_SCHEME == SOR )
      fprintf( Note, "#define POT_BLOCK_SIZE_Z       % d\n",      POT_BLOCK_SIZE_Z      );
#     elif ( POT_SCHEME == MG )
      fprintf( Note, "#define POT_BLOCK_SIZE_X       % d\n",      POT_BLOCK_SIZE_X      );
#     endif
      fprintf( Note, "#define EXTPOT_BLOCK_SIZE      % d\n",      EXTPOT_BLOCK_SIZE     );
      fprintf( Note, "#define GRA_BLOCK_SIZE         % d\n",      GRA_BLOCK_SIZE        );
#     endif // #ifdef GRAVITY
      fprintf( Note, "#define DT_FLU_BLOCK_SIZE      % d\n",      DT_FLU_BLOCK_SIZE     );
#     ifdef GRAVITY
      fprintf( Note, "#define DT_GRA_BLOCK_SIZE      % d\n",      DT_GRA_BLOCK_SIZE     );
#     endif
      fprintf( Note, "#define SRC_BLOCK_SIZE         % d\n",      SRC_BLOCK_SIZE        );
#     endif // #ifdef GPU
#     ifdef PARTICLE
      fprintf( Note, "#define PAR_NATT_FLT_TOTAL     % d\n",      PAR_NATT_FLT_TOTAL    );
      fprintf( Note, "#define PAR_NATT_FLT_USER      % d\n",      PAR_NATT_FLT_USER     );
      fprintf( Note, "#define PAR_NATT_FLT_STORED    % d\n",      PAR_NATT_FLT_STORED   );
      fprintf( Note, "#define PAR_NATT_INT_TOTAL     % d\n",      PAR_NATT_INT_TOTAL    );
      fprintf( Note, "#define PAR_NATT_INT_USER      % d\n",      PAR_NATT_INT_USER     );
      fprintf( Note, "#define PAR_NATT_INT_STORED    % d\n",      PAR_NATT_INT_STORED   );
      fprintf( Note, "#define PAR_NTYPE              % d\n",      PAR_NTYPE             );
#     endif
      fprintf( Note, "#define MAX_STRING             % d\n",      MAX_STRING            );
      fprintf( Note, "#define TINY_NUMBER            % 21.14e\n", TINY_NUMBER           );
      fprintf( Note, "#define HUGE_NUMBER            % 21.14e\n", HUGE_NUMBER           );
      fprintf( Note, "#define MAX_ERROR              % 21.14e\n", MAX_ERROR             );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of simulation scale
      fprintf( Note, "Parameters of Simulation Scale\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "BOX_SIZE (input)               % 21.14e\n", BOX_SIZE         );
      fprintf( Note, "BOX_SIZE_X                     % 21.14e\n", amr->BoxSize[0]  );
      fprintf( Note, "BOX_SIZE_Y                     % 21.14e\n", amr->BoxSize[1]  );
      fprintf( Note, "BOX_SIZE_Z                     % 21.14e\n", amr->BoxSize[2]  );
      fprintf( Note, "BOX_SCALE_X                    % d\n",      amr->BoxScale[0] );
      fprintf( Note, "BOX_SCALE_Y                    % d\n",      amr->BoxScale[1] );
      fprintf( Note, "BOX_SCALE_Z                    % d\n",      amr->BoxScale[2] );
      fprintf( Note, "NX0_TOT[0]                     % d\n",      NX0_TOT[0]       );
      fprintf( Note, "NX0_TOT[1]                     % d\n",      NX0_TOT[1]       );
      fprintf( Note, "NX0_TOT[2]                     % d\n",      NX0_TOT[2]       );
      fprintf( Note, "MPI_NRank                      % d\n",      MPI_NRank        );
      fprintf( Note, "MPI_NRank_X[0]                 % d\n",      MPI_NRank_X[0]   );
      fprintf( Note, "MPI_NRank_X[1]                 % d\n",      MPI_NRank_X[1]   );
      fprintf( Note, "MPI_NRank_X[2]                 % d\n",      MPI_NRank_X[2]   );
      fprintf( Note, "OMP_NTHREAD                    % d\n",      OMP_NTHREAD      );
      fprintf( Note, "INIT_T                         % 21.14e\n", INIT_T           );
      fprintf( Note, "END_T                          % 21.14e\n", END_T            );
      fprintf( Note, "END_STEP                       % ld\n",     END_STEP         );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of test problems
      fprintf( Note, "Parameters of Test Problems\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "TESTPROB_ID                    % d\n",      TESTPROB_ID      );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of code units
      fprintf( Note, "Parameters of Code Units\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "OPT__UNIT                      % d\n",      OPT__UNIT        );
      if ( OPT__UNIT ) {
#     ifdef COMOVING
      fprintf( Note, "\n### All units marked with (*) assume h =% 14.7e ###\n\n", HUBBLE0 );

      const double Current_Matter_Density = OMEGA_M0*3*SQR( 100.0*HUBBLE0*Const_km/Const_Mpc/Const_s )/( 8.0*M_PI*Const_NewtonG );
      fprintf( Note, "rho_bg = current matter density =% 21.14e Msun/kpc^3 (*)\n\n",
               Current_Matter_Density/(Const_Msun/CUBE(Const_kpc)) );

      fprintf( Note, "UNIT_L (length)                % 21.14e Mpc/h\n",          UNIT_L/(Const_Mpc/HUBBLE0)    );
      fprintf( Note, "                              =% 21.14e cm         (*)\n", UNIT_L                        );
      fprintf( Note, "UNIT_M (mass)                  % 21.14e Msun/h\n",         UNIT_M/(Const_Msun/HUBBLE0)   );
      fprintf( Note, "                              =% 21.14e g          (*)\n", UNIT_M                        );
      fprintf( Note, "UNIT_T (time)                  % 21.14e Gyr        (*)\n", UNIT_T/Const_Gyr              );
      fprintf( Note, "                              =% 21.14e s          (*)\n", UNIT_T                        );
      fprintf( Note, "UNIT_V (velocity)              % 21.14e km/s\n",           UNIT_V/(Const_km/Const_s)     );
      fprintf( Note, "                              =% 21.14e cm/s\n",           UNIT_V                        );
      fprintf( Note, "UNIT_D (mass density)          % 21.14e rho_bg     (*)\n", UNIT_D/Current_Matter_Density );
      fprintf( Note, "                              =% 21.14e g/cm^3     (*)\n", UNIT_D                        );
      fprintf( Note, "UNIT_E (energy)                % 21.14e g*cm^2/s^2 (*)\n", UNIT_E                        );
      fprintf( Note, "UNIT_P (energy density)        % 21.14e g/cm/s^2   (*)\n", UNIT_P                        );
#     ifdef MHD
#     warning : ERROR : MHD is not supported here !!!
#     endif

#     else

      fprintf( Note, "UNIT_L                         % 21.14e cm\n",             UNIT_L                        );
      fprintf( Note, "UNIT_M                         % 21.14e g\n",              UNIT_M                        );
      fprintf( Note, "UNIT_T                         % 21.14e s\n",              UNIT_T                        );
      fprintf( Note, "UNIT_V                         % 21.14e cm/s\n",           UNIT_V                        );
      fprintf( Note, "UNIT_D                         % 21.14e g/cm^3\n",         UNIT_D                        );
      fprintf( Note, "UNIT_E (energy)                % 21.14e g*cm^2/s^2\n",     UNIT_E                        );
      fprintf( Note, "UNIT_P (energy density)        % 21.14e g/cm/s^2\n",       UNIT_P                        );
#     ifdef MHD
      fprintf( Note, "UNIT_B (magnetic field)        % 21.14e gauss\n",          UNIT_B                        );
#     endif
#     endif // #ifdef COMOVING ... else ...
      }

      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of boundary condition
      fprintf( Note, "Parameters of Boundary Condition\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "OPT__BC_FLU[0] (-x)            % d\n",      OPT__BC_FLU[0] );
      fprintf( Note, "OPT__BC_FLU[1] (+x)            % d\n",      OPT__BC_FLU[1] );
      fprintf( Note, "OPT__BC_FLU[2] (-y)            % d\n",      OPT__BC_FLU[2] );
      fprintf( Note, "OPT__BC_FLU[3] (+y)            % d\n",      OPT__BC_FLU[3] );
      fprintf( Note, "OPT__BC_FLU[4] (-z)            % d\n",      OPT__BC_FLU[4] );
      fprintf( Note, "OPT__BC_FLU[5] (+z)            % d\n",      OPT__BC_FLU[5] );
#     ifdef GRAVITY
      fprintf( Note, "OPT__BC_POT                    % d\n",      OPT__BC_POT    );
      fprintf( Note, "GFUNC_COEFF0                   % 14.7e\n",  GFUNC_COEFF0   );
#     endif
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of particle
#     ifdef PARTICLE
      fprintf( Note, "Parameters of Particle\n" );
      fprintf( Note, "***********************************************************************************\n" );
#     ifdef DEBUG_PARTICLE
      fprintf( Note, "DEBUG_PARTICLE                  ON\n" );
#     else
      fprintf( Note, "DEBUG_PARTICLE                  OFF\n" );
#     endif
      fprintf( Note, "Par->NPar_Active_AllRank       % ld\n",     amr->Par->NPar_Active_AllRank );
      fprintf( Note, "Par->Init                      % d\n",      amr->Par->Init                );
      fprintf( Note, "Par->FlagInit                  % d\n",      amr->Par->FlagInit            );
      fprintf( Note, "Par->ParICFormat               % d\n",      amr->Par->ParICFormat         );
      fprintf( Note, "PAR_IC_FLOAT8                  % d\n",      PAR_IC_FLOAT8                 );
      fprintf( Note, "PAR_IC_INT8                    % d\n",      PAR_IC_INT8                   );
      fprintf( Note, "Par->ParICMass                 % 14.7e\n",  amr->Par->ParICMass           );
      fprintf( Note, "Par->ParICType                 % d\n",      amr->Par->ParICType           );
      fprintf( Note, "Par->ParICPUID                 % d\n",      amr->Par->ParICPUID           );
      fprintf( Note, "Par->Interp                    % d\n",      amr->Par->Interp              );
      fprintf( Note, "Par->Integ                     % d\n",      amr->Par->Integ               );
      fprintf( Note, "Par->GhostSize                 % d\n",      amr->Par->GhostSize           );
      fprintf( Note, "Par->ImproveAcc                % d\n",      amr->Par->ImproveAcc          );
      fprintf( Note, "Par->PredictPos                % d\n",      amr->Par->PredictPos          );
      fprintf( Note, "Par->RemoveCell                % 14.7e\n",  amr->Par->RemoveCell          );
      fprintf( Note, "Par->InterpTracer              % d\n",      amr->Par->InterpTracer        );
      fprintf( Note, "Par->IntegTracer               % d\n",      amr->Par->IntegTracer         );
      fprintf( Note, "Par->GhostSizeTracer           % d\n",      amr->Par->GhostSizeTracer     );
      fprintf( Note, "Par->TracerVelCorr             % d\n",      amr->Par->TracerVelCorr       );
      fprintf( Note, "OPT__FREEZE_PAR                % d\n",      OPT__FREEZE_PAR               );
      fprintf( Note, "OPT__PAR_INIT_CHECK            % d\n",      OPT__PAR_INIT_CHECK           );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif // #ifdef PARTICLE


//    record the parameters of cosmological simulations (comoving frame)
#     ifdef COMOVING
      fprintf( Note, "Parameters of Cosmological Simulation\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "A_INIT                         % 14.7e\n",  A_INIT   );
      fprintf( Note, "OMEGA_M0                       % 14.7e\n",  OMEGA_M0 );
      fprintf( Note, "HUBBLE0 (h)                    % 14.7e\n",  HUBBLE0  );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif


//    record the parameters of time-step determination
      fprintf( Note, "Parameters of Time-step Determination\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "DT__MAX                        % 14.7e\n",  DT__MAX                     );
      fprintf( Note, "DT__FLUID                      % 14.7e\n",  DT__FLUID                   );
      fprintf( Note, "DT__FLUID_INIT                 % 14.7e\n",  DT__FLUID_INIT              );
#     ifdef SRHD
      fprintf( Note, "DT__SPEED_OF_LIGHT             % d\n",      DT__SPEED_OF_LIGHT          );
#     endif
#     ifdef GRAVITY
      fprintf( Note, "DT__GRAVITY                    % 14.7e\n",  DT__GRAVITY                 );
#     endif
#     if ( MODEL == ELBDM )
      fprintf( Note, "DT__PHASE                      % 14.7e\n",  DT__PHASE                   );
#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
      fprintf( Note, "DT__HYBRID_CFL                 % 14.7e\n",  DT__HYBRID_CFL              );
      fprintf( Note, "DT__HYBRID_CFL_INIT            % 14.7e\n",  DT__HYBRID_CFL_INIT         );
      fprintf( Note, "DT__HYBRID_VELOCITY            % 14.7e\n",  DT__HYBRID_VELOCITY         );
      fprintf( Note, "DT__HYBRID_VELOCITY_INIT       % 14.7e\n",  DT__HYBRID_VELOCITY_INIT    );
#     endif
#     endif // #if ( MODEL == ELBDM )
#     ifdef PARTICLE
      fprintf( Note, "DT__PARVEL                     % 14.7e\n",  DT__PARVEL                  );
      fprintf( Note, "DT__PARVEL_MAX                 % 14.7e\n",  DT__PARVEL_MAX              );
      fprintf( Note, "DT__PARACC                     % 14.7e\n",  DT__PARACC                  );
#     endif
#     ifdef CR_DIFFUSION
      fprintf( Note, "DT__CR_DIFFUSION               % 14.7e\n",  DT__CR_DIFFUSION            );
#     endif
#     ifdef VISCOSITY
      fprintf( Note, "DT__VISCOSITY                   %13.7e\n",  DT__VISCOSITY               );
#     endif
#     ifdef CONDUCTION
      fprintf( Note, "DT__CONDUCTION                  %13.7e\n",  DT__CONDUCTION              );
#     endif
#     ifdef SUPPORT_GRACKLE
      fprintf( Note, "DT__GRACKLE_COOLING            % 14.7e\n",  DT__GRACKLE_COOLING         );
#     endif
#     ifdef COMOVING
      fprintf( Note, "DT__MAX_DELTA_A                % 14.7e\n",  DT__MAX_DELTA_A             );
#     endif
      fprintf( Note, "DT__SYNC_PARENT_LV             % 14.7e\n",  DT__SYNC_PARENT_LV          );
      fprintf( Note, "DT__SYNC_CHILDREN_LV           % 14.7e\n",  DT__SYNC_CHILDREN_LV        );
      fprintf( Note, "OPT__DT_USER                   % d\n",      OPT__DT_USER                );
      fprintf( Note, "OPT__DT_LEVEL                  % d\n",      OPT__DT_LEVEL               );
      fprintf( Note, "AUTO_REDUCE_DT                 % d\n",      AUTO_REDUCE_DT              );
      fprintf( Note, "AUTO_REDUCE_DT_FACTOR          % 14.7e\n",  AUTO_REDUCE_DT_FACTOR       );
      fprintf( Note, "AUTO_REDUCE_DT_FACTOR_MIN      % 14.7e\n",  AUTO_REDUCE_DT_FACTOR_MIN   );
#     if ( MODEL == HYDRO )
      fprintf( Note, "AUTO_REDUCE_MINMOD_FACTOR      % 14.7e\n",  AUTO_REDUCE_MINMOD_FACTOR   );
      fprintf( Note, "AUTO_REDUCE_MINMOD_MIN         % 14.7e\n",  AUTO_REDUCE_MINMOD_MIN      );
#     endif
      fprintf( Note, "AUTO_REDUCE_INT_MONO_FACTOR    % 14.7e\n",  AUTO_REDUCE_INT_MONO_FACTOR );
      fprintf( Note, "AUTO_REDUCE_INT_MONO_MIN       % 14.7e\n",  AUTO_REDUCE_INT_MONO_MIN    );
      fprintf( Note, "OPT__RECORD_DT                 % d\n",      OPT__RECORD_DT              );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of domain refinement
      fprintf( Note, "Parameters of Domain Refinement\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "REGRID_COUNT                   % d\n",      REGRID_COUNT              );
      fprintf( Note, "REFINE_NLEVEL                  % d\n",      REFINE_NLEVEL             );
      fprintf( Note, "FLAG_BUFFER_SIZE               % d\n",      FLAG_BUFFER_SIZE          );
      fprintf( Note, "FLAG_BUFFER_SIZE_MAXM1_LV      % d\n",      FLAG_BUFFER_SIZE_MAXM1_LV );
      fprintf( Note, "FLAG_BUFFER_SIZE_MAXM2_LV      % d\n",      FLAG_BUFFER_SIZE_MAXM2_LV );
      fprintf( Note, "MAX_LEVEL                      % d\n",      MAX_LEVEL                 );
      fprintf( Note, "OPT__FLAG_RHO                  % d\n",      OPT__FLAG_RHO             );
      fprintf( Note, "OPT__FLAG_RHO_GRADIENT         % d\n",      OPT__FLAG_RHO_GRADIENT    );
#     if ( MODEL == HYDRO )
      fprintf( Note, "OPT__FLAG_PRES_GRADIENT        % d\n",      OPT__FLAG_PRES_GRADIENT   );
      fprintf( Note, "OPT__FLAG_VORTICITY            % d\n",      OPT__FLAG_VORTICITY       );
      fprintf( Note, "OPT__FLAG_JEANS                % d\n",      OPT__FLAG_JEANS           );
#     ifdef MHD
      fprintf( Note, "OPT__FLAG_CURRENT              % d\n",      OPT__FLAG_CURRENT         );
#     endif
#     ifdef SRHD
      fprintf( Note, "OPT__FLAG_LRTZ_GRADIENT        % d\n",      OPT__FLAG_LRTZ_GRADIENT   );
#     endif
#     ifdef SUPPORT_GRACKLE
      fprintf( Note, "OPT__FLAG_COOLING_LEN          % d\n",      OPT__FLAG_COOLING_LEN     );
#     endif
#     endif
#     if ( MODEL == ELBDM )
      fprintf( Note, "OPT__FLAG_ENGY_DENSITY         % d\n",      OPT__FLAG_ENGY_DENSITY    );
      fprintf( Note, "OPT__FLAG_SPECTRAL             % d\n",      OPT__FLAG_SPECTRAL        );
      fprintf( Note, "OPT__FLAG_SPECTRAL_N           % d\n",      OPT__FLAG_SPECTRAL_N      );
#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
      fprintf( Note, "OPT__FLAG_INTERFERENCE         % d\n",      OPT__FLAG_INTERFERENCE    );
#     endif
#     endif // #if ( MODEL == ELBDM )
      fprintf( Note, "OPT__FLAG_LOHNER_DENS          % d\n",      OPT__FLAG_LOHNER_DENS     );
#     if ( MODEL == HYDRO )
      fprintf( Note, "OPT__FLAG_LOHNER_ENGY          % d\n",      OPT__FLAG_LOHNER_ENGY     );
      fprintf( Note, "OPT__FLAG_LOHNER_PRES          % d\n",      OPT__FLAG_LOHNER_PRES     );
      fprintf( Note, "OPT__FLAG_LOHNER_TEMP          % d\n",      OPT__FLAG_LOHNER_TEMP     );
      fprintf( Note, "OPT__FLAG_LOHNER_ENTR          % d\n",      OPT__FLAG_LOHNER_ENTR     );
#     ifdef COSMIC_RAY
      fprintf( Note, "OPT__FLAG_LOHNER_CRAY          % d\n",      OPT__FLAG_LOHNER_CRAY     );
#     endif
#     endif
      fprintf( Note, "OPT__FLAG_LOHNER_FORM           %s\n",      (OPT__FLAG_LOHNER_FORM==LOHNER_FLASH1   ) ? "LOHNER_FLASH1"    :
                                                                  (OPT__FLAG_LOHNER_FORM==LOHNER_FLASH2   ) ? "LOHNER_FLASH2"    :
                                                                  (OPT__FLAG_LOHNER_FORM==LOHNER_FORM_INV1) ? "LOHNER_FORM_INV1" :
                                                                  (OPT__FLAG_LOHNER_FORM==LOHNER_FORM_INV2) ? "LOHNER_FORM_INV2" :
                                                                                                              "UNKNOWN" );
      fprintf( Note, "OPT__FLAG_USER                 % d\n",      OPT__FLAG_USER            );
      fprintf( Note, "OPT__FLAG_USER_NUM             % d\n",      OPT__FLAG_USER_NUM        );
      fprintf( Note, "OPT__FLAG_REGION               % d\n",      OPT__FLAG_REGION          );
      fprintf( Note, "OPT__FLAG_ANGULAR              % d\n",      OPT__FLAG_ANGULAR         );
      if ( OPT__FLAG_ANGULAR )
      {
      fprintf( Note, "   FLAG_ANGULAR_CEN_X          % 14.7e\n",  FLAG_ANGULAR_CEN_X        );
      fprintf( Note, "   FLAG_ANGULAR_CEN_Y          % 14.7e\n",  FLAG_ANGULAR_CEN_Y        );
      fprintf( Note, "   FLAG_ANGULAR_CEN_Z          % 14.7e\n",  FLAG_ANGULAR_CEN_Z        );
      }
      fprintf( Note, "OPT__FLAG_RADIAL               % d\n",      OPT__FLAG_RADIAL          );
      if ( OPT__FLAG_RADIAL )
      {
      fprintf( Note, "   FLAG_RADIAL_CEN_X           % 14.7e\n",  FLAG_RADIAL_CEN_X         );
      fprintf( Note, "   FLAG_RADIAL_CEN_Y           % 14.7e\n",  FLAG_RADIAL_CEN_Y         );
      fprintf( Note, "   FLAG_RADIAL_CEN_Z           % 14.7e\n",  FLAG_RADIAL_CEN_Z         );
      }
#     ifdef PARTICLE
      fprintf( Note, "OPT__FLAG_NPAR_PATCH           % d\n",      OPT__FLAG_NPAR_PATCH      );
      fprintf( Note, "OPT__FLAG_NPAR_CELL            % d\n",      OPT__FLAG_NPAR_CELL       );
      fprintf( Note, "OPT__FLAG_PAR_MASS_CELL        % d\n",      OPT__FLAG_PAR_MASS_CELL   );
      fprintf( Note, "OPT__FLAG_PAR_TARGET           % d\n",      OPT__FLAG_PAR_TARGET      );
      fprintf( Note, "OPT__FLAG_PAR_TARGET_SIB       % d\n",      OPT__FLAG_PAR_TARGET_SIB  );
#     endif
#     ifdef COSMIC_RAY
      fprintf( Note, "OPT__FLAG_CRAY                 % d\n",      OPT__FLAG_CRAY            );
#     endif
      fprintf( Note, "OPT__NO_FLAG_NEAR_BOUNDARY     % d\n",      OPT__NO_FLAG_NEAR_BOUNDARY);
      fprintf( Note, "OPT__PATCH_COUNT               % d\n",      OPT__PATCH_COUNT          );
#     ifdef PARTICLE
      fprintf( Note, "OPT__PARTICLE_COUNT            % d\n",      OPT__PARTICLE_COUNT       );
#     endif
      fprintf( Note, "OPT__REUSE_MEMORY              % d\n",      OPT__REUSE_MEMORY         );
      fprintf( Note, "OPT__MEMORY_POOL               % d\n",      OPT__MEMORY_POOL          );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of parallelization
#     ifndef SERIAL
      fprintf( Note, "Parameters of Parallelization\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "Flu_ParaBuf                    % d\n",      Flu_ParaBuf               );
#     ifdef GRAVITY
      fprintf( Note, "Pot_ParaBuf                    % d\n",      Pot_ParaBuf               );
      fprintf( Note, "Rho_ParaBuf                    % d\n",      Rho_ParaBuf               );
#     endif
#     ifdef FEEDBACK
      fprintf( Note, "FB_ParaBuf                     % d\n",      FB_ParaBuf                );
#     endif
#     ifdef LOAD_BALANCE
      fprintf( Note, "LB_WLI_MAX                     % 14.7e\n",  amr->LB->WLI_Max          );
#     ifdef PARTICLE
      fprintf( Note, "LB_PAR_WEIGHT                  % 14.7e\n",  amr->LB->Par_Weight       );
#     endif
      fprintf( Note, "OPT__RECORD_LOAD_BALANCE       % d\n",      OPT__RECORD_LOAD_BALANCE  );
      fprintf( Note, "OPT__LB_EXCHANGE_FATHER        % d\n",      OPT__LB_EXCHANGE_FATHER   );
#     endif // #ifdef LOAD_BALANCE
      fprintf( Note, "OPT__MINIMIZE_MPI_BARRIER      % d\n",      OPT__MINIMIZE_MPI_BARRIER );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif // #ifndef SERIAL


//    record the parameters of source terms
      fprintf( Note, "Parameters of Source Terms\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "SRC_ANY                        % d\n",      SrcTerms.Any                    );
#     if ( MODEL == HYDRO )
      fprintf( Note, "SRC_DELEPTONIZATION            % d\n",      SrcTerms.Deleptonization        );
      if ( SrcTerms.Deleptonization ) {
      fprintf( Note, "SRC_DELEP_ENU                  % 14.7e\n",  SrcTerms.Dlep_Enu               );
      fprintf( Note, "SRC_DELEP_RHO1                 % 14.7e\n",  SrcTerms.Dlep_Rho1              );
      fprintf( Note, "SRC_DELEP_RHO2                 % 14.7e\n",  SrcTerms.Dlep_Rho2              );
      fprintf( Note, "SRC_DELEP_YE1                  % 14.7e\n",  SrcTerms.Dlep_Ye1               );
      fprintf( Note, "SRC_DELEP_YE2                  % 14.7e\n",  SrcTerms.Dlep_Ye2               );
      fprintf( Note, "SRC_DELEP_YEC                  % 14.7e\n",  SrcTerms.Dlep_Yec               ); }
#     ifdef NEUTRINO_SCHEME
#     if   ( NEUTRINO_SCHEME == LIGHTBULB )
      fprintf( Note, "SRC_LIGHTBULB                  % d\n",      SrcTerms.Lightbulb              );
      fprintf( Note, "SRC_LIGHTBULB_LNUE             % 14.7e\n",  SrcTerms.Lightbulb_Lnue         );
      fprintf( Note, "SRC_LIGHTBULB_TNUE             % 14.7e\n",  SrcTerms.Lightbulb_Tnue         );
#     elif ( NEUTRINO_SCHEME == LEAKAGE   )
      fprintf( Note, "SRC_LEAKAGE                    % d\n",      SrcTerms.Leakage                );
      fprintf( Note, "SRC_LEAKAGE_NRADIUS            % d\n",      SrcTerms.Leakage_NRadius        );
      fprintf( Note, "SRC_LEAKAGE_NTHETA             % d\n",      SrcTerms.Leakage_NTheta         );
      fprintf( Note, "SRC_LEAKAGE_NPHI               % d\n",      SrcTerms.Leakage_NPhi           );
      fprintf( Note, "SRC_LEAKAGE_BINSIZE_RADIUS     % 14.7e\n",  SrcTerms.Leakage_BinSize_Radius );
      fprintf( Note, "SRC_LEAKAGE_RADIUSMAX          % 14.7e\n",  SrcTerms.Leakage_RadiusMax      );
      fprintf( Note, "SRC_LEAKAGE_RADIUSMIN_LOG      % 14.7e\n",  SrcTerms.Leakage_RadiusMin_Log  );
      fprintf( Note, "SRC_LEAKAGE_NUHEAT             % d\n",      SrcTerms.Leakage_NuHeat         );
      fprintf( Note, "SRC_LEAKAGE_NUHEAT_FAC         % 14.7e\n",  SrcTerms.Leakage_NuHeat_Fac     );
      fprintf( Note, "SRC_LEAKAGE_OPT_TEMP           % d\n",      SrcTerms.Leakage_Opt_Temp       );
#     endif
#     endif // #ifdef NEUTRINO_SCHEME
#     endif // #if ( MODEL == HYDRO )
      fprintf( Note, "SRC_EXACTCOOLING               % d\n",      SrcTerms.ExactCooling           );
#     ifdef EXACT_COOLING
      if ( SrcTerms.ExactCooling ) {
      fprintf( Note, "SRC_EC_TEF_N                   % d\n",      SrcTerms.EC_TEF_N               );
      fprintf( Note, "SRC_EC_DTCOEF                  % 14.7e\n",  SrcTerms.EC_dtCoef              ); }
#     endif
      fprintf( Note, "SRC_USER                       % d\n",      SrcTerms.User                   );
      fprintf( Note, "SRC_GPU_NPGROUP                % d\n",      SRC_GPU_NPGROUP                 );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of Grackle
#     ifdef SUPPORT_GRACKLE
      fprintf( Note, "Parameters of Grackle\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "GRACKLE_ACTIVATE               % d\n",      GRACKLE_ACTIVATE           );
      if ( GRACKLE_ACTIVATE ) {
      fprintf( Note, "GRACKLE_VERBOSE                % d\n",      GRACKLE_VERBOSE            );
#     ifndef COMOVING
      fprintf( Note, "GRACKLE_REDSHIFT               % 14.7e\n",  GRACKLE_REDSHIFT           );
#     endif
      fprintf( Note, "GRACKLE_COOLING                % d\n",      GRACKLE_COOLING            );
      fprintf( Note, "GRACKLE_PRIMORDIAL             % d\n",      GRACKLE_PRIMORDIAL         );
      fprintf( Note, "GRACKLE_METAL                  % d\n",      GRACKLE_METAL              );
      fprintf( Note, "GRACKLE_UV                     % d\n",      GRACKLE_UV                 );
      fprintf( Note, "GRACKLE_CMB_FLOOR              % d\n",      GRACKLE_CMB_FLOOR          );
      fprintf( Note, "GRACKLE_PE_HEATING             % d\n",      GRACKLE_PE_HEATING         );
      fprintf( Note, "GRACKLE_PE_HEATING_RATE        % 14.7e\n",  GRACKLE_PE_HEATING_RATE    );
      fprintf( Note, "GRACKLE_CLOUDY_TABLE            %s\n",      GRACKLE_CLOUDY_TABLE       );
      fprintf( Note, "GRACKLE_THREE_BODY_RATE        % d\n",      GRACKLE_THREE_BODY_RATE    );
      fprintf( Note, "GRACKLE_CIE_COOLING            % d\n",      GRACKLE_CIE_COOLING        );
      fprintf( Note, "GRACKLE_H2_OPA_APPROX          % d\n",      GRACKLE_H2_OPA_APPROX      );
      fprintf( Note, "GRACKLE_USE_V_HEATING_RATE     % d\n",      GRACKLE_USE_V_HEATING_RATE );
      fprintf( Note, "GRACKLE_USE_S_HEATING_RATE     % d\n",      GRACKLE_USE_S_HEATING_RATE );
      fprintf( Note, "GRACKLE_USE_TEMP_FLOOR         % d\n",      GRACKLE_USE_TEMP_FLOOR     );
      fprintf( Note, "GRACKLE_TEMP_FLOOR_SCALAR      % 14.7e\n",  GRACKLE_TEMP_FLOOR_SCALAR  );
      fprintf( Note, "GRACKLE_HYDROGEN_MFRAC         % 14.7e\n",  GRACKLE_HYDROGEN_MFRAC     );
      fprintf( Note, "OPT__UNFREEZE_GRACKLE          % d\n",      OPT__UNFREEZE_GRACKLE      );
      fprintf( Note, "CHE_GPU_NPGROUP                % d\n",      CHE_GPU_NPGROUP            ); }
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif // #ifdef SUPPORT_GRACKLE


//    record the parameters of star formation
#     ifdef STAR_FORMATION
      fprintf( Note, "Parameters of Star Formation\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "SF_CREATE_STAR_SCHEME          % d\n",               SF_CREATE_STAR_SCHEME                          );
      if ( SF_CREATE_STAR_SCHEME != SF_CREATE_STAR_SCHEME_NONE ) {
      fprintf( Note, "SF_CREATE_STAR_CRITERIA        % ld\n",              SF_CREATE_STAR_CRITERIA                        );
      fprintf( Note, "SF_CREATE_STAR_MASS_RATE       % d\n",               SF_CREATE_STAR_MASS_RATE                       );
      fprintf( Note, "SF_CREATE_STAR_PAR_SPAWN       % d\n",               SF_CREATE_STAR_PAR_SPAWN                       );
      fprintf( Note, "SF_CREATE_STAR_RSEED           % d\n",               SF_CREATE_STAR_RSEED                           );
      fprintf( Note, "SF_CREATE_STAR_DET_RANDOM      % d\n",               SF_CREATE_STAR_DET_RANDOM                      );
      fprintf( Note, "SF_CREATE_STAR_MIN_LEVEL       % d\n",               SF_CREATE_STAR_MIN_LEVEL                       );
      if ( SF_CREATE_STAR_CRITERIA & SF_CREATE_STAR_CRITERIA_HIGH_GAS_DENSITY ) {
      fprintf( Note, "SF_CREATE_STAR_MIN_GAS_DENS    % 14.7e\n",           SF_CREATE_STAR_MIN_GAS_DENS                    );
      fprintf( Note, "                              =% 14.7e m_H cm^-3\n", SF_CREATE_STAR_MIN_GAS_DENS*UNIT_D/Const_mH    );
      }
      if ( SF_CREATE_STAR_CRITERIA & SF_CREATE_STAR_CRITERIA_LOW_GAS_TEMPERATURE ) {
      fprintf( Note, "SF_CREATE_STAR_MAX_GAS_TEMP    % 14.7e\n",           SF_CREATE_STAR_MAX_GAS_TEMP                    );
      }
      if ( SF_CREATE_STAR_CRITERIA & SF_CREATE_STAR_CRITERIA_UNRESOLVED_JEANS_LENGTH ) {
      fprintf( Note, "SF_CREATE_STAR_MAX_GAS_JEANSL  % 14.7e\n",           SF_CREATE_STAR_MAX_GAS_JEANSL                  );
      }
      if ( SF_CREATE_STAR_MASS_RATE == SF_CREATE_STAR_MASS_RATE_CONST_EFF_PER_TFF ) {
      fprintf( Note, "SF_CREATE_STAR_MASS_EFF        % 14.7e\n",           SF_CREATE_STAR_MASS_EFF                        );
      }
      if ( SF_CREATE_STAR_PAR_SPAWN == SF_CREATE_STAR_PAR_SPAWN_STOCHASTIC_MIN_MASS ) {
      fprintf( Note, "SF_CREATE_STAR_MIN_STAR_MASS   % 14.7e\n",           SF_CREATE_STAR_MIN_STAR_MASS                   );
      fprintf( Note, "                              =% 14.7e Msun\n",      SF_CREATE_STAR_MIN_STAR_MASS*UNIT_M/Const_Msun );
      }
      fprintf( Note, "SF_CREATE_STAR_MAX_STAR_MFRAC  % 14.7e\n",           SF_CREATE_STAR_MAX_STAR_MFRAC                  ); }
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif // #ifdef STAR_FORMATION


//    record the parameters of feedback
#     ifdef FEEDBACK
      fprintf( Note, "Parameters of Feedback\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "FB_LEVEL                       % d\n",      FB_LEVEL                );
      fprintf( Note, "FB_RSEED                       % d\n",      FB_RSEED                );
      fprintf( Note, "FB_SNE                         % d\n",      FB_SNE                  );
      fprintf( Note, "FB_USER                        % d\n",      FB_USER                 );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif // #ifdef FEEDBACK


//    record the parameters of cosmic ray
#     ifdef COSMIC_RAY
      fprintf( Note, "Parameters of Cosmic Rays\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "GAMMA_CR                       % 14.7e\n",  GAMMA_CR                );
#     ifdef CR_DIFFUSION
      fprintf( Note, "CR_DIFF_PARA                   % 14.7e\n",  CR_DIFF_PARA            );
      fprintf( Note, "CR_DIFF_PERP                   % 14.7e\n",  CR_DIFF_PERP            );
      fprintf( Note, "CR_DIFF_MIN_B                  % 14.7e\n",  CR_DIFF_MIN_B           );
#     endif // #ifdef CR_DIFFUSION
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n");
#     endif // #ifdef COSMIC_RAY

//    record the parameters of viscosity
#     ifdef VISCOSITY
      fprintf( Note, "Parameters of Viscosity\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "VISCOSITY_TYPE                  %d\n",      VISCOSITY_TYPE           );
      fprintf( Note, "VISCOSITY_FLUX_TYPE             %d\n",      VISCOSITY_FLUX_TYPE      );
      fprintf( Note, "VISCOSITY_COEFF_TYPE            %d\n",      VISCOSITY_COEFF_TYPE     );
      fprintf( Note, "VISCOSITY_CONSTANT_COEFF        %13.7e\n",  VISCOSITY_CONSTANT_COEFF );
      fprintf( Note, "VISCOSITY_SPITZER_FRAC          %13.7e\n",  VISCOSITY_SPITZER_FRAC   );
      fprintf( Note, "VISCOSITY_COULOMB_LOG           %13.7e\n",  VISCOSITY_COULOMB_LOG    );
      fprintf( Note, "VISCOSITY_MAX_DIFFUSIVITY       %13.7e\n",  VISCOSITY_MAX_DIFFUSIVITY  );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n");
#     endif // #ifdef VISCOSITY

//    record the parameters of conduction
#     ifdef CONDUCTION
      fprintf( Note, "Parameters of Conduction\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "CONDUCTION_TYPE                 %d\n",      CONDUCTION_TYPE         );
      fprintf( Note, "CONDUCTION_FLUX_TYPE            %d\n",      CONDUCTION_FLUX_TYPE    );
      fprintf( Note, "CONDUCTION_CONSTANT_COEFF       %13.7e\n",  CONDUCTION_CONSTANT_COEFF  );
      fprintf( Note, "CONDUCTION_SPITZER_FRAC         %13.7e\n",  CONDUCTION_SPITZER_FRAC );
      fprintf( Note, "CONDUCTION_COULOMB_LOG          %13.7e\n",  CONDUCTION_COULOMB_LOG  );
      fprintf( Note, "CONDUCTION_MAX_DIFFUSIVITY      %13.7e\n",  CONDUCTION_MAX_DIFFUSIVITY  );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n");
#     endif // #ifdef CONDUCTION

//    record the parameters of Fluid solver in different models
      fprintf( Note, "Parameters of Fluid Solver (in different models)\n" );
      fprintf( Note, "***********************************************************************************\n" );
#     if   ( MODEL == HYDRO )
      fprintf( Note, "GAMMA                          % 14.7e\n",  GAMMA                   );
      fprintf( Note, "MOLECULAR_WEIGHT               % 14.7e\n",  MOLECULAR_WEIGHT        );
      fprintf( Note, "MU_NORM                        % 14.7e\n",  MU_NORM                 );
      fprintf( Note, "ISO_TEMP                       % 14.7e\n",  ISO_TEMP                );
#     if ( EOS == EOS_NUCLEAR )
      fprintf( Note, "NUC_TABLE                       %s\n",      NUC_TABLE               );
      fprintf( Note, "NUC_INT_SCHEME_AUX              %s\n",      ( NUC_INT_SCHEME_AUX  == NUC_INT_LINEAR ) ? "LINEAR" :
                                                                  ( NUC_INT_SCHEME_AUX  == NUC_INT_CUBIC  ) ? "CUBIC"  :
                                                                                                              "UNKNOWN" );
      fprintf( Note, "NUC_INT_SCHEME_MAIN             %s\n",      ( NUC_INT_SCHEME_MAIN == NUC_INT_LINEAR ) ? "LINEAR" :
                                                                  ( NUC_INT_SCHEME_MAIN == NUC_INT_CUBIC  ) ? "CUBIC"  :
                                                                                                              "UNKNOWN" );
#     endif
      fprintf( Note, "MINMOD_COEFF                   % 14.7e\n",  MINMOD_COEFF            );
      fprintf( Note, "MINMOD_MAX_ITER                % d\n",      MINMOD_MAX_ITER         );
      fprintf( Note, "OPT__LR_LIMITER                 %s\n",      ( OPT__LR_LIMITER == LR_LIMITER_VANLEER    ) ? "VANLEER"    :
                                                                  ( OPT__LR_LIMITER == LR_LIMITER_GMINMOD    ) ? "GMINMOD"    :
                                                                  ( OPT__LR_LIMITER == LR_LIMITER_ALBADA     ) ? "ALBADA"     :
                                                                  ( OPT__LR_LIMITER == LR_LIMITER_VL_GMINMOD ) ? "VL_GMINMOD" :
                                                                  ( OPT__LR_LIMITER == LR_LIMITER_EXTPRE     ) ? "EXTPRE"     :
                                                                  ( OPT__LR_LIMITER == LR_LIMITER_CENTRAL    ) ? "CENTRAL"    :
                                                                  ( OPT__LR_LIMITER == LR_LIMITER_ATHENA     ) ? "ATHENA"     :
                                                                  ( OPT__LR_LIMITER == LR_LIMITER_NONE       ) ? "NONE"       :
                                                                                                                 "UNKNOWN" );
      fprintf( Note, "OPT__1ST_FLUX_CORR              %s\n",      ( OPT__1ST_FLUX_CORR == FIRST_FLUX_CORR_3D   ) ? "3D"   :
                                                                  ( OPT__1ST_FLUX_CORR == FIRST_FLUX_CORR_3D1D ) ? "3D1D" :
                                                                  ( OPT__1ST_FLUX_CORR == FIRST_FLUX_CORR_NONE ) ? "NONE" :
                                                                                                                   "UNKNOWN" );
      fprintf( Note, "OPT__1ST_FLUX_CORR_SCHEME       %s\n",      ( OPT__1ST_FLUX_CORR_SCHEME == RSOLVER_1ST_ROE  ) ? "RSOLVER_1ST_ROE"  :
                                                                  ( OPT__1ST_FLUX_CORR_SCHEME == RSOLVER_1ST_HLLC ) ? "RSOLVER_1ST_HLLC" :
                                                                  ( OPT__1ST_FLUX_CORR_SCHEME == RSOLVER_1ST_HLLE ) ? "RSOLVER_1ST_HLLE" :
                                                                  ( OPT__1ST_FLUX_CORR_SCHEME == RSOLVER_1ST_HLLD ) ? "RSOLVER_1ST_HLLD" :
                                                                  ( OPT__1ST_FLUX_CORR_SCHEME == RSOLVER_1ST_NONE ) ? "NONE"             :
                                                                                                                "UNKNOWN" );
#     ifdef DUAL_ENERGY
      fprintf( Note, "DUAL_ENERGY_SWITCH             % 14.7e\n",  DUAL_ENERGY_SWITCH       );
#     endif
#     ifdef MHD
      fprintf( Note, "OPT__SAME_INTERFACE_B          % d\n",      OPT__SAME_INTERFACE_B    );
#     endif

#     elif ( MODEL == ELBDM )
      if ( OPT__UNIT ) {
//    since the mass unit in cosmological simulation has the 1/h dependence, the actual ELBDM_MASS adopted in the
//    cosmological simulation also depends on 1/h
//    --> however, Planck constant also depends on 1/h^2 --> ELBDM_ETA depends on h
//    --> since Planck constant is a real constant which cannot be changed, it's more appropriate to express
//        ELBDM particle mass as ev/c^2*h (not ev/c^2/h), just like the length unit Mpc/h
//    --> for a given simulation result, we can always reinterpret h to give different box size and ELBDM particle mass
//    --> for example, the simulations results with h=1, m=1.0e-22 eV can be reinterpreted as h=0.5, m=5.0e-23 eV
//    --> also note that this data reinterpretation is purely based on redefining basic units and is different from the
//        scaling symmetry in ELBDM
#     ifdef COMOVING
      fprintf( Note, "ELBDM_MASS                     % 14.7e %s\n",  ELBDM_MASS*UNIT_M/(HUBBLE0*Const_eV/SQR(Const_c)), "h*ev/c^2" );
      fprintf( Note, "                              =% 14.7e %s (assuming h =% 14.7e)\n",
                                                                     ELBDM_MASS*UNIT_M/(Const_eV/SQR(Const_c)), "ev/c^2", HUBBLE0 );
#     else
      fprintf( Note, "ELBDM_MASS                     % 14.7e %s\n",  ELBDM_MASS*UNIT_M/(Const_eV/SQR(Const_c)), "ev/c^2" );
#     endif
      }
      else {
      fprintf( Note, "ELBDM_MASS                     % 14.7e\n",     ELBDM_MASS              );
      }
      fprintf( Note, "ELBDM_PLANCK_CONST             % 14.7e\n",     ELBDM_PLANCK_CONST      );
      fprintf( Note, "ELBDM_ETA                      % 14.7e\n",     ELBDM_ETA               );
#     ifdef QUARTIC_SELF_INTERACTION
      fprintf( Note, "ELBDM_LAMBDA                   % 14.7e\n",     ELBDM_LAMBDA            );
#     endif
      fprintf( Note, "ELBDM_TAYLOR3_COEFF            % 14.7e\n",     ELBDM_TAYLOR3_COEFF     );
      fprintf( Note, "ELBDM_TAYLOR3_AUTO             % d\n",         ELBDM_TAYLOR3_AUTO      );
      fprintf( Note, "ELBDM_REMOVE_MOTION_CM         % d\n",         ELBDM_REMOVE_MOTION_CM  );
      fprintf( Note, "ELBDM_RESCALE_MASS_ERROR       % d\n",         ELBDM_RESCALE_MASS_ERROR);
      fprintf( Note, "ELBDM_RESCALE_MASS_STEPS       % d\n",         ELBDM_RESCALE_MASS_STEPS);
      fprintf( Note, "ELBDM_BASE_SPECTRAL            % d\n",         ELBDM_BASE_SPECTRAL     );
#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
      fprintf( Note, "ELBDM_MATCH_PHASE              % d\n",         ELBDM_MATCH_PHASE       );
      fprintf( Note, "ELBDM_FIRST_WAVE_LEVEL         % d\n",         ELBDM_FIRST_WAVE_LEVEL  );
#     endif

#     else
#     error : ERROR : unsupported MODEL !!
#     endif // MODEL
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of Fluid solver in different models
      fprintf( Note, "Parameters of Fluid Solver (in all models)\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "FLU_GPU_NPGROUP                % d\n",      FLU_GPU_NPGROUP          );
      fprintf( Note, "GPU_NSTREAM                    % d\n",      GPU_NSTREAM              );
      fprintf( Note, "OPT__FIXUP_FLUX                % d\n",      OPT__FIXUP_FLUX          );

//    target scalars to be applied fix-up flux operations
      if ( OPT__FIXUP_FLUX ) {
      fprintf( Note, "   Target fields               "                                     );
      for (int v=0; v<NCOMP_TOTAL; v++)
      if ( FixUpVar_Flux & (1L<<v) )
      fprintf( Note, " %s",                                       FieldLabel[v]            );
      fprintf( Note, "\n" ); }

#     ifdef MHD
      fprintf( Note, "OPT__FIXUP_ELECTRIC            % d\n",      OPT__FIXUP_ELECTRIC      );
#     endif
      fprintf( Note, "OPT__FIXUP_RESTRICT            % d\n",      OPT__FIXUP_RESTRICT      );

//    target scalars to be applied fix-up restrict operations
      if ( OPT__FIXUP_RESTRICT ) {
      fprintf( Note, "   Target fields               "                                     );
      for (int v=0; v<NCOMP_TOTAL; v++)
      if ( FixUpVar_Restrict & (1L<<v) )
      fprintf( Note, " %s",                                       FieldLabel[v]            );
      fprintf( Note, "\n" ); }

      fprintf( Note, "OPT__CORR_AFTER_ALL_SYNC       % d\n",      OPT__CORR_AFTER_ALL_SYNC );
      fprintf( Note, "Passive_Floor_Off              % d\n",      -1                       );

//    target passive scalars to NOT be applied floor operations
      fprintf( Note, "   Target fields               "                                     );
      for (int v=0; v<NCOMP_TOTAL; v++)
      if ( ( PassiveFloorMask & (1L<<v) ) == 0 )
      fprintf( Note, " %s",                                       FieldLabel[v]            );
      fprintf( Note, "\n" );

      fprintf( Note, "OPT__NORMALIZE_PASSIVE         % d\n",      OPT__NORMALIZE_PASSIVE   );

//    target passive scalars to be normalized
      fprintf( Note, "   Number of fields            % d\n",      PassiveNorm_NVar         );
#     if ( NCOMP_PASSIVE > 0 )
      if ( PassiveNorm_NVar > 0 ) {
      fprintf( Note, "   Target fields               "                                     );
      for (int v=0; v<PassiveNorm_NVar; v++)
      fprintf( Note, " %s",                                       FieldLabel[ NCOMP_FLUID + PassiveNorm_VarIdx[v] ] );
      fprintf( Note, "\n" ); }
#     endif

      fprintf( Note, "OPT__INT_FRAC_PASSIVE_LR       % d\n",      OPT__INT_FRAC_PASSIVE_LR );

//    target passive scalars to be interpolated in fractional form
      fprintf( Note, "   Number of fields            % d\n",      PassiveIntFrac_NVar      );
#     if ( NCOMP_PASSIVE > 0 )
      if ( PassiveIntFrac_NVar > 0 ) {
      fprintf( Note, "   Target fields               "                                     );
      for (int v=0; v<PassiveIntFrac_NVar; v++)
      fprintf( Note, " %s",                                       FieldLabel[ NCOMP_FLUID + PassiveIntFrac_VarIdx[v] ] );
      fprintf( Note, "\n" ); }
#     endif

      fprintf( Note, "OPT__OVERLAP_MPI               % d\n",      OPT__OVERLAP_MPI         );
      fprintf( Note, "OPT__RESET_FLUID               % d\n",      OPT__RESET_FLUID         );
      fprintf( Note, "OPT__RESET_FLUID_INIT          % d\n",      OPT__RESET_FLUID_INIT    );
      if ( OPT__RESET_FLUID || OPT__RESET_FLUID_INIT ) {
      fprintf( Note, "   Reset fluid                  %s\n",      (Flu_ResetByUser_Func_Ptr  !=NULL)?"ON":"OFF" );
#     ifdef MHD
      fprintf( Note, "   Reset magnetic field         %s\n",      (MHD_ResetByUser_BField_Ptr!=NULL)?"ON":"OFF" );
      fprintf( Note, "   Use vector potential         %s\n",      (MHD_ResetByUser_VecPot_Ptr!=NULL)?"ON":"OFF" );
#     endif
      }
      fprintf( Note, "OPT__FREEZE_FLUID              % d\n",      OPT__FREEZE_FLUID        );
      fprintf( Note, "OPT__FREEZE_HYDRO              % d\n",      OPT__FREEZE_HYDRO        );
#     if ( MODEL == HYDRO  ||  MODEL == ELBDM )
      fprintf( Note, "MIN_DENS                       % 14.7e\n",  MIN_DENS                 );
#     endif
#     if ( MODEL == HYDRO )
      fprintf( Note, "MIN_PRES                       % 14.7e\n",  MIN_PRES                 );
      fprintf( Note, "MIN_EINT                       % 14.7e\n",  MIN_EINT                 );
      fprintf( Note, "MIN_TEMP                       % 14.7e\n",  MIN_TEMP                 );
      fprintf( Note, "MIN_ENTR                       % 14.7e\n",  MIN_ENTR                 );
      fprintf( Note, "OPT__CHECK_PRES_AFTER_FLU      % d\n",      OPT__CHECK_PRES_AFTER_FLU);
      fprintf( Note, "OPT__LAST_RESORT_FLOOR         % d\n",      OPT__LAST_RESORT_FLOOR   );
      fprintf( Note, "JEANS_MIN_PRES                 % d\n",      JEANS_MIN_PRES           );
      if ( JEANS_MIN_PRES ) {
      fprintf( Note, "JEANS_MIN_PRES_LEVEL           % d\n",      JEANS_MIN_PRES_LEVEL     );
      fprintf( Note, "JEANS_MIN_PRES_NCELL           % d\n",      JEANS_MIN_PRES_NCELL     ); }
#     endif
      fprintf( Note, "WITH_COARSE_FINE_FLUX          % d\n",      amr->WithFlux            );
#     ifdef MHD
      fprintf( Note, "WITH_COARSE_FINE_ELECTRIC      % d\n",      amr->WithElectric        );
#     endif
#     ifndef SERIAL
      int MPI_Thread_Status;
      MPI_Query_thread( &MPI_Thread_Status );
      fprintf( Note, "MPI Thread Level                " );
      switch ( MPI_Thread_Status )
      {
         case MPI_THREAD_SINGLE:       fprintf( Note, "MPI_THREAD_SINGLE\n" );       break;
         case MPI_THREAD_FUNNELED:     fprintf( Note, "MPI_THREAD_FUNNELED\n" );     break;
         case MPI_THREAD_SERIALIZED:   fprintf( Note, "MPI_THREAD_SERIALIZED\n" );   break;
         case MPI_THREAD_MULTIPLE:     fprintf( Note, "MPI_THREAD_MULTIPLE\n" );     break;

         default:                      fprintf( Note, "UNKNOWN\n" );
      }
#     endif
#     if ( SUPPORT_FFTW == FFTW3 )
      fprintf( Note, "FFTW3_Double_OMP_Enabled       % d\n",      FFTW3_Double_OMP_Enabled );
      fprintf( Note, "FFTW3_Single_OMP_Enabled       % d\n",      FFTW3_Single_OMP_Enabled );
#     endif // # if ( SUPPORT_FFTW == FFTW3 )
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of Poisson and Gravity solvers
#     ifdef GRAVITY
      fprintf( Note, "Parameters of Poisson and Gravity Solvers\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "NEWTON_G                       % 14.7e\n",  NEWTON_G                );
#     if   ( POT_SCHEME == SOR )
      fprintf( Note, "SOR_OMEGA                      % 14.7e\n",  SOR_OMEGA               );
      fprintf( Note, "SOR_MAX_ITER                   % d\n",      SOR_MAX_ITER            );
      fprintf( Note, "SOR_MIN_ITER                   % d\n",      SOR_MIN_ITER            );
#     elif ( POT_SCHEME == MG )
      fprintf( Note, "MG_MAX_ITER                    % d\n",      MG_MAX_ITER             );
      fprintf( Note, "MG_NPRE_SMOOTH                 % d\n",      MG_NPRE_SMOOTH          );
      fprintf( Note, "MG_NPOST_SMOOTH                % d\n",      MG_NPOST_SMOOTH         );
      fprintf( Note, "MG_TOLERATED_ERROR             % 14.7e\n",  MG_TOLERATED_ERROR      );
#     endif
      fprintf( Note, "POT_GPU_NPGROUP                % d\n",      POT_GPU_NPGROUP         );
      fprintf( Note, "OPT__GRA_P5_GRADIENT           % d\n",      OPT__GRA_P5_GRADIENT    );
      fprintf( Note, "OPT__SELF_GRAVITY              % d\n",      OPT__SELF_GRAVITY       );
      fprintf( Note, "OPT__EXT_ACC                   % d\n",      OPT__EXT_ACC            );
      fprintf( Note, "OPT__EXT_POT                   % d\n",      OPT__EXT_POT            );
      if ( OPT__EXT_POT == EXT_POT_TABLE ) {
      fprintf( Note, "EXT_POT_TABLE_NAME              %s\n",      EXT_POT_TABLE_NAME      );
      fprintf( Note, "EXT_POT_TABLE_NPOINT_X         % d\n",      EXT_POT_TABLE_NPOINT[0] );
      fprintf( Note, "EXT_POT_TABLE_NPOINT_Y         % d\n",      EXT_POT_TABLE_NPOINT[1] );
      fprintf( Note, "EXT_POT_TABLE_NPOINT_Z         % d\n",      EXT_POT_TABLE_NPOINT[2] );
      fprintf( Note, "EXT_POT_TABLE_DH_X             % 14.7e\n",  EXT_POT_TABLE_DH[0]     );
      fprintf( Note, "EXT_POT_TABLE_DH_Y             % 14.7e\n",  EXT_POT_TABLE_DH[1]     );
      fprintf( Note, "EXT_POT_TABLE_DH_Z             % 14.7e\n",  EXT_POT_TABLE_DH[2]     );
      fprintf( Note, "EXT_POT_TABLE_EDGEL_X          % 14.7e\n",  EXT_POT_TABLE_EDGEL[0]  );
      fprintf( Note, "EXT_POT_TABLE_EDGEL_Y          % 14.7e\n",  EXT_POT_TABLE_EDGEL[1]  );
      fprintf( Note, "EXT_POT_TABLE_EDGEL_Z          % 14.7e\n",  EXT_POT_TABLE_EDGEL[2]  );
      fprintf( Note, "EXT_POT_TABLE_FLOAT8           % d\n",      EXT_POT_TABLE_FLOAT8    ); }
#     ifdef GREP
      if ( OPT__EXT_POT == EXT_POT_GREP ) {
      fprintf( Note, "GREP_CENTER_METHOD             % d\n",      GREP_CENTER_METHOD      );
      fprintf( Note, "GREP_MAXITER                   % d\n",      GREP_MAXITER            );
      fprintf( Note, "GREP_LOGBIN                    % d\n",      GREP_LOGBIN             );
      fprintf( Note, "GREP_LOGBINRATIO               % 14.7e\n",  GREP_LOGBINRATIO        );
      fprintf( Note, "GREP_MAXRADIUS                 % 14.7e\n",  GREP_MAXRADIUS          );
      fprintf( Note, "GREP_MINBINSIZE                % 14.7e\n",  GREP_MINBINSIZE         );
      fprintf( Note, "GREP_OPT_FIXUP                 % d\n",      GREP_OPT_FIXUP          );
      fprintf( Note, "GREP_OPT_PRES                  % d\n",      GREP_OPT_PRES           ); }
#     endif
      fprintf( Note, "OPT__GRAVITY_EXTRA_MASS        % d\n",      OPT__GRAVITY_EXTRA_MASS );
      fprintf( Note, "AveDensity_Init                % 14.7e\n",  AveDensity_Init         );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif // #ifdef GRAVITY


//    record the parameters of initialization
      fprintf( Note, "Parameters of Initialization\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "OPT__INIT                      % d\n",      OPT__INIT                 );
      fprintf( Note, "RESTART_LOAD_NRANK             % d\n",      RESTART_LOAD_NRANK        );
      fprintf( Note, "OPT__RESTART_RESET             % d\n",      OPT__RESTART_RESET        );
      fprintf( Note, "OPT__UM_IC_LEVEL               % d\n",      OPT__UM_IC_LEVEL          );
      fprintf( Note, "OPT__UM_IC_NLEVEL              % d\n",      OPT__UM_IC_NLEVEL         );
      fprintf( Note, "OPT__UM_IC_NVAR                % d\n",      OPT__UM_IC_NVAR           );
      fprintf( Note, "OPT__UM_IC_FORMAT              % d\n",      OPT__UM_IC_FORMAT         );
      fprintf( Note, "OPT__UM_IC_FLOAT8              % d\n",      OPT__UM_IC_FLOAT8         );
      fprintf( Note, "OPT__UM_IC_DOWNGRADE           % d\n",      OPT__UM_IC_DOWNGRADE      );
      fprintf( Note, "OPT__UM_IC_REFINE              % d\n",      OPT__UM_IC_REFINE         );
      fprintf( Note, "OPT__UM_IC_LOAD_NRANK          % d\n",      OPT__UM_IC_LOAD_NRANK     );
      fprintf( Note, "OPT__INIT_RESTRICT             % d\n",      OPT__INIT_RESTRICT        );
      fprintf( Note, "OPT__INIT_GRID_WITH_OMP        % d\n",      OPT__INIT_GRID_WITH_OMP   );
      fprintf( Note, "OPT__GPUID_SELECT              % d\n",      OPT__GPUID_SELECT         );
      fprintf( Note, "INIT_SUBSAMPLING_NCELL         % d\n",      INIT_SUBSAMPLING_NCELL    );
#     ifdef MHD
      fprintf( Note, "OPT__INIT_BFIELD_BYVECPOT      % d\n",      OPT__INIT_BFIELD_BYVECPOT );
#     endif
#     ifdef SUPPORT_FFTW
      fprintf( Note, "OPT__FFTW_STARTUP               " );
      switch ( OPT__FFTW_STARTUP )
      {
         case FFTW_STARTUP_ESTIMATE:    fprintf( Note, "FFTW_ESTIMATE\n" );               break;
         case FFTW_STARTUP_MEASURE:     fprintf( Note, "FFTW_MEASURE\n" );                break;
         case FFTW_STARTUP_PATIENT:     fprintf( Note, "FFTW_PATIENT\n" );                break;

         default:                       fprintf( Note, "UNKNOWN\n" );
      } // switch ( OPT__FFTW_STARTUP )
#     endif // # ifdef SUPPORT_FFTW

//    refinement region for OPT__UM_IC_NLEVEL>1
      if ( OPT__INIT == INIT_BY_FILE  &&  OPT__UM_IC_NLEVEL > 1 ) {

      const int (*RefineRegion)[6] = ( int(*)[6] )UM_IC_RefineRegion;

      fprintf( Note, "\n" );
      fprintf( Note, "Input__UM_IC_RefineRegion\n" );
      fprintf( Note, "------------------------------------------------------------------------------\n" );
      fprintf( Note, "   %3s  %10s  %10s  %10s  %10s  %10s  %10s\n",
               "dLv", "NP_Skip_xL", "NP_Skip_xR", "NP_Skip_yL", "NP_Skip_yR", "NP_Skip_zL", "NP_Skip_zR" );

      for (int t=0; t<OPT__UM_IC_NLEVEL-1; t++)
      fprintf( Note, "   %3d  %10d  %10d  %10d  %10d  %10d  %10d\n",
               t+1, RefineRegion[t][0], RefineRegion[t][1], RefineRegion[t][2],
                    RefineRegion[t][3], RefineRegion[t][4], RefineRegion[t][5] );
      fprintf( Note, "------------------------------------------------------------------------------\n" );
      fprintf( Note, "\n" ); }

      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of interpolation schemes
      fprintf( Note, "Parameters of Interpolation Schemes\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "OPT__INT_TIME                  % d\n",      OPT__INT_TIME                 );
#     if ( MODEL == HYDRO )
      fprintf( Note, "OPT__INT_PRIM                  % d\n",      OPT__INT_PRIM                 );
#     endif
#     if ( MODEL == ELBDM )
      fprintf( Note, "OPT__INT_PHASE                 % d\n",      OPT__INT_PHASE                );
      fprintf( Note, "OPT__RES_PHASE                 % d\n",      OPT__RES_PHASE                );
#     endif
      fprintf( Note, "OPT__FLU_INT_SCHEME             %s\n",      ( OPT__FLU_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                                  ( OPT__FLU_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                                  ( OPT__FLU_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                                  ( OPT__FLU_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                                  ( OPT__FLU_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                                  ( OPT__FLU_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                                  ( OPT__FLU_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                                  ( OPT__FLU_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                            "UNKNOWN" );
#     ifdef MHD
      fprintf( Note, "OPT__MAG_INT_SCHEME             %s\n",      ( OPT__MAG_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                                  ( OPT__MAG_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                                  ( OPT__MAG_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                                  ( OPT__MAG_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                                  ( OPT__MAG_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                                  ( OPT__MAG_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                                  ( OPT__MAG_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                                  ( OPT__MAG_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                            "UNKNOWN" );
#     endif
#     ifdef GRAVITY
      fprintf( Note, "OPT__POT_INT_SCHEME             %s\n",      ( OPT__POT_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                                  ( OPT__POT_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                                  ( OPT__POT_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                                  ( OPT__POT_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                                  ( OPT__POT_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                                  ( OPT__POT_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                                  ( OPT__POT_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                                  ( OPT__POT_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                            "UNKNOWN" );
      fprintf( Note, "OPT__RHO_INT_SCHEME             %s\n",      ( OPT__RHO_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                                  ( OPT__RHO_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                                  ( OPT__RHO_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                                  ( OPT__RHO_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                                  ( OPT__RHO_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                                  ( OPT__RHO_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                                  ( OPT__RHO_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                                  ( OPT__RHO_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                            "UNKNOWN" );
      fprintf( Note, "OPT__GRA_INT_SCHEME             %s\n",      ( OPT__GRA_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                                  ( OPT__GRA_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                                  ( OPT__GRA_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                                  ( OPT__GRA_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                                  ( OPT__GRA_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                                  ( OPT__GRA_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                                  ( OPT__GRA_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                                  ( OPT__GRA_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                            "UNKNOWN" );
#     endif
      fprintf( Note, "OPT__REF_FLU_INT_SCHEME         %s\n",   ( OPT__REF_FLU_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                               ( OPT__REF_FLU_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                               ( OPT__REF_FLU_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                               ( OPT__REF_FLU_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                               ( OPT__REF_FLU_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                               ( OPT__REF_FLU_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                               ( OPT__REF_FLU_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                               ( OPT__REF_FLU_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                             "UNKNOWN" );
#     ifdef MHD
      fprintf( Note, "OPT__REF_MAG_INT_SCHEME         %s\n",   ( OPT__REF_MAG_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                               ( OPT__REF_MAG_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                               ( OPT__REF_MAG_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                               ( OPT__REF_MAG_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                               ( OPT__REF_MAG_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                               ( OPT__REF_MAG_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                               ( OPT__REF_MAG_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                               ( OPT__REF_MAG_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                             "UNKNOWN" );
#     endif
#     ifdef GRAVITY
      fprintf( Note, "OPT__REF_POT_INT_SCHEME         %s\n",   ( OPT__REF_POT_INT_SCHEME == INT_MINMOD3D ) ? "MINMOD3D" :
                                                               ( OPT__REF_POT_INT_SCHEME == INT_MINMOD1D ) ? "MINMOD1D" :
                                                               ( OPT__REF_POT_INT_SCHEME == INT_VANLEER  ) ? "VANLEER"  :
                                                               ( OPT__REF_POT_INT_SCHEME == INT_CQUAD    ) ? "CQUAD"    :
                                                               ( OPT__REF_POT_INT_SCHEME == INT_QUAD     ) ? "QUAD"     :
                                                               ( OPT__REF_POT_INT_SCHEME == INT_CQUAR    ) ? "CQUAR"    :
                                                               ( OPT__REF_POT_INT_SCHEME == INT_QUAR     ) ? "QUAR"     :
                                                               ( OPT__REF_POT_INT_SCHEME == INT_SPECTRAL ) ? "SPECTRAL" :
                                                                                                             "UNKNOWN" );
#     endif
      fprintf( Note, "INT_MONO_COEFF                 % 14.7e\n",  INT_MONO_COEFF                );
#     ifdef MHD
      fprintf( Note, "INT_MONO_COEFF_B               % 14.7e\n",  INT_MONO_COEFF_B              );
#     endif
      fprintf( Note, "MONO_MAX_ITER                  % d\n",      MONO_MAX_ITER                 );
      fprintf( Note, "INT_OPP_SIGN_0TH_ORDER         % d\n",      INT_OPP_SIGN_0TH_ORDER        );
#     ifdef SUPPORT_SPECTRAL_INT
      fprintf( Note, "SPEC_INT_TABLE_PATH            %s\n",       SPEC_INT_TABLE_PATH           );
      fprintf( Note, "SPEC_INT_GHOST_BOUNDARY        % d\n",      SPEC_INT_GHOST_BOUNDARY       );
#     if ( MODEL == ELBDM )
      fprintf( Note, "SPEC_INT_XY_INSTEAD_DEPHA      % d\n",      SPEC_INT_XY_INSTEAD_DEPHA     );
      fprintf( Note, "SPEC_INT_VORTEX_THRESHOLD      % 14.7e\n",  SPEC_INT_VORTEX_THRESHOLD     );
#     endif
#     endif // #ifdef SUPPORT_SPECTRAL_INT
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of data dump
      fprintf( Note, "Parameters of Data Dump\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "OPT__OUTPUT_TOTAL              % d\n",      OPT__OUTPUT_TOTAL           );
      fprintf( Note, "OPT__OUTPUT_PART               % d\n",      OPT__OUTPUT_PART            );
      fprintf( Note, "OPT__OUTPUT_USER               % d\n",      OPT__OUTPUT_USER            );
      fprintf( Note, "OPT__OUTPUT_TEXT_FORMAT_FLT     %s\n",      OPT__OUTPUT_TEXT_FORMAT_FLT );
      fprintf( Note, "OPT__OUTPUT_TEXT_LENGTH_INT    % d\n",      OPT__OUTPUT_TEXT_LENGTH_INT );
#     ifdef PARTICLE
      fprintf( Note, "OPT__OUTPUT_PAR_MODE           % d\n",      OPT__OUTPUT_PAR_MODE        );
#     ifdef TRACER
      fprintf( Note, "OPT__OUTPUT_PAR_MESH           % d\n",      OPT__OUTPUT_PAR_MESH        );
#     endif
#     endif
      fprintf( Note, "OPT__OUTPUT_BASEPS             % d\n",      OPT__OUTPUT_BASEPS          );
      fprintf( Note, "OPT__OUTPUT_BASE               % d\n",      OPT__OUTPUT_BASE            );
#     ifdef GRAVITY
      fprintf( Note, "OPT__OUTPUT_POT                % d\n",      OPT__OUTPUT_POT             );
#     endif
#     ifdef PARTICLE
      fprintf( Note, "OPT__OUTPUT_PAR_DENS           % d\n",      OPT__OUTPUT_PAR_DENS        );
#     ifdef GRAVITY
      fprintf( Note, "OPT__OUTPUT_PAR_POT            % d\n",      OPT__OUTPUT_PAR_POT         );
#     endif
#     endif
#     ifdef MHD
      fprintf( Note, "OPT__OUTPUT_CC_MAG             % d\n",      OPT__OUTPUT_CC_MAG          );
#     endif
#     if ( MODEL == HYDRO )
      fprintf( Note, "OPT__OUTPUT_PRES               % d\n",      OPT__OUTPUT_PRES            );
      fprintf( Note, "OPT__OUTPUT_TEMP               % d\n",      OPT__OUTPUT_TEMP            );
      fprintf( Note, "OPT__OUTPUT_ENTR               % d\n",      OPT__OUTPUT_ENTR            );
      fprintf( Note, "OPT__OUTPUT_CS                 % d\n",      OPT__OUTPUT_CS              );
      fprintf( Note, "OPT__OUTPUT_DIVVEL             % d\n",      OPT__OUTPUT_DIVVEL          );
      fprintf( Note, "OPT__OUTPUT_MACH               % d\n",      OPT__OUTPUT_MACH            );
#     ifdef MHD
      fprintf( Note, "OPT__OUTPUT_DIVMAG             % d\n",      OPT__OUTPUT_DIVMAG          );
#     endif
#     ifdef VISCOSITY
      fprintf( Note, "OPT__OUTPUT_MU                 % d\n",      OPT__OUTPUT_MU              );
      fprintf( Note, "OPT__OUTPUT_DELTAP             % d\n",      OPT__OUTPUT_DELTAP          );
#     endif
#     ifdef CONDUCTION
      fprintf( Note, "OPT__OUTPUT_KAPPA              % d\n",      OPT__OUTPUT_KAPPA           );
#     endif
      fprintf( Note, "OPT__OUTPUT_USER_FIELD         % d\n",      OPT__OUTPUT_USER_FIELD      );
#     ifdef SRHD
      fprintf( Note, "OPT__OUTPUT_3VELOCITY          % d\n",      OPT__OUTPUT_3VELOCITY       );
      fprintf( Note, "OPT__OUTPUT_LORENTZ            % d\n",      OPT__OUTPUT_LORENTZ         );
      fprintf( Note, "OPT__OUTPUT_ENTHALPY           % d\n",      OPT__OUTPUT_ENTHALPY        );
#     endif
#     ifdef SUPPORT_GRACKLE
      fprintf( Note, "OPT__OUTPUT_GRACKLE_TEMP       % d\n",      OPT__OUTPUT_GRACKLE_TEMP    );
      fprintf( Note, "OPT__OUTPUT_GRACKLE_MU         % d\n",      OPT__OUTPUT_GRACKLE_MU      );
      fprintf( Note, "OPT__OUTPUT_GRACKLE_TCOOL      % d\n",      OPT__OUTPUT_GRACKLE_TCOOL   );
#     endif
#     ifdef DUAL_ENERGY
      fprintf( Note, "OPT__OUTPUT_DUAL_STATUS        % d\n",      OPT__OUTPUT_DUAL_STATUS     );
#     endif
#     endif // #if ( MODEL == HYDRO )
#     if ( MODEL == ELBDM )
      fprintf( Note, "OPT__OUTPUT_ELBDM_VEL          % d\n",      OPT__OUTPUT_ELBDM_VEL       );
      fprintf( Note, "OPT__OUTPUT_ELBDM_Q_POT        % d\n",      OPT__OUTPUT_ELBDM_Q_POT     );
      fprintf( Note, "OPT__OUTPUT_ELBDM_Q_STRESS     % d\n",      OPT__OUTPUT_ELBDM_Q_STRESS  );
#     endif

//    user-defined derived fields
      if ( OPT__OUTPUT_USER_FIELD ) {
      fprintf( Note, "   Number of fields            % d\n",      UserDerField_Num            );
      if ( UserDerField_Num > 0 ) {
      fprintf( Note, "   Labels                      "                                        );
      for (int v=0; v<UserDerField_Num; v++)
      fprintf( Note, " %s",                                       UserDerField_Label[v]       );
      fprintf( Note, "\n" );
      fprintf( Note, "   Units                       "                                        );
      for (int v=0; v<UserDerField_Num; v++)
      fprintf( Note, " %s",                                       UserDerField_Unit [v]       );
      fprintf( Note, "\n" ); } }

      fprintf( Note, "OPT__OUTPUT_MODE               % d\n",      OPT__OUTPUT_MODE            );
      fprintf( Note, "OPT__OUTPUT_RESTART            % d\n",      OPT__OUTPUT_RESTART         );
      fprintf( Note, "OUTPUT_STEP                    % d\n",      OUTPUT_STEP                 );
      fprintf( Note, "OUTPUT_DT                      % 21.14e\n", OUTPUT_DT                   );
      fprintf( Note, "OUTPUT_WALLTIME                % 21.14e\n", OUTPUT_WALLTIME             );
      fprintf( Note, "OUTPUT_WALLTIME_UNIT           % d\n",      OUTPUT_WALLTIME_UNIT        );
      fprintf( Note, "OUTPUT_PART_X                  % 21.14e\n", OUTPUT_PART_X               );
      fprintf( Note, "OUTPUT_PART_Y                  % 21.14e\n", OUTPUT_PART_Y               );
      fprintf( Note, "OUTPUT_PART_Z                  % 21.14e\n", OUTPUT_PART_Z               );
      fprintf( Note, "INIT_DUMPID                    % d\n",      INIT_DUMPID                 );
      fprintf( Note, "OUTPUT_DIR                      %s\n",      OUTPUT_DIR                  );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of yt inline analysis
#     ifdef SUPPORT_LIBYT
      fprintf( Note, "Parameters of YT Inline Analysis\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "YT_SCRIPT                           %s\n",      YT_SCRIPT  );
      fprintf( Note, "YT_VERBOSE                         % d\n",      YT_VERBOSE );
      fprintf( Note, "YT_FIG_BASENAME                     %s\n",      YT_FIG_BASENAME );
#     ifdef LIBYT_JUPYTER
      fprintf( Note, "YT_JUPYTER_USE_CONNECTION_FILE     % d\n",      YT_JUPYTER_USE_CONNECTION_FILE );
#     endif
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
#     endif


//    record the parameters of miscellaneous purposes
      fprintf( Note, "Parameters of Miscellaneous Purposes\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "OPT__VERBOSE                   % d\n",      OPT__VERBOSE             );
      fprintf( Note, "OPT__TIMING_BARRIER            % d\n",      OPT__TIMING_BARRIER      );
      fprintf( Note, "OPT__TIMING_BALANCE            % d\n",      OPT__TIMING_BALANCE      );
      fprintf( Note, "OPT__TIMING_MPI                % d\n",      OPT__TIMING_MPI          );
      fprintf( Note, "OPT__RECORD_NOTE               % d\n",      OPT__RECORD_NOTE         );
      fprintf( Note, "OPT__RECORD_UNPHY              % d\n",      OPT__RECORD_UNPHY        );
      fprintf( Note, "OPT__RECORD_MEMORY             % d\n",      OPT__RECORD_MEMORY       );
      fprintf( Note, "OPT__RECORD_PERFORMANCE        % d\n",      OPT__RECORD_PERFORMANCE  );
      fprintf( Note, "OPT__RECORD_CENTER             % d\n",      OPT__RECORD_CENTER       );
      if ( OPT__RECORD_CENTER )
      {
      fprintf( Note, "   COM_CEN_X                   % 14.7e\n",  COM_CEN_X                );
      fprintf( Note, "   COM_CEN_Y                   % 14.7e\n",  COM_CEN_Y                );
      fprintf( Note, "   COM_CEN_Z                   % 14.7e\n",  COM_CEN_Z                );
      fprintf( Note, "   COM_MAX_R                   % 14.7e\n",  COM_MAX_R                );
      fprintf( Note, "   COM_MIN_RHO                 % 14.7e\n",  COM_MIN_RHO              );
      fprintf( Note, "   COM_TOLERR_R                % 14.7e\n",  COM_TOLERR_R             );
      fprintf( Note, "   COM_MAX_ITER                % d\n",      COM_MAX_ITER             );
      }
      fprintf( Note, "OPT__MANUAL_CONTROL            % d\n",      OPT__MANUAL_CONTROL      );
      fprintf( Note, "OPT__RECORD_USER               % d\n",      OPT__RECORD_USER         );
      fprintf( Note, "OPT__OPTIMIZE_AGGRESSIVE       % d\n",      OPT__OPTIMIZE_AGGRESSIVE );
      fprintf( Note, "OPT__SORT_PATCH_BY_LBIDX       % d\n",      OPT__SORT_PATCH_BY_LBIDX );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the parameters of simulation checks
      fprintf( Note, "Parameters of Simulation Checks\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "OPT__CK_REFINE                 % d\n",      OPT__CK_REFINE            );
      fprintf( Note, "OPT__CK_PROPER_NESTING         % d\n",      OPT__CK_PROPER_NESTING    );
      fprintf( Note, "OPT__CK_CONSERVATION           % d\n",      OPT__CK_CONSERVATION      );
      fprintf( Note, "   ANGMOM_ORIGIN_X             % 14.7e\n",  ANGMOM_ORIGIN_X           );
      fprintf( Note, "   ANGMOM_ORIGIN_Y             % 14.7e\n",  ANGMOM_ORIGIN_Y           );
      fprintf( Note, "   ANGMOM_ORIGIN_Z             % 14.7e\n",  ANGMOM_ORIGIN_Z           );
      fprintf( Note, "OPT__CK_NORMALIZE_PASSIVE      % d\n",      OPT__CK_NORMALIZE_PASSIVE );
      fprintf( Note, "OPT__CK_RESTRICT               % d\n",      OPT__CK_RESTRICT          );
      fprintf( Note, "OPT__CK_FINITE                 % d\n",      OPT__CK_FINITE            );
      fprintf( Note, "OPT__CK_PATCH_ALLOCATE         % d\n",      OPT__CK_PATCH_ALLOCATE    );
      fprintf( Note, "OPT__CK_FLUX_ALLOCATE          % d\n",      OPT__CK_FLUX_ALLOCATE     );
#     if ( MODEL == HYDRO )
      fprintf( Note, "OPT__CK_NEGATIVE               % d\n",      OPT__CK_NEGATIVE          );
#     endif
      fprintf( Note, "OPT__CK_MEMFREE                % 14.7e\n",  OPT__CK_MEMFREE           );
#     ifdef PARTICLE
      fprintf( Note, "OPT__CK_PARTICLE               % d\n",      OPT__CK_PARTICLE          );
#     endif
#     ifdef MHD
      fprintf( Note, "OPT__CK_INTERFACE_B            % d\n",      OPT__CK_INTERFACE_B       );
      fprintf( Note, "OPT__CK_DIVERGENCE_B           % d\n",      OPT__CK_DIVERGENCE_B      );
#     endif
      fprintf( Note, "OPT__CK_INPUT_FLUID            % d\n",      OPT__CK_INPUT_FLUID       );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the flag criterion (density/density gradient/pressure gradient/user-defined)
      if ( OPT__FLAG_RHO )
      {
         fprintf( Note, "Flag Criterion (Density)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level             Density\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_Rho[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_RHO_GRADIENT )
      {
         fprintf( Note, "Flag Criterion (Density Gradient)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level    Density Gradient\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_RhoGradient[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_ANGULAR )
      {
         fprintf( Note, "Flag Criterion (Angular Resolution)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level          AngRes_Max          AngRes_Min        AngRes_Max_R\n");
         for (int lv=0; lv<MAX_LEVEL; lv++)
            fprintf( Note, "%7d%20.7e%20.7e%20.7e\n", lv, FlagTable_Angular[lv][0], FlagTable_Angular[lv][1],
                     FlagTable_Angular[lv][2] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n");
      }

      if ( OPT__FLAG_RADIAL )
      {
         fprintf( Note, "Flag Criterion (Radial Resolution)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level          Refine_Rad\n");
         for (int lv=0; lv<MAX_LEVEL; lv++)
            fprintf( Note, "%7d%20.7e\n", lv, FlagTable_Radial[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n");
      }

#     if   ( MODEL == HYDRO )
      if ( OPT__FLAG_PRES_GRADIENT )
      {
         fprintf( Note, "Flag Criterion (Pressure Gradient in HYDRO)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level   Pressure Gradient\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_PresGradient[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_VORTICITY )
      {
         fprintf( Note, "Flag Criterion (Vorticity in HYDRO)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level           Vorticity\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_Vorticity[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_JEANS )
      {
         fprintf( Note, "Flag Criterion (Jeans Length over Cell Size in HYDRO)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level       lambda_J / dh\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_Jeans[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

#     ifdef MHD
      if ( OPT__FLAG_CURRENT )
      {
         fprintf( Note, "Flag Criterion (Current Density in MHD)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level             Current\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_Current[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }
#     endif

#     ifdef SRHD
      if ( OPT__FLAG_LRTZ_GRADIENT )
      {
         fprintf( Note, "Flag Criterion (Lorentz Factor Gradient in SRHD)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level   Lorentz Factor Gradient\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%26.7e\n", lv, FlagTable_LrtzGradient[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n");
      }
#     endif

#     ifdef SUPPORT_GRACKLE
      if ( OPT__FLAG_COOLING_LEN )
      {
         fprintf( Note, "Flag Criterion (Cooling Length over Cell Size in HYDRO+GRACKLE)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level         l_cool / dh\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_CoolingLen[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n");
      }
#     endif

#     ifdef COSMIC_RAY
      if ( OPT__FLAG_CRAY )
      {
         fprintf( Note, "Flag Criterion (Cosmic Ray Energy)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level             Cosmic Ray Energy\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_CRay[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n");
      }
#     endif
#     endif // #if ( MODEL == HYDRO )

#     if ( MODEL == ELBDM )
      if ( OPT__FLAG_ENGY_DENSITY )
      {
         fprintf( Note, "Flag Criterion (Energy Density in ELBDM)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level     Angle_over_2*PI              Soften\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)
            fprintf( Note, "%7d%20.7e%20.7e\n", lv, FlagTable_EngyDensity[lv][0], FlagTable_EngyDensity[lv][1] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_SPECTRAL )
      {
         fprintf( Note, "Flag Criterion (Spectral with N = %d coefficients)\n", OPT__FLAG_SPECTRAL_N );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level     Refinement     Derefinement\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)
            fprintf( Note, "%7d    %10.3e  %10.3e\n", lv, FlagTable_Spectral[lv][0], FlagTable_Spectral[lv][1] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

#     if ( ELBDM_SCHEME == ELBDM_HYBRID )
      if ( OPT__FLAG_INTERFERENCE )
      {
         fprintf( Note, "Flag Criterion (Interference Threshold)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level     QP          Density      LapPhase     OnlyAtMaximum\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)
            fprintf( Note, "%7d   %10.2e  %10.2e   %10.2e     %d\n", lv, FlagTable_Interference[lv][0],
                     FlagTable_Interference[lv][1], FlagTable_Interference[lv][2], (int)(FlagTable_Interference[lv][3]>0.5) );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }
#     endif
#     endif // #if ( MODEL == ELBDM )

#     if   ( MODEL == HYDRO )
#     ifndef COSMIC_RAY
      const bool OPT__FLAG_LOHNER_CRAY = false;
#     endif
      if ( OPT__FLAG_LOHNER_DENS || OPT__FLAG_LOHNER_ENGY || OPT__FLAG_LOHNER_PRES || OPT__FLAG_LOHNER_TEMP ||
           OPT__FLAG_LOHNER_ENTR || OPT__FLAG_LOHNER_CRAY )
#     elif ( MODEL == ELBDM )
      if ( OPT__FLAG_LOHNER_DENS )
#     endif
      {
         fprintf( Note, "Flag Criterion (Lohner Error Estimator)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level    Threshold_Refine  Threshold_Derefine              Filter              Soften      MinimumDensity\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)
            fprintf( Note, "%7d%20.7e%20.7e%20.7e%20.7e%20.7e\n", lv, FlagTable_Lohner[lv][0], FlagTable_Lohner[lv][1],
                     FlagTable_Lohner[lv][2], FlagTable_Lohner[lv][3], FlagTable_Lohner[lv][4] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_USER )
      {
         fprintf( Note, "Flag Criterion (User-defined)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level           Threshold\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)
         {
            fprintf( Note, "%7d",    lv );
            for (int t=0; t<OPT__FLAG_USER_NUM; t++)   fprintf( Note, "%20.7e", FlagTable_User[lv][t] );
            fprintf( Note, "\n" );
         }
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

#     ifdef PARTICLE
      if ( OPT__FLAG_NPAR_PATCH )
      {
         fprintf( Note, "Flag Criterion (# of Particles per Patch)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level      # of Particles\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20d\n", lv, FlagTable_NParPatch[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_NPAR_CELL )
      {
         fprintf( Note, "Flag Criterion (# of Particles per Cell)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level      # of Particles\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20d\n", lv, FlagTable_NParCell[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }

      if ( OPT__FLAG_PAR_MASS_CELL )
      {
         fprintf( Note, "Flag Criterion (Particle Mass per Cell)\n" );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "  Level       Particle Mass\n" );
         for (int lv=0; lv<MAX_LEVEL; lv++)  fprintf( Note, "%7d%20.7e\n", lv, FlagTable_ParMassCell[lv] );
         fprintf( Note, "***********************************************************************************\n" );
         fprintf( Note, "\n\n" );
      }
#     endif // #ifdef PARTICLE


//    record the grid size in different refinement level
      fprintf( Note, "Cell Size and Scale (scale = number of cells at the finest level)\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "%7s%*c%26s%*c%16s\n", "Level", 10, ' ', "Cell Size", 10, ' ', "Cell Scale" );
      for (int lv=0; lv<NLEVEL; lv++)
      fprintf( Note, "%7d%*c%26.20lf%*c%16d\n", lv, 10, ' ', amr->dh[lv], 10, ' ', amr->scale[lv] );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the compilation time of the file Aux_TakeNote.cpp
      fprintf( Note, "Compilation Time\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "%s %s\n", __DATE__, __TIME__ );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the current time when running GAMER
      time_t t = time( NULL );
      fprintf( Note, "Current Time\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "%s", ctime( &t ) );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


//    record the git information
      fprintf( Note, "Git information\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "Branch : %s\n", EXPAND_AND_QUOTE(GIT_BRANCH) );
      fprintf( Note, "Commit : %s\n", EXPAND_AND_QUOTE(GIT_COMMIT) );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );


      fclose( Note );
   } // if ( MPI_Rank == 0 )


// record the hostname and PID of each MPI process (the function "CUAPI_DiagnoseDevice" will also record them)
#  ifndef GPU
   const int PID = getpid();
   char Host[1024];
   gethostname( Host, 1024 );

   if ( MPI_Rank == 0 )
   {
       Note = fopen( FileName, "a" );
       fprintf( Note, "Device Diagnosis\n" );
       fprintf( Note, "***********************************************************************************\n" );
       fclose( Note );
   }

   for (int YourTurn=0; YourTurn<MPI_NRank; YourTurn++)
   {
      if ( MPI_Rank == YourTurn )
      {
         Note = fopen( FileName, "a" );
         if ( MPI_Rank != 0 )    fprintf( Note, "\n" );
         fprintf( Note, "MPI_Rank = %3d, hostname = %10s, PID = %5d\n", MPI_Rank, Host, PID );
         fprintf( Note, "CPU Info :\n" );
         fflush( Note );

         Aux_GetCPUInfo( FileName );

         fclose( Note );
      }

      MPI_Barrier( MPI_COMM_WORLD );
   }

   if ( MPI_Rank == 0 )
   {
      Note = fopen( FileName, "a" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
      fclose( Note );
   }
#  endif // #ifndef GPU


// record the OpenMP status
#  ifdef OPENMP
   int omp_nthread, omp_chunk_size, omp_nested;
   omp_sched_t omp_schedule;

   omp_nested = omp_get_max_active_levels();
   omp_get_schedule( &omp_schedule, &omp_chunk_size );

#  pragma omp parallel
#  pragma omp master
   { omp_nthread = omp_get_num_threads(); }

   if ( MPI_Rank == 0 )
   {
      Note = fopen( FileName, "a" );
      fprintf( Note, "OpenMP Diagnosis\n" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "Schedule                        %s\n",      ( omp_schedule == omp_sched_static  ) ? "STATIC"  :
                                                                  ( omp_schedule == omp_sched_dynamic ) ? "DYNAMIC" :
                                                                  ( omp_schedule == omp_sched_guided  ) ? "GUIDED"  :
                                                                  ( omp_schedule == omp_sched_auto    ) ? "AUTO"    : "UNKNOWN" );
      fprintf( Note, "Chunk size                     % d\n",      omp_chunk_size );
      fprintf( Note, "Max number of nested levels    % d\n",      omp_nested );
      fprintf( Note, "\n" );
      fprintf( Note, "CPU core IDs of all OpenMP threads (tid == thread ID):\n" );
      fprintf( Note, "------------------------------------------------------------------------\n" );
      fprintf( Note, "%5s  %10s  %7s", "Rank", "Host", "NThread" );
      for (int t=0; t<omp_nthread; t++)
      fprintf( Note, "  tid-%02d", t );
      fprintf( Note, "\n" );
      fclose( Note );
   }

// record the CPU core id of each OpenMP thread
   int *omp_core_id = new int [omp_nthread];

#  pragma omp parallel
   { omp_core_id[ omp_get_thread_num() ] = get_cpuid(); }

   for (int YourTurn=0; YourTurn<MPI_NRank; YourTurn++)
   {
      if ( MPI_Rank == YourTurn )
      {
         char MPI_Host[1024];
         gethostname( MPI_Host, 1024 );

         Note = fopen( FileName, "a" );
         fprintf( Note, "%5d  %10s  %7d", MPI_Rank, MPI_Host, omp_nthread );
         for (int t=0; t<omp_nthread; t++)   fprintf( Note, "  %6d", omp_core_id[t] );
         fprintf( Note, "\n" );
         fflush( Note );
         fclose( Note );
      }

      MPI_Barrier( MPI_COMM_WORLD );
   }

   delete [] omp_core_id;

   if ( MPI_Rank == 0 )
   {
      Note = fopen( FileName, "a" );
      fprintf( Note, "***********************************************************************************\n" );
      fprintf( Note, "\n\n" );
      fclose( Note );
   }
#  endif // #ifdef OPENMP


   if ( MPI_Rank == 0 )    Aux_Message( stdout, "Aux_TakeNote ... done\n" );

} // FUNCTION : Aux_TakeNote



//-------------------------------------------------------------------------------------------------------
// Function    :  get_cpuid
// Description :  Get the CPU ID
//
// Note        :  Works only on Linux systems; macOS is ignored
//-------------------------------------------------------------------------------------------------------
int get_cpuid()
{

   int CPU;

#  ifdef __APPLE__
// macOS does not have an implementation of sched_getcpu that works cross-arch
   CPU = -1;
#  else
   CPU = sched_getcpu();
#  endif

   return CPU;

} // FUNCTION : get_cpuid
