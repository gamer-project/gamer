#ifndef __SRC_TERMS_H__
#define __SRC_TERMS_H__



#include "EoS.h"

// forward declaration of SrcTerms_t since it is required by SrcFunc_t
// --> its content will be specified later
struct SrcTerms_t;

// typedef of the source-term function
typedef void (*SrcFunc_t)( real fluid[], const real B[],
                           const SrcTerms_t *SrcTerms, const real dt, const real dh,
                           const double x, const double y, const double z,
                           const double TimeNew, const double TimeOld,
                           const real MinDens, const real MinPres, const real MinEint, const long PassiveFloor,
                           const EoS_t *EoS, const double AuxArray_Flt[], const int AuxArray_Int[] );




//-------------------------------------------------------------------------------------------------------
// Structure   :  SrcTerms_t
// Description :  Data structure storing the source-term variables to be passed to the CPU/GPU solvers
//
// Data Member :  Any                       : True if at least one of the source terms is activated
//                Deleptonization           : SRC_DELEPTONIZATION
//                Lightbulb                 : SRC_LIGHTBULB
//                Leakage                   : SRC_LEAKAGE
//                ExactCooling              : SRC_EXACTCOOLING
//                User                      : SRC_USER
//                BoxCenter                 : Simulation box center
//                Unit_*                    : Code units
//                *_FuncPtr                 : Major source-term functions
//                *_CPUPtr/*_GPUPtr         : CPU/GPU function pointers to the major source-term function
//                *_AuxArrayDevPtr_*        : Auxiliary array pointers
//                                            --> For GPU, these pointers store the addresses of constant memory arrays,
//                                                which should NOT be used by host
//                Dlep_Enu                  : Deleptonization parameter E_nu in MeV
//                Dlep_Rho1                 : Deleptonization parameter rho_1 in g/cm^3
//                Dlep_Rho2                 : Deleptonization parameter rho_2 in g/cm^3
//                Dlep_Ye1                  : Deleptonization parameter Ye_1
//                Dlep_Ye2                  : Deleptonization parameter Ye_2
//                Dlep_Yec                  : Deleptonization parameter Ye_c
//                Lightbulb_Lnue            : Electron neutrino luminosity in erg/s
//                Lightbulb_Tnue            : Electron neutrino temperature in MeV
//                Leakage_NRadius           : Number of bin in the radial    direction
//                Leakage_NTheta            : Number of ray in the polar     direction
//                Leakage_NPhi              : Number of ray in the azimuthal direction
//                Leakage_BinSize_Radius    : Bin size of linear bins in radius
//                Leakage_RadiusMax         : Maximum radius
//                Leakage_RadiusMin_Log     : Minimum radius of logarithmic bins
//                Leakage_NuHeat            : Include a parameterized neutrino heating scheme
//                Leakage_NuHeat_Fac        : Rescaling factor for the parameterized neutrino heating rate
//                Leakage_Opt_Temp          : Temperature computation scheme
//                EC_dtCoef                 : Safety factor of the cooling time-step
//                EC_TCoolInit              : Flag for checking whether the fluid[TCOOL] field has been initialized
//
// Method      :  None --> It seems that CUDA does not support functions in a struct
//-------------------------------------------------------------------------------------------------------
struct SrcTerms_t
{

   bool   Any;
#  if ( MODEL == HYDRO )
   bool   Deleptonization;
   bool   Lightbulb;
   bool   Leakage;
#  endif
   bool   ExactCooling;
   bool   User;

   double BoxCenter[3];

   real   Unit_L;
   real   Unit_M;
   real   Unit_T;
   real   Unit_V;
   real   Unit_D;
   real   Unit_E;
   real   Unit_P;
#  ifdef MHD
   real   Unit_B;
#  endif

#  if ( MODEL == HYDRO )
// deleptonization
   SrcFunc_t Dlep_FuncPtr;
   SrcFunc_t Dlep_CPUPtr;
#  ifdef GPU
   SrcFunc_t Dlep_GPUPtr;
#  endif
   double   *Dlep_AuxArrayDevPtr_Flt;
   int      *Dlep_AuxArrayDevPtr_Int;
   double    Dlep_Enu;
   double    Dlep_Rho1;
   double    Dlep_Rho2;
   double    Dlep_Ye1;
   double    Dlep_Ye2;
   double    Dlep_Yec;

// lightbulb
   SrcFunc_t Lightbulb_FuncPtr;
   SrcFunc_t Lightbulb_CPUPtr;
#  ifdef GPU
   SrcFunc_t Lightbulb_GPUPtr;
#  endif
   double   *Lightbulb_AuxArrayDevPtr_Flt;
   int      *Lightbulb_AuxArrayDevPtr_Int;
   double    Lightbulb_Lnue;
   double    Lightbulb_Tnue;

// leakage
   SrcFunc_t Leakage_FuncPtr;
   SrcFunc_t Leakage_CPUPtr;
#  ifdef GPU
   SrcFunc_t Leakage_GPUPtr;
#  endif
   double   *Leakage_AuxArrayDevPtr_Flt;
   int      *Leakage_AuxArrayDevPtr_Int;
   int       Leakage_NRadius;
   int       Leakage_NTheta;
   int       Leakage_NPhi;
   double    Leakage_BinSize_Radius;
   double    Leakage_RadiusMax;
   double    Leakage_RadiusMin_Log;
   bool      Leakage_NuHeat;
   double    Leakage_NuHeat_Fac;
   int       Leakage_Opt_Temp;
   real     *Leakage_Radius_DevPtr;
   real     *Leakage_tau_DevPtr;
   real     *Leakage_chi_DevPtr;
   real     *Leakage_HeatFlux_DevPtr;
   real     *Leakage_HeatERms_DevPtr;
   real     *Leakage_HeatEAve_DevPtr;
#  endif // if ( MODEL == HYDRO )

// exact cooling
#  ifdef EXACT_COOLING
   SrcFunc_t EC_FuncPtr;
   SrcFunc_t EC_CPUPtr;
#  ifdef GPU
   SrcFunc_t EC_GPUPtr;
#  endif
   double   *EC_AuxArrayDevPtr_Flt;
   int      *EC_AuxArrayDevPtr_Int;
   int       EC_TEF_N;
   double   *EC_TEF_lambda_DevPtr;
   double   *EC_TEF_alpha_DevPtr;
   double   *EC_TEFc_DevPtr;
   double    EC_dtCoef;
   bool      EC_TCoolInit[NLEVEL];
#  endif

// user-specified source term
   SrcFunc_t User_FuncPtr;
   SrcFunc_t User_CPUPtr;
#  ifdef GPU
   SrcFunc_t User_GPUPtr;
#  endif
   double   *User_AuxArrayDevPtr_Flt;
   int      *User_AuxArrayDevPtr_Int;

}; // struct SrcTerms_t



#endif // #ifndef __SRC_TERMS_H__
