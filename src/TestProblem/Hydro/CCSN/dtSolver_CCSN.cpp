#include "GAMER.h"
#include "NuclearEoS.h"

#if ( MODEL == HYDRO )


extern double CCSN_PeakDens_CGS;
extern double CCSN_Dt_CC_Thres_Dens;
extern double CCSN_Dt_CC_TimeStep_Code;
extern double CCSN_Dt_PB_Fac;
extern int    CCSN_Dt_PB_YeMode;




//-------------------------------------------------------------------------------------------------------
// Function    :  Mis_GetTimeStep_CoreCollapse
// Description :  Set the time-step to CCSN_Dt_CC_TimeStep during the core collapse once the central
//                density exceeds CCSN_Dt_CC_Thres_Dens to get a more accurate bounce time
//
// Note        :  1. This function should be applied to both physical and comoving coordinates and always
//                   return the evolution time-step (dt) actually used in various solvers
//                   --> Physical coordinates : dt = physical time interval
//                       Comoving coordinates : dt = delta(scale_factor) / ( Hubble_parameter*scale_factor^3 )
//                   --> We convert dt back to the physical time interval, which equals "delta(scale_factor)"
//                       in the comoving coordinates, in Mis_GetTimeStep()
//                2. Invoked by Mis_GetTimeStep() using the function pointer "Mis_GetTimeStep_User_Ptr",
//                   which must be set by a test problem initializer
//                3. Enabled by the runtime option "OPT__DT_USER"
//
// Parameter   :  lv       : Target refinement level
//                dTime_dt : dTime/dt (== 1.0 if COMOVING is off)
//
// Return      :  dt
//-------------------------------------------------------------------------------------------------------
double Mis_GetTimeStep_CoreCollapse( const int lv, const double dTime_dt )
{

   const double CentralDens = CCSN_PeakDens_CGS;
         double dt          = HUGE_NUMBER;

   if ( CentralDens > CCSN_Dt_CC_Thres_Dens )   dt = CCSN_Dt_CC_TimeStep_Code;

   return dt;

} // FUNCTION : Mis_GetTimeStep_CoreCollapse



//-------------------------------------------------------------------------------------------------------
// Function    :  Mis_GetTimeStep_PostBounce
// Description :  Estimate the evolution time-step constrained by the lightbulb/leakage source term
//
// Note        :  1. This function should be applied to both physical and comoving coordinates and always
//                   return the evolution time-step (dt) actually used in various solvers
//                   --> Physical coordinates : dt = physical time interval
//                       Comoving coordinates : dt = delta(scale_factor) / ( Hubble_parameter*scale_factor^3 )
//                   --> We convert dt back to the physical time interval, which equals "delta(scale_factor)"
//                       in the comoving coordinates, in Mis_GetTimeStep()
//                2. Invoked by Mis_GetTimeStep() using the function pointer "Mis_GetTimeStep_User_Ptr",
//                   which must be set by a test problem initializer
//                3. Enabled by the runtime option "OPT__DT_USER"
//
// Parameter   :  lv       : Target refinement level
//                dTime_dt : dTime/dt (== 1.0 if COMOVING is off)
//
// Return      :  dt
//-------------------------------------------------------------------------------------------------------
double Mis_GetTimeStep_PostBounce( const int lv, const double dTime_dt )
{

// allocate memory for per-thread arrays
#  ifdef OPENMP
   const int NT = OMP_NTHREAD;
#  else
   const int NT = 1;
#  endif

   double  dt_NuHeat        = HUGE_NUMBER;
   double  dtInv_NuHeat     = -__DBL_MAX__;
   double *OMP_dtInv_NuHeat = new double [NT];


#  if ( defined DYEDT_NU  &&  NEUTRINO_SCHEME == LEAKAGE )
   const real YeMin = Src_Leakage_AuxArray_Flt[8];
   const real YeMax = Src_Leakage_AuxArray_Flt[9];
#  endif


#  pragma omp parallel
   {
#     ifdef OPENMP
      const int TID = omp_get_thread_num();
#     else
      const int TID = 0;
#     endif

//    initialize arrays
      OMP_dtInv_NuHeat[TID] = -__DBL_MAX__;

      const double dh = amr->dh[lv];

#     pragma omp for schedule( runtime )
      for (int PID=0; PID<amr->NPatchComma[lv][1]; PID++)
      {

         if ( amr->patch[0][lv][PID]->son != -1 )   continue;

         for (int k=0; k<PS1; k++)  {
         for (int j=0; j<PS1; j++)  {
         for (int i=0; i<PS1; i++)  {

            const real Dens = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[DENS][k][j][i];
            const real Momx = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[MOMX][k][j][i];
            const real Momy = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[MOMY][k][j][i];
            const real Momz = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[MOMZ][k][j][i];
            const real Engy = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[ENGY][k][j][i];
#           if ( defined YE  &&  NEUTRINO_SCHEME == LEAKAGE )
            const real Ye   = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[YE  ][k][j][i] / Dens;
#           else
            const real Ye   = NULL_REAL;
#           endif

#           ifdef MHD
                  real  B[NCOMP_MAG];

            MHD_GetCellCenteredBFieldInPatch( B, lv, PID, i, j, k, amr->MagSg[lv] );

            const real  Emag = (real)0.5*(  SQR( B[MAGX] ) + SQR( B[MAGY] ) + SQR( B[MAGZ] )  );
#           else
                  real *B    = NULL;
            const real  Emag = NULL_REAL;
#           endif // ifdef MHD ... else ...

            const real Eint_Code  = Hydro_Con2Eint( Dens, Momx, Momy, Momz, Engy, false, MIN_EINT, PassiveFloorMask, Emag,
                                                    EoS_GuessHTilde_CPUPtr, EoS_HTilde2Temp_CPUPtr,
                                                    EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table );

#           ifdef DEDT_NU
            const real dEint_Code = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[DEDT_NU][k][j][i];
#           else
            const real dEint_Code = NULL_REAL;
#           endif // ifdef DEDT_NU ... else ...

#           ifdef DYEDT_NU
            const real dYedt = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[DYEDT_NU][k][j][i];
                  real dYe;

            switch ( CCSN_Dt_PB_YeMode )
            {
               case 1 : dYe  = ( dYedt > 0.0 ) ? ( YeMax - Ye ) : ( YeMin - Ye );   break;
               case 2 : dYe  = Ye;                                                  break;
               case 3 : dYe  = __FLT_MAX__;                                         break;
               default: Aux_Error( ERROR_INFO, "unsupported CCSN_Dt_PB_YeMode (%d) !!\n", CCSN_Dt_PB_YeMode );
            }
#           else
            const real dYedt = NULL_REAL;
                  real dYe   = NULL_REAL;
#           endif // ifdef DYEDT_NU ... else ...


            double dtInv_NuHeat_ThisCell = FABS( dEint_Code / Eint_Code );

#           if ( NEUTRINO_SCHEME == LEAKAGE )
            dtInv_NuHeat_ThisCell = FMAX(  dtInv_NuHeat_ThisCell, FABS( dYedt / dYe )  );
#           endif

//          compare the inverse of ratio to avoid zero division, and store the maximum value
            OMP_dtInv_NuHeat[TID] = FMAX( OMP_dtInv_NuHeat[TID], dtInv_NuHeat_ThisCell );

         }}} // i,j,k
      } // for (int PID=0; PID<amr->NPatchComma[lv][1]; PID++)
   } // OpenMP parallel region


// find the maximum over all OpenMP threads
   for (int TID=0; TID<NT; TID++)   dtInv_NuHeat = FMAX( dtInv_NuHeat, OMP_dtInv_NuHeat[TID] );

// free per-thread arrays
   delete [] OMP_dtInv_NuHeat;


// find the maximum over all MPI processes
#  ifndef SERIAL
   MPI_Allreduce( MPI_IN_PLACE, &dtInv_NuHeat, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD );
#  endif


   if ( dtInv_NuHeat > 0.0 )   dt_NuHeat = CCSN_Dt_PB_Fac / dtInv_NuHeat;

   return dt_NuHeat;

} // FUNCTION : Mis_GetTimeStep_PostBounce



#endif // #if ( MODEL == HYDRO )
