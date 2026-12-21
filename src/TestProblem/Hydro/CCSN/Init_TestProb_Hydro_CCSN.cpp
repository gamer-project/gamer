#include "GAMER.h"


#ifdef SUPPORT_HDF5
static herr_t LoadField( const char *FieldName, void *FieldPtr,
                         const hid_t H5_SetID_Target, const hid_t H5_TypeID_Target );
#endif



// problem-specific global variables
// =======================================================================================
typedef int CCSN_t;
const CCSN_t
   Migration_Test = 0
  ,CCSN           = 1
  ;

typedef int CCSN_Mag_t;
const CCSN_Mag_t
   Liu2008   = 0
  ,Suwa2007  = 1
  ,Varma2021 = 2
  ;

static CCSN_t     CCSN_Prob;                       // target CCSN problem
static char       CCSN_Name[100];                  // name of the target CCSN problem
static char       CCSN_Prof_File[MAX_STRING];      // filename of input profile
static double    *CCSN_Prof = NULL;                // radial profile of initial condition
static int        CCSN_Prof_NBin;                  // number of radial bins in the input profile
static int        CCSN_NCol;                       // number of columns read from the input profile
static int        CCSN_TargetCols[7];              // index of columns read from the input profile
static int        CCSN_ColIdx_R;                   // column index of radius            in the input profile
static int        CCSN_ColIdx_Dens;                // column index of density           in the input profile
static int        CCSN_ColIdx_Pres;                // column index of pressure          in the input profile
static int        CCSN_ColIdx_Velr;                // column index of radial velocity   in the input profile
static int        CCSN_ColIdx_Ye;                  // column index of Ye                in the input profile
static int        CCSN_ColIdx_Temp;                // column index of temperature       in the input profile
static int        CCSN_ColIdx_Omega;               // column index of angular frequency in the input profile

static int        CCSN_Opt_InitEint;               // Mode of obtaining internal energy in SetGridIC()
                                                   // ( 1=Temp Mode: Eint(dens, temp, [Ye])
                                                   //   2=Pres Mode: Eint(dens, pres, [Ye]) )
       bool       CCSN_Is_PostBounce;              // boolean that indicates whether core bounce has occurred
                                                   // (determined from CCSN_BounceTime and automatically updated in restart runs)
       double     CCSN_BounceTime = -1.0;          // bounce time in code units

#ifdef MHD
static CCSN_Mag_t CCSN_Mag;                        // target magnetic field profile
static double     CCSN_Mag_B0;                     // magnetic field strength
static double     CCSN_Mag_np;                     // dependence of magnetic field on density
static double     CCSN_Mag_R0;                     // characteristic radius of magnetic field
#endif

static int        CCSN_Rot;                        // mode for rotational profile (0:off, 1:analytical, 2:table)
                                                   // --> analytical formula: Omega(r) = Omega_0 * [ R_0^2 / (r^2 + R_0^2) ],
                                                   //     where r is the spherical radius
static double     CCSN_Rot_R0;                     // characteristic radius R_0 in the analytical formula, in cm
static double     CCSN_Rot_Omega0;                 // central angular frequency Omega_0 in the analytical formula, in rad/s
static double     CCSN_Rot_Fac;                    // multiplication factor for the tabular rotational profile

       bool       CCSN_Ref_CC_Flag1;               // flag for enabling maximum refinement level limit 1 in the collapse phase
       bool       CCSN_Ref_CC_Flag2;               // flag for enabling maximum refinement level limit 2 in the collapse phase
       int        CCSN_Ref_CC_MaxLv1;              // maximum refinement level when central density is below CCSN_Ref_CC_Dens1
       int        CCSN_Ref_CC_MaxLv2;              // maximum refinement level when central density is below CCSN_Ref_CC_Dens2
       double     CCSN_Ref_CC_Dens1;               // central density threshold for refinement level limit 1, in g/cm3
       double     CCSN_Ref_CC_Dens2;               // central density threshold for refinement level limit 2, in g/cm3
       double     CCSN_Ref_MaxLv_Rad;              // radius within which maximum refinement is enforced, in cm
       int        CCSN_Ref_MaxLv_Rad_OutLv;        // maximum refinement level allowed outside the specified radius CCSN_Ref_MaxLv_Rad
       double     CCSN_Ref_BaseRad;                // characteristic radius for limiting maximum refinement level, in cm
       double     CCSN_Ref_AngRes_Min;             // minimum angular resolution, in degrees
       double     CCSN_Ref_AngRes_Max;             // maximum angular resolution, in degrees
       double     CCSN_Ref_Shock_AngResMax;        // maximum angular resolution for the shock-radius-based criterion, in degrees
       double     CCSN_Ref_Shock_Rsh;              // average shock radius threshold for activating the shock-radius-based criterion, in cm
       double     CCSN_Ref_Shock_Rad;              // minimum radius for applying the shock-radius-based criterion, in cm

       double     CCSN_Dt_CC_Thres_Dens;           // central density threshold for reducing the time-step in the collapse phase, in g/cm3
       double     CCSN_Dt_CC_TimeStep;             // reduced time-step when the central density exceeds CCSN_Dt_CC_Thres_Dens, in s
       double     CCSN_Dt_PB_Fac;                  // factor that scales the time-step constrained by the neutrino scheme
       int        CCSN_Dt_PB_YeMode;               // Ye-based time-step criterion for the neutrino scheme (1=Ye-Ye_min/Ye_max, 2=Ye, 3=none)
       int        CCSN_Dt_PB_YeMode_Fallback;      // fallback Ye-based time-step criterion for the neutrino scheme when dt below the threshold
                                                   // (1=Ye-Ye_min/Ye_max, 2=Ye, 3=none)
       double     CCSN_Dt_PB_YeMode_DtThres;       // time-step threshold for switching to the fallback Ye-based criterion, in code units


static bool       CCSN_Output_GW;                  // output GW signals (0=off, 1=on)
static double     CCSN_Output_GW_Dt;               // output GW signals every CCSN_Output_GW_Dt time interval
       double     CCSN_Output_PB_Dt;               // output data every CCSN_Output_PB_Dt time interval during the postbounce phase

       double     CCSN_Shock_ThresFac_Pres;        // pressure threshold factor for detecting postbounce shock
       double     CCSN_Shock_ThresFac_Vel;         // velocity threshold factor for detecting postbounce shock
       int        CCSN_Shock_Weight;               // weighting of each cell when calculating the average shock radius (1:volume, 2:1/volume)


       double     CCSN_Dt_CC_TimeStep_Code;
       double     CCSN_Ref_MaxLv_Rad_Code;
       double     CCSN_Ref_BaseRad_Code;
       double     CCSN_Ref_Shock_Rsh_Code;
       double     CCSN_Ref_Shock_Rad_Code;
       double     CCSN_Ref_AngRes_Max_Code;
       double     CCSN_Ref_AngRes_Min_Code;
       double     CCSN_Ref_Shock_AngResMax_Code;
// =======================================================================================


// problem-specific function prototypes
void   Record_CCSN_BounceTime();
void   Record_CCSN_Properties();
void   Record_CCSN_GWSignal();
void   Detect_CoreBounce();
void   Compute_ShockRadius();
double Mis_GetTimeStep_CoreCollapse( const int lv, const double dTime_dt );
double Mis_GetTimeStep_PostBounce( const int lv, const double dTime_dt );
bool   Flag_Region_CCSN( const int i, const int j, const int k, const int lv, const int PID );
bool   Flag_CoreCollapse( const int i, const int j, const int k, const int lv, const int PID, const double *Threshold );
bool   Flag_PostBounce( const int i, const int j, const int k, const int lv, const int PID, const double *Threshold );




//-------------------------------------------------------------------------------------------------------
// Function    :  Validate
// Description :  Validate the compilation flags and runtime parameters for this test problem
//
// Note        :  None
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Validate()
{

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Validating test problem %d ...\n", TESTPROB_ID );


#  if ( MODEL != HYDRO )
   Aux_Error( ERROR_INFO, "MODEL != HYDRO !!\n" );
#  endif

#  ifndef GRAVITY
   Aux_Error( ERROR_INFO, "GRAVITY must be enabled !!\n" );
#  endif

   if ( !OPT__UNIT )
      Aux_Error( ERROR_INFO, "OPT__UNIT must be enabled !!\n" );

   if ( !OPT__RECORD_USER )
      Aux_Error( ERROR_INFO, "OPT__RECORD_USER must be enabled !!\n" );

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Validating test problem %d ... done\n", TESTPROB_ID );

} // FUNCTION : Validate



#if ( MODEL == HYDRO )
//-------------------------------------------------------------------------------------------------------
// Function    :  LoadInputTestProb
// Description :  Read problem-specific runtime parameters from Input__TestProb and store them in HDF5 snapshots (Data_*)
//
// Note        :  1. Invoked by SetParameter() to read parameters
//                2. Invoked by Output_DumpData_Total_HDF5() using the function pointer Output_HDF5_InputTest_Ptr to store parameters
//                3. If there is no problem-specific runtime parameter to load, add at least one parameter
//                   to prevent an empty structure in HDF5_Output_t
//                   --> Example:
//                       LOAD_PARA( load_mode, "TestProb_ID", &TESTPROB_ID, TESTPROB_ID, TESTPROB_ID, TESTPROB_ID );
//
// Parameter   :  load_mode      : Mode for loading parameters
//                                 --> LOAD_READPARA    : Read parameters from Input__TestProb
//                                     LOAD_HDF5_OUTPUT : Store parameters in HDF5 snapshots
//                ReadPara       : Data structure for reading parameters (used with LOAD_READPARA)
//                HDF5_InputTest : Data structure for storing parameters in HDF5 snapshots (used with LOAD_HDF5_OUTPUT)
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void LoadInputTestProb( const LoadParaMode_t load_mode, ReadPara_t *ReadPara, HDF5_Output_t *HDF5_InputTest )
{

#  ifndef SUPPORT_HDF5
   if ( load_mode == LOAD_HDF5_OUTPUT )   Aux_Error( ERROR_INFO, "please turn on SUPPORT_HDF5 in the Makefile for load_mode == LOAD_HDF5_OUTPUT !!\n" );
#  endif

   if ( load_mode == LOAD_READPARA     &&  ReadPara       == NULL )   Aux_Error( ERROR_INFO, "load_mode == LOAD_READPARA and ReadPara == NULL !!\n" );
   if ( load_mode == LOAD_HDF5_OUTPUT  &&  HDF5_InputTest == NULL )   Aux_Error( ERROR_INFO, "load_mode == LOAD_HDF5_OUTPUT and HDF5_InputTest == NULL !!\n" );

// add parameters in the following format:
// --> note that VARIABLE, DEFAULT, MIN, and MAX must have the same data type
// --> some handy constants (e.g., NoMin_int, Eps_float, ...) are defined in "include/ReadPara.h"
// --> LOAD_PARA() is defined in "include/TestProb.h"
// ******************************************************************************************************************************
// LOAD_PARA( load_mode, "KEY_IN_THE_FILE",            &VARIABLE,                    DEFAULT,      MIN,              MAX               );
// ******************************************************************************************************************************
   LOAD_PARA( load_mode, "CCSN_Prob",                  &CCSN_Prob,                  -1,            Migration_Test,   CCSN              );
   LOAD_PARA( load_mode, "CCSN_Prof_File",              CCSN_Prof_File,              Useless_str,  Useless_str,      Useless_str       );
   LOAD_PARA( load_mode, "CCSN_Is_PostBounce",         &CCSN_Is_PostBounce,          false,        Useless_bool,     Useless_bool      );
   LOAD_PARA( load_mode, "CCSN_Opt_InitEint",          &CCSN_Opt_InitEint,           1,            1,                2                 );
#  ifdef MHD
   LOAD_PARA( load_mode, "CCSN_Mag",                   &CCSN_Mag,                    1,            0,                2                 );
   LOAD_PARA( load_mode, "CCSN_Mag_B0",                &CCSN_Mag_B0,                 1.0e10,       0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Mag_np",                &CCSN_Mag_np,                 0.0,          NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Mag_R0",                &CCSN_Mag_R0,                 1.0e8,        Eps_double,       NoMax_double      );
#  endif
   LOAD_PARA( load_mode, "CCSN_Rot",                   &CCSN_Rot,                    0,            0,                2                 );
   LOAD_PARA( load_mode, "CCSN_Rot_R0",                &CCSN_Rot_R0,                 2.0e8,        Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Rot_Omega0",            &CCSN_Rot_Omega0,             0.5,          0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Rot_Fac",               &CCSN_Rot_Fac,               -1.0,          NoMin_double,     NoMax_double      );

   LOAD_PARA( load_mode, "CCSN_Ref_CC_Flag1",          &CCSN_Ref_CC_Flag1,           false,        Useless_bool,     Useless_bool      );
   LOAD_PARA( load_mode, "CCSN_Ref_CC_Flag2",          &CCSN_Ref_CC_Flag2,           false,        Useless_bool,     Useless_bool      );
   LOAD_PARA( load_mode, "CCSN_Ref_CC_MaxLv1",         &CCSN_Ref_CC_MaxLv1,         -1,            NoMin_int,        NoMax_int         );
   LOAD_PARA( load_mode, "CCSN_Ref_CC_MaxLv2",         &CCSN_Ref_CC_MaxLv2,         -1,            NoMin_int,        NoMax_int         );
   LOAD_PARA( load_mode, "CCSN_Ref_CC_Dens1",          &CCSN_Ref_CC_Dens1,           1.0e11,       0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_CC_Dens2",          &CCSN_Ref_CC_Dens2,           1.0e12,       0.0,              NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_MaxLv_Rad",         &CCSN_Ref_MaxLv_Rad,          3.0e6,        Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_MaxLv_Rad_OutLv",   &CCSN_Ref_MaxLv_Rad_OutLv,   -1,            NoMin_int,        MAX_LEVEL         );
   LOAD_PARA( load_mode, "CCSN_Ref_BaseRad",           &CCSN_Ref_BaseRad,           -1.0,          NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_AngRes_Min",        &CCSN_Ref_AngRes_Min,        -1.0,          NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_AngRes_Max",        &CCSN_Ref_AngRes_Max,        -1.0,          NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_Shock_AngResMax",   &CCSN_Ref_Shock_AngResMax,   -1.0,          NoMin_double,     NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_Shock_Rsh",         &CCSN_Ref_Shock_Rsh,          1.5e7,        Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Ref_Shock_Rad",         &CCSN_Ref_Shock_Rad,          1.5e7,        Eps_double,       NoMax_double      );

   LOAD_PARA( load_mode, "CCSN_Dt_CC_Thres_Dens",      &CCSN_Dt_CC_Thres_Dens,       1.0e13,       Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Dt_CC_TimeStep",        &CCSN_Dt_CC_TimeStep,         1.0e-5,       Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Dt_PB_Fac",             &CCSN_Dt_PB_Fac,              0.01,         Eps_double,       1.0               );
   LOAD_PARA( load_mode, "CCSN_Dt_PB_YeMode",          &CCSN_Dt_PB_YeMode,           1,            1,                3                 );
   LOAD_PARA( load_mode, "CCSN_Dt_PB_YeMode_Fallback", &CCSN_Dt_PB_YeMode_Fallback,  2,            1,                3                 );
   LOAD_PARA( load_mode, "CCSN_Dt_PB_YeMode_DtThres",  &CCSN_Dt_PB_YeMode_DtThres,  -1.0,          NoMin_double,     NoMax_double      );

   LOAD_PARA( load_mode, "CCSN_Output_GW",             &CCSN_Output_GW,              false,        Useless_bool,     Useless_bool      );
   LOAD_PARA( load_mode, "CCSN_Output_GW_Dt",          &CCSN_Output_GW_Dt,           1.0,          Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Output_PB_Dt",          &CCSN_Output_PB_Dt,          -1.0,          NoMin_double,     NoMax_double      );

   LOAD_PARA( load_mode, "CCSN_Shock_ThresFac_Pres",   &CCSN_Shock_ThresFac_Pres,    0.5,          Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Shock_ThresFac_Vel",    &CCSN_Shock_ThresFac_Vel,     0.1,          Eps_double,       NoMax_double      );
   LOAD_PARA( load_mode, "CCSN_Shock_Weight",          &CCSN_Shock_Weight,           2,            1,                2                 );

} // FUNCITON : LoadInputTestProb



#ifdef SUPPORT_HDF5
//-------------------------------------------------------------------------------------------------------
// Function    :  Output_HDF5_UserPara_CCSN
// Description :  Store user-specified parameters in an HDF5 snapshot at User/UserPara
//
// Note        :  1. This function is only called by the root MPI rank
//                2. Support int, uint, long, ulong, bool, float, double, and string datatypes
//                3. HDF5_UserPara MUST store at least one parameter
//                4. The data pointer (i.e., the second argument passed to HDF5_UserPara->Add()) MUST persist outside this function (e.g., global variables)
//                5. Linked to the function pointer Output_HDF5_UserPara_Ptr
//
// Parameter   :  HDF5_UserPara : Structure storing all parameters to be written
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Output_HDF5_UserPara_CCSN( HDF5_Output_t *HDF5_UserPara )
{

   HDF5_UserPara->Add( "CCSN_BounceTime", &CCSN_BounceTime );

} // FUNCTION : Output_HDF5_UserPara_CCSN



//-------------------------------------------------------------------------------------------------------
// Function    :  Input_HDF5_UserPara_CCSN
// Description :  Load user-specified parameters stored in an HDF5 snapshot at User/UserPara
//
// Note        :  1. Support int, uint, long, ulong, bool, float, double, and string datatypes
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Input_HDF5_UserPara_CCSN()
{

   const char   FileName[] = "RESTART";
         hid_t  H5_FileID, H5_SetID_UserPara, H5_TypeID_UserPara;
         herr_t H5_Status;

// (1) open the HDF5 file
   H5_FileID = H5Fopen( FileName, H5F_ACC_RDONLY, H5P_DEFAULT );
   if ( H5_FileID < 0 )
      Aux_Error( ERROR_INFO, "failed to open the restart HDF5 file \"%s\" !!\n", FileName );

   H5_SetID_UserPara  = H5Dopen( H5_FileID, "User/UserPara", H5P_DEFAULT );
   if ( H5_SetID_UserPara < 0 )
      Aux_Error( ERROR_INFO, "failed to open the dataset \"%s\" !!\n", "User/UserPara" );

   H5_TypeID_UserPara = H5Dget_type( H5_SetID_UserPara );
   if ( H5_TypeID_UserPara < 0 )
      Aux_Error( ERROR_INFO, "failed to open the datatype of \"%s\" !!\n", "User/UserPara" );


// (2) load all target fields in User/UserPara one-by-one (by all ranks)
   LoadField( "CCSN_BounceTime", &CCSN_BounceTime, H5_SetID_UserPara, H5_TypeID_UserPara );


// (3) close all objects
   H5_Status = H5Tclose( H5_TypeID_UserPara );
   H5_Status = H5Dclose( H5_SetID_UserPara );
   H5_Status = H5Fclose( H5_FileID );

} // FUNCTION : Input_HDF5_UserPara_CCSN
#endif



//-------------------------------------------------------------------------------------------------------
// Function    :  SetParameter
// Description :  Load and set the problem-specific runtime parameters
//
// Note        :  1. Filename is set to "Input__TestProb" by default
//                2. Major tasks in this function:
//                   (1) load the problem-specific runtime parameters
//                   (2) set the problem-specific derived parameters
//                   (3) reset other general-purpose parameters if necessary
//                   (4) make a note of the problem-specific parameters
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void SetParameter()
{

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Setting runtime parameters ...\n" );


// (1) load the problem-specific runtime parameters
// (1-1-1) read parameters from Input__TestProb
   const char FileName[] = "Input__TestProb";
   ReadPara_t *ReadPara  = new ReadPara_t;

   LoadInputTestProb( LOAD_READPARA, ReadPara, NULL );

   ReadPara->Read( FileName );

   delete ReadPara;

//###REVISE: Use Input_HDF5_UserPara_Ptr() instead once PR 535 is merged.
//           Since Init_ByRestart_HDF5() is invoked after SetParameter(),
//           Init_User_Ptr() is required to update dependent variables.
// (1-1-2) load parameters at User/UserPara from HDF5 snapshots to determine dependent variables
#  ifdef SUPPORT_HDF5
   if ( OPT__INIT == INIT_BY_RESTART )   Input_HDF5_UserPara_CCSN();
#  endif

// (1-2) set the default values
   switch ( CCSN_Prob )
   {
      case Migration_Test : CCSN_NCol = 4;
                            CCSN_TargetCols[0] =  0;  CCSN_TargetCols[1] =  1;  CCSN_TargetCols[2] =  2;  CCSN_TargetCols[3] =  3;
                            CCSN_TargetCols[4] = -1;  CCSN_TargetCols[5] = -1;  CCSN_TargetCols[6] = -1;
                            CCSN_ColIdx_R      =  0;  CCSN_ColIdx_Dens   =  2;  CCSN_ColIdx_Pres   =  3;  CCSN_ColIdx_Velr   =  1;
                            CCSN_ColIdx_Ye     = -1;  CCSN_ColIdx_Temp   = -1;  CCSN_ColIdx_Omega  = -1;
                            sprintf( CCSN_Name, "Migration Test (GREP)" );
                            break;

      case CCSN           : CCSN_NCol = 7;
                            CCSN_TargetCols[0] =  0;  CCSN_TargetCols[1] =  1;  CCSN_TargetCols[2] =  2;  CCSN_TargetCols[3] =  3;
                            CCSN_TargetCols[4] =  4;  CCSN_TargetCols[5] =  5;  CCSN_TargetCols[6] =  6;
                            CCSN_ColIdx_R      =  0;  CCSN_ColIdx_Dens   =  1;  CCSN_ColIdx_Pres   =  5;  CCSN_ColIdx_Velr   =  3;
                            CCSN_ColIdx_Ye     =  4;  CCSN_ColIdx_Temp   =  2;  CCSN_ColIdx_Omega  =  6;
                            sprintf( CCSN_Name, "CCSN" );
                            break;

      default             : Aux_Error( ERROR_INFO, "unsupported CCSN problem (%d) !!\n", CCSN_Prob );
   } // switch ( CCSN_Prob )

// (1-3) check and update the runtime parameters
// (1-3-1) determine CCSN_Is_PostBounce
//         --> Migration Test: always False
//         --> CCSN :
//            --> fresh   : set by the runtime parameter
//            --> restart : determined from CCSN_BounceTime in the HDF5 snapshot
   if ( CCSN_Prob == Migration_Test )
   {
      CCSN_Is_PostBounce = 0;
   }

   else
   {
      if ( OPT__INIT == INIT_BY_RESTART )
      {
         CCSN_Is_PostBounce = ( CCSN_BounceTime > 0.0 ) ? 1 : 0;
         PRINT_RESET_PARA( CCSN_Is_PostBounce, FORMAT_INT, "" );
      }
   }

//###REVISE: move sanity checks to Validate() and update Init_TestProb_Hydro_CCSN()
#  if ( EOS != EOS_NUCLEAR )
   if ( CCSN_Opt_InitEint == 1 )
      Aux_Error( ERROR_INFO, "Temperature mode for initializing grids only works with EOS_NUCLEAR !!\n" );
#  endif

// (1-3-2) check runtime parameters related to OPT__FLAG_REGION
   if ( OPT__FLAG_REGION )
   {
      if ( CCSN_Prob == Migration_Test )
         Aux_Error( ERROR_INFO, "OPT__FLAG_REGION is not supported for Migration_Test !!\n" );
   }

   else
   {
      if ( CCSN_Ref_AngRes_Max > 0.0 )
         Aux_Error( ERROR_INFO, "OPT__FLAG_REGION is disabled for CCSN_Ref_AngRes_Max (%14.7e) !!\n", CCSN_Ref_AngRes_Max );

      if ( CCSN_Ref_Shock_AngResMax > 0.0 )
         Aux_Error( ERROR_INFO, "OPT__FLAG_REGION is disabled for CCSN_Ref_Shock_AngResMax (%14.7e) !!\n", CCSN_Ref_Shock_AngResMax );

      if ( CCSN_Ref_BaseRad > 0.0 )
         Aux_Error( ERROR_INFO, "OPT__FLAG_REGION is disabled for CCSN_Ref_BaseRad (%14.7e) !!\n", CCSN_Ref_BaseRad );
   }

// (1-3-3) checks for the migration test
   if ( CCSN_Prob == Migration_Test )
   {
      if ( CCSN_Opt_InitEint == 1 )
         Aux_Error( ERROR_INFO, "Temperature mode for initializing grids is not supported in Migration Test yet !!\n" );

      if ( CCSN_Rot == 2 )
         Aux_Error( ERROR_INFO, "unsupported CCSN_Rot (%d) for Migration Test !!\n", CCSN_Rot );
   }

// (1-3-4) checks and setting for the CCSN problems
   if ( CCSN_Prob == CCSN )
   {
//    collapse phase
      if ( ! CCSN_Is_PostBounce )
      {
//       CCSN_Dt_CC_TimeStep should be smaller than DT__MAX * UNIT_T
         if ( CCSN_Dt_CC_TimeStep > DT__MAX * UNIT_T )
            Aux_Error( ERROR_INFO, "CCSN_Dt_CC_TimeStep (%14.7e) should be smaller than DT__MAX * UNIT_T (%14.7e) !!\n",
                       CCSN_Dt_CC_TimeStep, DT__MAX * UNIT_T );

         if ( CCSN_Ref_CC_Flag1 )
         {
//          set CCSN_Ref_CC_MaxLv1 to default value
            if ( CCSN_Ref_CC_MaxLv1 < 0 )
            {
               CCSN_Ref_CC_MaxLv1 = MAX_LEVEL-2;
               PRINT_RESET_PARA( CCSN_Ref_CC_MaxLv1, FORMAT_INT, "" );
            }

            if ( CCSN_Ref_CC_MaxLv1 >= MAX_LEVEL )
               Aux_Error( ERROR_INFO, "CCSN_Ref_CC_MaxLv1 (%d) should be smaller than MAX_LEVEL (%d) !!\n",
                          CCSN_Ref_CC_MaxLv1, MAX_LEVEL );
         }

         if ( CCSN_Ref_CC_Flag2 )
         {
//          set CCSN_Ref_CC_MaxLv2 to default value
            if ( CCSN_Ref_CC_MaxLv2 < 0 )
            {
               CCSN_Ref_CC_MaxLv2 = MAX_LEVEL-1;
               PRINT_RESET_PARA( CCSN_Ref_CC_MaxLv2, FORMAT_INT, "" );
            }

            if ( CCSN_Ref_CC_MaxLv2 >= MAX_LEVEL )
               Aux_Error( ERROR_INFO, "CCSN_Ref_CC_MaxLv2 (%d) should be smaller than MAX_LEVEL (%d) !!\n",
                          CCSN_Ref_CC_MaxLv2, MAX_LEVEL );

//          CCSN_Ref_CC_MaxLv1 should be smaller than CCSN_Ref_CC_MaxLv2
            if (  CCSN_Ref_CC_Flag1  &&  ( CCSN_Ref_CC_MaxLv2 <= CCSN_Ref_CC_MaxLv1 )  )
               Aux_Error( ERROR_INFO, "CCSN_Ref_CC_MaxLv1 (%d) should be smaller than CCSN_Ref_CC_MaxLv2 (%d) !!\n",
                          CCSN_Ref_CC_MaxLv1, CCSN_Ref_CC_MaxLv2 );

//          CCSN_Ref_CC_Dens2 should be larger than CCSN_Ref_CC_Dens1
            if (  CCSN_Ref_CC_Flag1  &&  ( CCSN_Ref_CC_Dens2 <= CCSN_Ref_CC_Dens1 )  )
               Aux_Error( ERROR_INFO, "CCSN_Ref_CC_Dens2 (%14.7e) should be larger than CCSN_Ref_CC_Dens1 (%14.7e) !!\n",
                          CCSN_Ref_CC_Dens2, CCSN_Ref_CC_Dens1 );
         }

//       do not mix formulated-rotation and CCSN_Rot_Fac
         if ( CCSN_Rot == 1  &&  CCSN_Rot_Fac > 0.0 )
            Aux_Error( ERROR_INFO, "CCSN_Rot (%d) and CCSN_Rot_Fac shouldn't be mixed !!\n", CCSN_Rot );

         if ( ! SrcTerms.Deleptonization )
            Aux_Error( ERROR_INFO, "SRC_DELEPTONIZATION must be enabled in the collapse phase !!\n" );

#        if ( NEUTRINO_SCHEME == LIGHTBULB )
         if ( SrcTerms.Lightbulb )
            Aux_Error( ERROR_INFO, "SRC_LIGHTBULB must be disabled in the collapse phase !!\n" );
#        endif

#        if ( NEUTRINO_SCHEME == LEAKAGE )
         if ( SrcTerms.Leakage )
            Aux_Error( ERROR_INFO, "SRC_LEAKAGE must be disabled in the collapse phase !!\n" );
#        endif
      }

//    postbounce phase
      else
      {
//       update OUTPUT_DT according to CCSN_Output_PB_Dt
         if ( CCSN_Output_PB_Dt > 0.0 )
         {
            OUTPUT_DT = CCSN_Output_PB_Dt;
            PRINT_RESET_PARA( OUTPUT_DT, FORMAT_REAL, "" );
         }

         if ( SrcTerms.Deleptonization )
            Aux_Error( ERROR_INFO, "SRC_DELEPTONIZATION must be disabled in the postbounce phase !!\n" );

#        if ( NEUTRINO_SCHEME == LIGHTBULB )
         if ( ! SrcTerms.Lightbulb )
            Aux_Error( ERROR_INFO, "SRC_LIGHTBULB must be enabled in the postbounce phase !!\n" );
#        endif

#        if ( NEUTRINO_SCHEME == LEAKAGE )
         if ( ! SrcTerms.Leakage )
            Aux_Error( ERROR_INFO, "SRC_LEAKAGE must be enabled in the postbounce phase !!\n" );
#        endif
      } // if ( ! CCSN_Is_PostBounce ) ... else ...
   } // if ( CCSN_Prob == CCSN )

// (1-3-5) check angular resolution parameters
   if ( CCSN_Ref_AngRes_Min > 0.0  &&
        CCSN_Ref_AngRes_Max > 0.0  &&
        CCSN_Ref_AngRes_Min < 2.0 * CCSN_Ref_AngRes_Max )
      Aux_Error( ERROR_INFO, "CCSN_Ref_AngRes_Min (%14.7e) must be larger than 2.0 * CCSN_Ref_AngRes_Max (%14.7e) !!\n",
                 CCSN_Ref_AngRes_Min, CCSN_Ref_AngRes_Max );

   if ( CCSN_Dt_PB_YeMode_DtThres > 0.0  &&
        CCSN_Dt_PB_YeMode  ==  1         &&
        CCSN_Dt_PB_YeMode  ==  CCSN_Dt_PB_YeMode_Fallback )
      Aux_Error( ERROR_INFO, "CCSN_Dt_PB_YeMode_Fallback (%d) is same as CCSN_Dt_PB_YeMode (%d) !!\n",
                 CCSN_Dt_PB_YeMode_Fallback, CCSN_Dt_PB_YeMode );


// (2) set the problem-specific derived parameters
// convert runtime parameters to the code unit
   const double Deg2Rad = M_PI / 180.0;

   CCSN_Dt_CC_TimeStep_Code = CCSN_Dt_CC_TimeStep / UNIT_T;

   CCSN_Ref_MaxLv_Rad_Code  = CCSN_Ref_MaxLv_Rad / UNIT_L;
   CCSN_Ref_BaseRad_Code    = CCSN_Ref_BaseRad   / UNIT_L;
   CCSN_Ref_Shock_Rsh_Code  = CCSN_Ref_Shock_Rsh / UNIT_L;
   CCSN_Ref_Shock_Rad_Code  = CCSN_Ref_Shock_Rad / UNIT_L;

   CCSN_Ref_AngRes_Max_Code      = CCSN_Ref_AngRes_Max      * Deg2Rad;
   CCSN_Ref_AngRes_Min_Code      = CCSN_Ref_AngRes_Min      * Deg2Rad;
   CCSN_Ref_Shock_AngResMax_Code = CCSN_Ref_Shock_AngResMax * Deg2Rad;


// (3) reset other general-purpose parameters
//     --> a helper macro PRINT_RESET_PARA is defined in Macro.h
   const long   End_Step_Default = __INT_MAX__;
   const double End_T_Default    = __FLT_MAX__;

   if ( END_STEP < 0 )
   {
      END_STEP = End_Step_Default;
      PRINT_RESET_PARA( END_STEP, FORMAT_LONG, "" );
   }

   if ( END_T < 0.0 )
   {
      END_T = End_T_Default;
      PRINT_RESET_PARA( END_T, FORMAT_REAL, "" );
   }


// (4) make a note
   if ( MPI_Rank == 0 )
   {
      Aux_Message( stdout, "=======================================================================================\n"  );
      Aux_Message( stdout, "  test problem ID                                                    = % d\n",     TESTPROB_ID              );
      Aux_Message( stdout, "  target CCSN problem                                                =  %s\n",     CCSN_Name                );
      Aux_Message( stdout, "  initial profile                                                    =  %s\n",     CCSN_Prof_File           );
      Aux_Message( stdout, "  mode for obtaining internal energy                                 = % d\n",     CCSN_Opt_InitEint        );
      if ( CCSN_Prob == CCSN )
      Aux_Message( stdout, "  core bounce has occurred                                           = % d\n",     CCSN_Is_PostBounce       );

//    magnetic field configuration
#     ifdef MHD
      Aux_Message( stdout, "  magnetic field profile                                             = % d\n",     CCSN_Mag                 );
      Aux_Message( stdout, "  magnetic field strength, in gauss                                  = % 14.7e\n", CCSN_Mag_B0              );
      if ( CCSN_Mag == Liu2008 )
      Aux_Message( stdout, "  dependence of magnetic field on density                            = % 14.7e\n", CCSN_Mag_np              );
      if ( CCSN_Mag == Suwa2007  ||  CCSN_Mag == Varma2021 )
      Aux_Message( stdout, "  characteristic radius of magnetic field, in cm                     = % 14.7e\n", CCSN_Mag_R0              );
#     endif

//    rotation profile
      Aux_Message( stdout, "  mode for rotational profile                                        = % d\n",     CCSN_Rot                 );
      if ( CCSN_Rot == 1 ) {
      Aux_Message( stdout, "  characteristic rotational radius R_0, in cm                        = % 14.7e\n", CCSN_Rot_R0              );
      Aux_Message( stdout, "  central angular frequency Omega_0, in rad/s                        = % 14.7e\n", CCSN_Rot_Omega0          ); }
      if ( CCSN_Rot == 2 )
      Aux_Message( stdout, "  multiplication factor for rotational profile                       = % 14.7e\n", CCSN_Rot_Fac             );

//    grid refinement
      if ( CCSN_Prob == CCSN  &&  !CCSN_Is_PostBounce )
      {
      if ( CCSN_Ref_CC_Flag1 ) {
      Aux_Message( stdout, "  maximum refinement level limit 1 in the collapse phase             = % d\n",     CCSN_Ref_CC_MaxLv1       );
      Aux_Message( stdout, "  density threshold for refinement level limit 1, in g/cm3           = % 14.7e\n", CCSN_Ref_CC_Dens1        ); }
      if ( CCSN_Ref_CC_Flag2 ) {
      Aux_Message( stdout, "  maximum refinement level limit 2 in the collapse phase             = % d\n",     CCSN_Ref_CC_MaxLv2       );
      Aux_Message( stdout, "  density threshold for refinement level limit 2, in g/cm3           = % 14.7e\n", CCSN_Ref_CC_Dens2        ); }
      }

      Aux_Message( stdout, "  radius within which maximum refinement is enforced, in cm          = % 14.7e\n", CCSN_Ref_MaxLv_Rad       );
      Aux_Message( stdout, "  maximum refinement level outside CCSN_Ref_MaxLv_Rad                = % d\n",     CCSN_Ref_MaxLv_Rad_OutLv );
      Aux_Message( stdout, "  characteristic radius for maximum refinement level, in cm          = % 14.7e\n", CCSN_Ref_BaseRad         );
      Aux_Message( stdout, "  minimum angular resolution, in degrees                             = % 14.7e\n", CCSN_Ref_AngRes_Min      );
      Aux_Message( stdout, "  maximum angular resolution, in degrees                             = % 14.7e\n", CCSN_Ref_AngRes_Max      );
      Aux_Message( stdout, "  maximum angular resolution for Rsh-based criterion, in degrees     = % 14.7e\n", CCSN_Ref_Shock_AngResMax );
      Aux_Message( stdout, "  average shock radius threshold for Rsh-based criterion, in cm      = % 14.7e\n", CCSN_Ref_Shock_Rsh       );
      Aux_Message( stdout, "  minimum radius for applying the Rsh-based criterion, in cm         = % 14.7e\n", CCSN_Ref_Shock_Rad       );

//    time-step
      if ( CCSN_Prob == CCSN )
      {
      if ( !CCSN_Is_PostBounce ) {
      Aux_Message( stdout, "  density threshold for reducing dt in the collapse phase, in g/cm3  = % 14.7e\n", CCSN_Dt_CC_Thres_Dens      );
      Aux_Message( stdout, "  reduced dt when central density exceeds the threshold near bounce  = % 14.7e\n", CCSN_Dt_CC_TimeStep        ); }
      Aux_Message( stdout, "  scaling factor for time-step constrained by the neutrino scheme    = % 14.7e\n", CCSN_Dt_PB_Fac             );
      Aux_Message( stdout, "  Ye-based time-step criterion for the neutrino scheme               = % d\n",     CCSN_Dt_PB_YeMode          );
      Aux_Message( stdout, "  fallback Ye-based time-step criterion for the neutrino scheme      = % d\n",     CCSN_Dt_PB_YeMode_Fallback );
      Aux_Message( stdout, "  time-step threshold for the fallback Ye-based criterion            = % 14.7e\n", CCSN_Dt_PB_YeMode_DtThres  );
      }

//    data dump
      Aux_Message( stdout, "  output GW signals                                                  = % d\n",     CCSN_Output_GW           );
      Aux_Message( stdout, "  output interval of GW signals                                      = % 14.7e\n", CCSN_Output_GW_Dt        );
      if ( CCSN_Prob == CCSN )
      Aux_Message( stdout, "  output interval during the postbounce phase                        = % 14.7e\n", CCSN_Output_PB_Dt        );

//    miscellaneous
      Aux_Message( stdout, "  pressure threshold factor for detecting shock                      = % 14.7e\n", CCSN_Shock_ThresFac_Pres );
      Aux_Message( stdout, "  velocity threshold factor for detecting shock                      = % 14.7e\n", CCSN_Shock_ThresFac_Vel  );
      Aux_Message( stdout, "  weighting of each cell    for detecting shock                      = % d\n",     CCSN_Shock_Weight        );
      Aux_Message( stdout, "=======================================================================================\n"  );
   }


   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Setting runtime parameters ... done\n" );


// (5) Dump the bounce time if bounce has occurred
   Record_CCSN_BounceTime();

} // FUNCTION : SetParameter



//-------------------------------------------------------------------------------------------------------
// Function    :  SetGridIC
// Description :  Set the problem-specific initial condition on grids
//
// Note        :  1. This function may also be used to estimate the numerical errors when OPT__OUTPUT_USER is enabled
//                   --> In this case, it should provide the analytical solution at the given "Time"
//                2. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//                3. Even when DUAL_ENERGY is adopted for HYDRO, one does NOT need to set the dual-energy variable here
//                   --> It will be calculated automatically
//                4. For MHD, do NOT add magnetic energy (i.e., 0.5*B^2) to fluid[ENGY] here
//                   --> It will be added automatically later
//                5. Be aware that EoS routines generally require passive scalars
//                   --> For example, the passive-scalar array Passive[] must be properly filled when calling
//                       EoS_DensPres2Eint_CPUPtr( Dens, Pres, Passive, EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table )
//                       for more general EoS models such as EOS_COSMIC_RAY
//
// Parameter   :  fluid    : Fluid field to be initialized
//                x/y/z    : Physical coordinates
//                Time     : Physical time
//                lv       : Target refinement level
//                AuxArray : Auxiliary array
//
// Return      :  fluid
//-------------------------------------------------------------------------------------------------------
void SetGridIC( real fluid[], const double x, const double y, const double z, const double Time,
                const int lv, double AuxArray[] )
{

   const double  BoxCenter[3] = { amr->BoxCenter[0], amr->BoxCenter[1], amr->BoxCenter[2] };
   const double *Table_R      = CCSN_Prof + CCSN_ColIdx_R   *CCSN_Prof_NBin;
   const double *Table_Velr   = CCSN_Prof + CCSN_ColIdx_Velr*CCSN_Prof_NBin;
   const double *Table_Dens   = CCSN_Prof + CCSN_ColIdx_Dens*CCSN_Prof_NBin;
   const double *Table_Pres   = CCSN_Prof + CCSN_ColIdx_Pres*CCSN_Prof_NBin;

   const double x0 = x - BoxCenter[0];
   const double y0 = y - BoxCenter[1];
   const double z0 = z - BoxCenter[2];
   const double r  = sqrt(  SQR( x0 ) + SQR( y0 ) + SQR( z0 )  );

   double Dens, Velr, Pres, Momx, Momy, Momz, Eint, Etot, Ye, Temp;

   Dens = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Dens, r );
   Velr = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Velr, r );
   Pres = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Pres, r );

   if ( Dens == NULL_REAL )
      Aux_Error( ERROR_INFO, "interpolation failed for density at radius %14.7e !!\n", r );
   if ( Velr == NULL_REAL )
      Aux_Error( ERROR_INFO, "interpolation failed for radial velocity at radius %14.7e !!\n", r );
   if ( Pres == NULL_REAL )
      Aux_Error( ERROR_INFO, "interpolation failed for pressure at radius %14.7e !!\n", r );

   if ( CCSN_Prob == CCSN )
   {
      const double *Table_Ye   = CCSN_Prof + CCSN_ColIdx_Ye  *CCSN_Prof_NBin;
      const double *Table_Temp = CCSN_Prof + CCSN_ColIdx_Temp*CCSN_Prof_NBin;

      Ye   = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Ye,   r );
      Temp = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Temp, r );  // in Kelvin

      if ( Ye   == NULL_REAL )
         Aux_Error( ERROR_INFO, "interpolation failed for Ye at radius %14.7e !!\n", r );
      if ( Temp == NULL_REAL )
         Aux_Error( ERROR_INFO, "interpolation failed for temperature at radius %14.7e !!\n", r );
   }

   Momx = Dens * Velr * x0 / r;
   Momy = Dens * Velr * y0 / r;
   Momz = Dens * Velr * z0 / r;

// add angular momentum, if any
   if ( CCSN_Rot )
   {
      const double r_xy    = sqrt( SQR(x0) + SQR(y0) );
      const double Cos_phi = x0 / r_xy;
      const double Sin_phi = y0 / r_xy;
            double Omega_r, Vel_phi;

//    rotational profile from the formula ( Omega(r)=Omega_0*[R_0^2/(r^2+R_0^2)], r: spherical radius )
      if ( CCSN_Rot == 1 )
      {
         const double R_0     = CCSN_Rot_R0 / UNIT_L;
         const double Omega_0 = CCSN_Rot_Omega0 * UNIT_T;
                      Omega_r = Omega_0 * SQR(R_0) / ( SQR(r) + SQR(R_0) );
      }

//    rotational profile from the table
      else if ( CCSN_Rot == 2 )
      {
         Omega_r  = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, CCSN_Prof+CCSN_ColIdx_Omega*CCSN_Prof_NBin, r );
         Omega_r *= UNIT_T;

//       check whether we are going to artificially increase or decrease the rotation
         if ( CCSN_Rot_Fac > 0.0 )
            Omega_r *= CCSN_Rot_Fac;
      }

      Vel_phi  = r_xy * Omega_r;
      Momx    -= Dens * Vel_phi * Sin_phi;
      Momy    += Dens * Vel_phi * Cos_phi;
   } // if ( CCSN_Rot )

// calculate the internal energy
#  if ( EOS == EOS_NUCLEAR )
   real *Passive = new real [NCOMP_PASSIVE];

   Passive[ YE       - NCOMP_FLUID ] = Ye*Dens;
#  ifdef DEDT_NU
   Passive[ DEDT_NU  - NCOMP_FLUID ] = 0.0;
#  endif
#  ifdef DYEDT_NU
   Passive[ DYEDT_NU - NCOMP_FLUID ] = 0.0;
#  endif
#  ifdef TEMP_IG
   Passive[ TEMP_IG  - NCOMP_FLUID ] = Temp;
#  endif
#  else
   real *Passive = NULL;
#  endif // #if ( EOS == EOS_NUCLEAR ) ... else ...

   if ( CCSN_Opt_InitEint == 1 )  // Temperature Mode
   {
#     if ( NUC_TABLE_MODE == NUC_TABLE_MODE_TEMP )
      const int  NTarget = 1;
#     else
      const int  NTarget = 0;
#     endif
            int  TmpIn_Int[NTarget+1];
            real TmpIn_Flt[4], TmpOut[NTarget+1];

      TmpIn_Flt[0] = (real)Dens;
      TmpIn_Flt[1] = (real)Temp;
      TmpIn_Flt[2] = (real)Ye;
      TmpIn_Flt[3] = (real)Temp;

      TmpIn_Int[0] = NTarget;
#     if ( NUC_TABLE_MODE == NUC_TABLE_MODE_TEMP )
      TmpIn_Int[1] = NUC_VAR_IDX_EORT;
#     endif

#     if ( EOS == EOS_NUCLEAR )
      EoS_General_CPUPtr( NUC_MODE_TEMP, TmpOut, TmpIn_Flt, TmpIn_Int, EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table );
#     endif
      Eint = TmpOut[0];
   }

   else  // Pressure Mode
   {
      Eint = EoS_DensPres2Eint_CPUPtr( Dens, Pres, Passive, EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table );
   }


   Etot = Hydro_ConEint2Etot( Dens, Momx, Momy, Momz, Eint, 0.0 );   // do NOT include magnetic energy here

   fluid[DENS] = Dens;
   fluid[MOMX] = Momx;
   fluid[MOMY] = Momy;
   fluid[MOMZ] = Momz;
   fluid[ENGY] = Etot;
#  if ( EOS == EOS_NUCLEAR )
   for (int v=0; v<NCOMP_PASSIVE; v++)   fluid[ NCOMP_FLUID + v ] = Passive[v];
#  endif


   if ( Passive != NULL )   delete [] Passive;

} // FUNCTION : SetGridIC



#ifdef MHD
//-------------------------------------------------------------------------------------------------------
// Function    :  SetBFieldIC_Liu2008
// Description :  Set the problem-specific initial condition of magnetic field
//
// Note        :  1. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//                2. Generate the poloidal B field from the vector potential in Liu+ 2008, Phys. Rev. D78, 024012:
//                      A_r     = 0.0
//                      A_phi   = B0 * varpi^2 * (1 - rho / rho_max)^np * (P / P_max)
//                      A_theta = 0.0
//                   where
//                      varpi^2 =  x^2 + y^2
//                      A_x     = -(y / varpi^2) * A_phi
//                      A_y     =  (x / varpi^2) * A_phi
//                      A_z     =  0.0
//
// Parameter   :  magnetic : Array to store the output magnetic field
//                x/y/z    : Target physical coordinates
//                Time     : Target physical time
//                lv       : Target refinement level
//                AuxArray : Auxiliary array
//
// Return      :  magnetic
//-------------------------------------------------------------------------------------------------------
void SetBFieldIC_Liu2008( real magnetic[], const double x, const double y, const double z, const double Time,
                          const int lv, double AuxArray[] )
{

   const double  BoxCenter[3] = { amr->BoxCenter[0], amr->BoxCenter[1], amr->BoxCenter[2] };
   const double *Table_R      = CCSN_Prof + CCSN_ColIdx_R   *CCSN_Prof_NBin;
   const double *Table_Dens   = CCSN_Prof + CCSN_ColIdx_Dens*CCSN_Prof_NBin;
   const double *Table_Pres   = CCSN_Prof + CCSN_ColIdx_Pres*CCSN_Prof_NBin;

   const double x0 = x - BoxCenter[0];
   const double y0 = y - BoxCenter[1];
   const double z0 = z - BoxCenter[2];

// approximate the central density and pressure by the data at the first row
   const double dens_c = Table_Dens[0];
   const double pres_c = Table_Pres[0];
   const double B0     = CCSN_Mag_B0 / UNIT_B;

// use finite difference to compute the B field
   double delta = amr->dh[MAX_LEVEL];
   double r,    dens,    pres;
   double r_xp, dens_xp, pres_xp;
   double r_yp, dens_yp, pres_yp;
   double r_zp, dens_zp, pres_zp;

   r    = sqrt(  SQR( x0         ) + SQR( y0         ) + SQR( z0         )  );
   r_xp = sqrt(  SQR( x0 + delta ) + SQR( y0         ) + SQR( z0         )  );
   r_yp = sqrt(  SQR( x0         ) + SQR( y0 + delta ) + SQR( z0         )  );
   r_zp = sqrt(  SQR( x0         ) + SQR( y0         ) + SQR( z0 + delta )  );

   dens    = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Dens, r    );
   dens_xp = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Dens, r_xp );
   dens_yp = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Dens, r_yp );
   dens_zp = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Dens, r_zp );

   if ( dens    == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for dens    at radius %14.7e !!\n", r    );
   if ( dens_xp == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for dens_xp at radius %14.7e !!\n", r_xp );
   if ( dens_yp == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for dens_yp at radius %14.7e !!\n", r_yp );
   if ( dens_zp == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for dens_zp at radius %14.7e !!\n", r_zp );

   pres    = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Pres, r    );
   pres_xp = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Pres, r_xp );
   pres_yp = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Pres, r_yp );
   pres_zp = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Pres, r_zp );

   if ( pres    == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for pres    at radius %14.7e !!\n", r    );
   if ( pres_xp == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for pres_xp at radius %14.7e !!\n", r_xp );
   if ( pres_yp == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for pres_yp at radius %14.7e !!\n", r_yp );
   if ( pres_zp == NULL_REAL )   Aux_Error( ERROR_INFO, "interpolation failed for pres_zp at radius %14.7e !!\n", r_zp );


   double dAy_dx = (  ( x0 + delta )*POW( 1.0 - dens_xp/dens_c, CCSN_Mag_np )*( pres_xp / pres_c )   \
                   -  ( x0         )*POW( 1.0 - dens   /dens_c, CCSN_Mag_np )*( pres    / pres_c ) ) \
                 / delta;

   double dAx_dy = ( -( y0 + delta )*POW( 1.0 - dens_yp/dens_c, CCSN_Mag_np )*( pres_yp / pres_c )   \
                   - -( y0         )*POW( 1.0 - dens   /dens_c, CCSN_Mag_np )*( pres    / pres_c ) ) \
                 / delta;

   double dAphi_dz = ( POW( 1.0 - dens_zp/dens_c, CCSN_Mag_np )*( pres_zp / pres_c )   \
                     - POW( 1.0 - dens   /dens_c, CCSN_Mag_np )*( pres    / pres_c ) ) \
                   / delta;

   magnetic[MAGX] = -x0 * B0 * dAphi_dz;
   magnetic[MAGY] = -y0 * B0 * dAphi_dz;
   magnetic[MAGZ] =       B0 * ( dAy_dx - dAx_dy );

} // FUNCTION : SetBFieldIC_Liu2008



//-------------------------------------------------------------------------------------------------------
// Function    :  SetBFieldIC_Suwa2007
// Description :  Set the problem-specific initial condition of magnetic field
//
// Note        :  1. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//                2. Generate the poloidal B field from the vector potential in Suwa+ 2007, PASJ, 59, 771:
//                      A_r     = 0.0
//                      A_phi   = 0.5 * B0 * ( R0^3 / (r^3 + R0^3) ) * r * sin(theta)
//                      A_theta = 0.0
//
// Parameter   :  magnetic : Array to store the output magnetic field
//                x/y/z    : Target physical coordinates
//                Time     : Target physical time
//                lv       : Target refinement level
//                AuxArray : Auxiliary array
//
// Return      :  magnetic
//-------------------------------------------------------------------------------------------------------
void SetBFieldIC_Suwa2007( real magnetic[], const double x, const double y, const double z, const double Time,
                           const int lv, double AuxArray[] )
{

   const double BoxCenter[3] = { amr->BoxCenter[0], amr->BoxCenter[1], amr->BoxCenter[2] };

   const double x0 = x - BoxCenter[0];
   const double y0 = y - BoxCenter[1];
   const double z0 = z - BoxCenter[2];
   const double r  = sqrt(  SQR( x0 ) + SQR( y0 ) + SQR( z0 )  );

   const double B0     = CCSN_Mag_B0 / UNIT_B;
   const double R0     = CCSN_Mag_R0 / UNIT_L;
   const double R0_cub = CUBE( R0 );
   const double frac   = 1.0 / (  1.0 + CUBE( r / R0 )  );

   magnetic[MAGX] = 1.5 * B0 * SQR( frac ) * ( r * x0 * z0               ) / R0_cub;
   magnetic[MAGY] = 1.5 * B0 * SQR( frac ) * ( r * y0 * z0               ) / R0_cub;
   magnetic[MAGZ] =       B0 *      frac
                  - 1.5 * B0 * SQR( frac ) * ( r * x0 * x0 + r * y0 * y0 ) / R0_cub;

} // FUNCTION : SetBFieldIC_Suwa2007



//-------------------------------------------------------------------------------------------------------
// Function    :  SetBFieldIC_VecPot_Liu2008
// Description :  Set the problem-specific initial condition of magnetic vector potential
//
// Note        :  1. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//                2. Generate the poloidal B field from the vector potential in Liu+ 2008, Phys. Rev. D78, 024012:
//                      A_r     = 0.0
//                      A_phi   = B0 * varpi^2 * (1 - rho / rho_max)^np * (P / P_max)
//                      A_theta = 0.0
//                   where
//                      varpi^2 =  x^2 + y^2
//                      A_x     = -(y / varpi^2) * A_phi
//                      A_y     =  (x / varpi^2) * A_phi
//                      A_z     =  0.0
//
// Parameter   :  x/y/z     : Target physical coordinates
//                Time      : Target physical time
//                lv        : Target refinement level
//                Component : Component of the output magnetic vector potential
//                            --> Supported components: 'x', 'y', 'z'
//                AuxArray  : Auxiliary array
//                            --> Useless since it is currently fixed to NULL
//
// Return      :  "XYZ" component of the magnetic vector potential at (x, y, z, Time)
//-------------------------------------------------------------------------------------------------------
double SetBFieldIC_VecPot_Liu2008( const double x, const double y, const double z, const double Time,
                                   const int lv, const char Component, double AuxArray[] )
{

   const double BoxCenter[3] = { amr->BoxCenter[0], amr->BoxCenter[1], amr->BoxCenter[2] };

   const double *Table_R    = CCSN_Prof + CCSN_ColIdx_R   *CCSN_Prof_NBin;
   const double *Table_Dens = CCSN_Prof + CCSN_ColIdx_Dens*CCSN_Prof_NBin;
   const double *Table_Pres = CCSN_Prof + CCSN_ColIdx_Pres*CCSN_Prof_NBin;

   const double x0 = x - BoxCenter[0];
   const double y0 = y - BoxCenter[1];
   const double z0 = z - BoxCenter[2];
   const double r  = sqrt(  SQR( x0 ) + SQR( y0 ) + SQR( z0 )  );

// approximate the central density and pressure by the data at the first row
   const double Dens_cen = Table_Dens[0];
   const double Pres_cen = Table_Pres[0];
   const double Dens     = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Dens, r );
   const double Pres     = Mis_InterpolateFromTable( CCSN_Prof_NBin, Table_R, Table_Pres, r );
   const double B0       = CCSN_Mag_B0 / UNIT_B;
   const double Fac_Dens = pow( 1.0 - Dens / Dens_cen, CCSN_Mag_np );
   const double Fac_Pres = Pres / Pres_cen;

   double mag_vecpot;


   switch ( Component )
   {
      case 'x' :   mag_vecpot = -y0 * B0 * Fac_Dens * Fac_Pres;   break;
      case 'y' :   mag_vecpot =  x0 * B0 * Fac_Dens * Fac_Pres;   break;
      case 'z' :   mag_vecpot =  0.0;                             break;
      default  :   Aux_Error( ERROR_INFO, "unsupported Component (%d) !!\n", Component );
   }


   return mag_vecpot;

} // FUNCTION : SetBFieldIC_VecPot_Liu2008



//-------------------------------------------------------------------------------------------------------
// Function    :  SetBFieldIC_VecPot_Suwa2007
// Description :  Set the problem-specific initial condition of magnetic vector potential
//
// Note        :  1. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//                2. Generate the poloidal B field from the vector potential in Suwa+ 2007, PASJ, 59, 771:
//                      A_r     = 0.0
//                      A_phi   = 0.5 * B0 * ( R0^3 / (r^3 + R0^3) ) * r * sin(theta)
//                      A_theta = 0.0
//
// Parameter   :  x/y/z     : Target physical coordinates
//                Time      : Target physical time
//                lv        : Target refinement level
//                Component : Component of the output magnetic vector potential
//                            --> Supported components: 'x', 'y', 'z'
//                AuxArray  : Auxiliary array
//                            --> Useless since it is currently fixed to NULL
//
// Return      :  "XYZ" component of the magnetic vector potential at (x, y, z, Time)
//-------------------------------------------------------------------------------------------------------
double SetBFieldIC_VecPot_Suwa2007( const double x, const double y, const double z, const double Time,
                                    const int lv, const char Component, double AuxArray[] )
{

   const double BoxCenter[3] = { amr->BoxCenter[0], amr->BoxCenter[1], amr->BoxCenter[2] };

   const double x0 = x - BoxCenter[0];
   const double y0 = y - BoxCenter[1];
   const double z0 = z - BoxCenter[2];
   const double r  = sqrt(  SQR( x0 ) + SQR( y0 ) + SQR( z0 )  );

   const double B0 = CCSN_Mag_B0 / UNIT_B;
   const double R0 = CCSN_Mag_R0 / UNIT_L;

   double mag_vecpot;


   switch ( Component )
   {
      case 'x' :   mag_vecpot = -0.5 * y0 * B0 / (  1.0 + CUBE( r / R0 )  );   break;
      case 'y' :   mag_vecpot =  0.5 * x0 * B0 / (  1.0 + CUBE( r / R0 )  );   break;
      case 'z' :   mag_vecpot =  0.0;                                          break;
      default  :   Aux_Error( ERROR_INFO, "unsupported Axis (%d) !!\n", Component );
   }


   return mag_vecpot;

} // FUNCTION : SetBFieldIC_VecPot_Suwa2007



//-------------------------------------------------------------------------------------------------------
// Function    :  SetBFieldIC_VecPot_Varma2021
// Description :  Set the problem-specific initial condition of magnetic vector potential
//
// Note        :  1. This function will be invoked by multiple OpenMP threads when OPENMP is enabled
//                   (unless OPT__INIT_GRID_WITH_OMP is disabled)
//                   --> Please ensure that everything here is thread-safe
//                2. Generate the B field from the vector potential in Varma+ 2021, MNRAS, 508, 6033:
//                       A_r   = 0.5 * B0 * ( R0^3 / (r^3 + R0^3) ) * r * cos(theta)
//                       A_phi = 0.5 * B0 * ( R0^3 / (r^3 + R0^3) ) * r * sin(theta)
//                       A_theta = 0
//
// Parameter   :  x/y/z     : Target physical coordinates
//                Time      : Target physical time
//                lv        : Target refinement level
//                Component : Component of the output magnetic vector potential
//                            --> Supported components: 'x', 'y', 'z'
//                AuxArray  : Auxiliary array
//                            --> Useless since it is currently fixed to NULL
//
// Return      :  "XYZ" component of the magnetic vector potential at (x, y, z, Time)
//-------------------------------------------------------------------------------------------------------
double SetBFieldIC_VecPot_Varma2021( const double x, const double y, const double z, const double Time,
                                     const int lv, const char Component, double AuxArray[] )
{

   const double BoxCenter[3] = { amr->BoxCenter[0], amr->BoxCenter[1], amr->BoxCenter[2] };

   const double x0 = x - BoxCenter[0];
   const double y0 = y - BoxCenter[1];
   const double z0 = z - BoxCenter[2];
   const double r  = sqrt(  SQR( x0 ) + SQR( y0 ) + SQR( z0 )  );

   const double B0  = CCSN_Mag_B0 / UNIT_B;
   const double R0  = CCSN_Mag_R0 / UNIT_L;
   const double fac = 0.5 * B0 / (  1.0 + CUBE( r / R0 )  );

   double mag_vecpot;


   switch ( Component )
   {
      case 'x' :   mag_vecpot = fac * ( x0 * z0 / r - y0 );   break;
      case 'y' :   mag_vecpot = fac * ( y0 * z0 / r + x0 );   break;
      case 'z' :   mag_vecpot = fac * ( z0 * z0 / r      );   break;
      default  :   Aux_Error( ERROR_INFO, "unsupported Axis (%d) !!\n", Component );
   }


   return mag_vecpot;

} // FUNCTION : SetBFieldIC_VecPot_Varma2021
#endif // #ifdef MHD



#if ( EOS == EOS_NUCLEAR  &&  NUC_TABLE_MODE == NUC_TABLE_MODE_TEMP )
//-------------------------------------------------------------------------------------------------------
// Function    :  Flu_ResetByUser_CCSN
// Description :  Function to reset the temperature initial guess
//
// Note        :  1. Invoked by "Flu_ResetByUser_API()" and "Model_Init_ByFunction_AssignData()" using the
//                   function pointer "Flu_ResetByUser_Func_Ptr"
//                2. This function will be invoked when constructing the initial condition
//                    (by calling "Model_Init_ByFunction_AssignData()") and after each update
//                    (by calling "Flu_ResetByUser_API()")
//                3. Input "fluid" array stores the original values
//                4. Even when DUAL_ENERGY is adopted, one does NOT need to set the dual-energy variable here
//                   --> It will be set automatically in "Flu_ResetByUser_API()" and "Model_Init_ByFunction_AssignData()"
//                5. Enabled by the runtime option "OPT__RESET_FLUID"
//
// Parameter   :  fluid    : Fluid array storing both the input (original) and reset values
//                           --> Including both active and passive variables
//                Emag     : Magnetic energy (MHD only)
//                x/y/z    : Target physical coordinates
//                Time     : Target physical time
//                dt       : Time interval to advance solution
//                lv       : Target refinement level
//                AuxArray : Auxiliary array
//
// Return      :  true  : This cell has been reset
//                false : This cell has not been reset
//-------------------------------------------------------------------------------------------------------
int Flu_ResetByUser_CCSN( real fluid[], const double Emag, const double x, const double y, const double z, const double Time,
                          const double dt, const int lv, double AuxArray[] )
{

   const bool CheckMinTemp_No = false;
   fluid[TEMP_IG] = Hydro_Con2Temp( fluid[DENS], fluid[MOMX], fluid[MOMY], fluid[MOMZ], fluid[ENGY],
                                    fluid+NCOMP_FLUID, CheckMinTemp_No, NULL_REAL, PassiveFloorMask, Emag,
                                    EoS_DensEint2Temp_CPUPtr, EoS_GuessHTilde_CPUPtr, EoS_HTilde2Temp_CPUPtr,
                                    EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table );

   return true;

} // FUNCTION : Flu_ResetByUser_CCSN
#endif // #if ( EOS == EOS_NUCLEAR  &&  NUC_TABLE_MODE == NUC_TABLE_MODE_TEMP )



//-------------------------------------------------------------------------------------------------------
// Function    :  Load_IC_Prof_CCSN
// Description :  Load input table file for initial condition
//-------------------------------------------------------------------------------------------------------
void Load_IC_Prof_CCSN()
{

   const bool RowMajor_No  = false;   // load data into the column major
   const bool AllocMem_Yes = true;    // allocate memory for CCSN_Prof

   CCSN_Prof_NBin = Aux_LoadTable( CCSN_Prof, CCSN_Prof_File, CCSN_NCol, CCSN_TargetCols, RowMajor_No, AllocMem_Yes );

// convert radius, density, radial velocity, and pressure to code units
   double *Table_R    = CCSN_Prof + CCSN_ColIdx_R   *CCSN_Prof_NBin;
   double *Table_Velr = CCSN_Prof + CCSN_ColIdx_Velr*CCSN_Prof_NBin;
   double *Table_Dens = CCSN_Prof + CCSN_ColIdx_Dens*CCSN_Prof_NBin;
   double *Table_Pres = CCSN_Prof + CCSN_ColIdx_Pres*CCSN_Prof_NBin;

   for (int b=0; b<CCSN_Prof_NBin; b++)
   {
      Table_R   [b] /= UNIT_L;
      Table_Dens[b] /= UNIT_D;
      Table_Velr[b] /= UNIT_V;
      Table_Pres[b] /= UNIT_P;
   }

} // FUNCTION : Load_IC_Prof_CCSN()



//-------------------------------------------------------------------------------------------------------
// Function    :  Record_CCSN
// Description :  Interface for invoking several functions for recording data and detecting core bounce
//-------------------------------------------------------------------------------------------------------
void Record_CCSN()
{

   if ( CCSN_Prob == CCSN )
   {
//    (1) check whether the core bounce occurs
      if ( ! CCSN_Is_PostBounce )
      {
         Detect_CoreBounce();

         if ( CCSN_Is_PostBounce )
         {
            CCSN_BounceTime = Time[0];

//          (1-1) record the bounce time
            if ( MPI_Rank == 0 )   Aux_Message( stdout, "Bounce time = %14.7e seconds !!\n", CCSN_BounceTime * UNIT_T );

            Record_CCSN_BounceTime();

//          (1-2) disable the deleptonization scheme, and enable the neutrino scheme
            SrcTerms.Deleptonization = false;

#           ifdef NEUTRINO_SCHEME
#              if   ( NEUTRINO_SCHEME == LIGHTBULB )
                  SrcTerms.Lightbulb = true;
                  if ( MPI_Rank == 0 )   Aux_Message( stdout, "Enable the lightbulb scheme !!\n" );
#              elif ( NEUTRINO_SCHEME == LEAKAGE )
                  SrcTerms.Leakage   = true;
                  if ( MPI_Rank == 0 )   Aux_Message( stdout, "Enable the leakage scheme !!\n" );
#              else
                  if ( MPI_Rank == 0 )   Aux_Message( stdout, "No NEUTRINO_SCHEME specified !!\n" );
#              endif
#           endif

            Src_Init();

//          initialize the dEdt_Nu and dYedt_Nu fields
            for (int lv=0; lv<NLEVEL; lv++)
            {
               Src_AdvanceDt( lv, Time[lv], Time[lv], 0.0, amr->FluSg[lv], amr->MagSg[lv], false, false );

               Buf_GetBufferData( lv, amr->FluSg[lv], amr->MagSg[lv], NULL_INT, DATA_GENERAL, _TOTAL, _MAG, Flu_ParaBuf, USELB_YES );
            }

//          (1-3) update OUTPUT_DT according to CCSN_Output_PB_Dt
            if ( CCSN_Output_PB_Dt > 0.0 )
            {
               OUTPUT_DT = CCSN_Output_PB_Dt;
               PRINT_RESET_PARA( OUTPUT_DT, FORMAT_REAL, "" );

//             update the next dump time in case the current step has already been dumped
               if ( OPT__OUTPUT_MODE == OUTPUT_CONST_DT )
                  DumpTime = round( Time[0]/OUTPUT_DT + 1.0 )*OUTPUT_DT;
            }

//          (1-4) forced output data at core bounce
            Output_DumpData( 2 );
         }
      } // if ( !CCSN_Is_PostBounce )


//    (2) compute shock radius
      if ( CCSN_Is_PostBounce )   Compute_ShockRadius();
   } // if ( CCSN_Prob == CCSN )


// (3) record various properties
   Record_CCSN_Properties();


// (4) record GW signals
#  ifdef GRAVITY
   if ( CCSN_Output_GW )
   {
      static real DumpTime_CCSN = NULL_REAL;

//    set the first dump time
      if ( DumpTime_CCSN == NULL_REAL )
      {
         if ( OPT__INIT != INIT_BY_RESTART  ||  OPT__RESTART_RESET )
            DumpTime_CCSN = Time[0];

         else
         {
            DumpTime_CCSN = (  int( Time[0] / CCSN_Output_GW_Dt ) + 1.0  ) * CCSN_Output_GW_Dt;

//          be careful about round-off errors
            if (   (  DumpTime_CCSN <= Time[0]  )                                                ||
                   (  Time[0] != 0.0 && fabs( (Time[0]-CCSN_Output_GW_Dt)/Time[0] ) < 1.0e-8  )  ||
                   (  Time[0] == 0.0 && fabs(  Time[0]-CCSN_Output_GW_Dt          ) < 1.0e-12 )      )
               DumpTime_CCSN += CCSN_Output_GW_Dt;
         }
      }

//    output data if the elapsed time > CCSN_Output_GW_Dt
      if ( Time[0] > DumpTime_CCSN )
      {
         Record_CCSN_GWSignal();
         DumpTime_CCSN += CCSN_Output_GW_Dt;
      }
   } // if ( CCSN_Output_GW )
#  endif

} // FUNCTION : Record_CCSN()



//-------------------------------------------------------------------------------------------------------
// Function    :  Mis_GetTimeStep_CCSN
// Description :  Interface for invoking several functions for estimating the evolution time-step
//                for CCSN simulations
//-------------------------------------------------------------------------------------------------------
double Mis_GetTimeStep_CCSN( const int lv, const double dTime_dt )
{

   double dt_CCSN = HUGE_NUMBER;

// collapse phase
   if ( ! CCSN_Is_PostBounce )
   {
      if ( SrcTerms.Deleptonization )
         dt_CCSN = fmin(  dt_CCSN, Mis_GetTimeStep_CoreCollapse( lv, dTime_dt )  );
   }

// postbounce phase
   else
   {
#     if ( NEUTRINO_SCHEME == LIGHTBULB  ||  NEUTRINO_SCHEME == LEAKAGE )
      if ( SrcTerms.Lightbulb  ||  SrcTerms.Leakage )
      {
         double dt_Neutrino = Mis_GetTimeStep_PostBounce( lv, dTime_dt );

         if ( dt_Neutrino < CCSN_Dt_PB_YeMode_DtThres  &&
              CCSN_Dt_PB_YeMode != CCSN_Dt_PB_YeMode_Fallback )
         {
            CCSN_Dt_PB_YeMode = CCSN_Dt_PB_YeMode_Fallback;
            PRINT_RESET_PARA( CCSN_Dt_PB_YeMode, FORMAT_INT, "" );
         }

         dt_CCSN = fmin( dt_CCSN, dt_Neutrino );

      }
#     endif
   }


   return dt_CCSN;

} // FUNCTION : Mis_GetTimeStep_CCSN()



//-------------------------------------------------------------------------------------------------------
// Function    :  Flag_CCSN
// Description :  Check if the element (i,j,k) of the input data satisfies the user-defined flag criteria
//
// Note        :  1. Invoked by "Flag_Check" using the function pointer "Flag_User_Ptr"
//                   --> The function pointer may be reset by various test problem initializers, in which case
//                       this function will become useless
//                2. Enabled by the runtime option "OPT__FLAG_USER"
//
// Parameter   :  i,j,k     : Indices of the target element in the patch ptr[ amr->FluSg[lv] ][lv][PID]
//                lv        : Refinement level of the target patch
//                PID       : ID of the target patch
//                Threshold : User-provided threshold for the flag operation, which is loaded from the
//                            file "Input__Flag_User"
//                            In order of radius_min, radius_max, threshold_dens
//
// Return      :  "true"  if the flag criteria are satisfied
//                "false" if the flag criteria are not satisfied
//-------------------------------------------------------------------------------------------------------
bool Flag_CCSN( const int i, const int j, const int k, const int lv, const int PID, const double *Threshold )
{

   bool Flag = false;

   if ( !CCSN_Is_PostBounce  )
   {
      Flag |= Flag_CoreCollapse( i, j, k, lv, PID, Threshold );
      if ( Flag )    return Flag;
   }

   else
   {
      if ( SrcTerms.Lightbulb  ||  SrcTerms.Leakage )
      {
         Flag |= Flag_PostBounce( i, j, k, lv, PID, Threshold );
         if ( Flag )    return Flag;
      }

   }


   return Flag;

} // FUNCTION : Flag_CCSN



//-------------------------------------------------------------------------------------------------------
// Function    :  End_CCSN
// Description :  Free memory before terminating the program
//
// Note        :  1. Linked to the function pointer "End_User_Ptr" to replace "End_User()"
//
// Parameter   :  None
//-------------------------------------------------------------------------------------------------------
void End_CCSN()
{

   delete [] CCSN_Prof;   CCSN_Prof = NULL;

} // FUNCTION : End_CCSN
#endif // #if ( MODEL == HYDRO )



//-------------------------------------------------------------------------------------------------------
// Function    :  Init_TestProb_Hydro_CCSN
// Description :  Test problem initializer
//
// Note        :  None
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Init_TestProb_Hydro_CCSN()
{

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "%s ...\n", __FUNCTION__ );


// validate the compilation flags and runtime parameters
   Validate();


#  if ( MODEL == HYDRO )
// set the problem-specific runtime parameters
   SetParameter();

// load initial condition from file
   if ( OPT__INIT != INIT_BY_RESTART )   Load_IC_Prof_CCSN();

// set the function pointers of various problem-specific routines
   Init_Function_User_Ptr    = SetGridIC;
   Flag_Region_Ptr           = Flag_Region_CCSN;
   Aux_Record_User_Ptr       = Record_CCSN;
   End_User_Ptr              = End_CCSN;

#  if ( EOS == EOS_NUCLEAR  &&  NUC_TABLE_MODE == NUC_TABLE_MODE_TEMP )
   Flu_ResetByUser_Func_Ptr  = Flu_ResetByUser_CCSN;
#  endif

#  ifdef SUPPORT_HDF5
   Output_HDF5_InputTest_Ptr = LoadInputTestProb;
   Output_HDF5_UserPara_Ptr  = Output_HDF5_UserPara_CCSN;
#  endif

#  ifdef MHD
   if ( OPT__INIT_BFIELD_BYVECPOT == INIT_MAG_BYVECPOT_FUNC )
   {
      switch ( CCSN_Mag )
      {
         case Liu2008   : Init_BField_ByVecPot_User_Ptr = SetBFieldIC_VecPot_Liu2008;     break;
         case Suwa2007  : Init_BField_ByVecPot_User_Ptr = SetBFieldIC_VecPot_Suwa2007;    break;
         case Varma2021 : Init_BField_ByVecPot_User_Ptr = SetBFieldIC_VecPot_Varma2021;   break;
         default        : Aux_Error( ERROR_INFO, "unsupported CCSN_Mag (%d) !!\n", CCSN_Mag );
      }
   }

   else
   {
      switch ( CCSN_Mag )
      {
         case Liu2008   : Init_Function_BField_User_Ptr = SetBFieldIC_Liu2008;                                    break;
         case Suwa2007  : Init_Function_BField_User_Ptr = SetBFieldIC_Suwa2007;                                   break;
         case Varma2021 : Aux_Error( ERROR_INFO, "unsupported. use OPT__INIT_BFIELD_BYVECPOT = 2 instead.\n" );   break;
         default        : Aux_Error( ERROR_INFO, "unsupported CCSN_Mag (%d) !!\n", CCSN_Mag );
      }
   }
#  endif // #if MHD

   if ( CCSN_Prob == CCSN )
   {
      Flag_User_Ptr            = Flag_CCSN;
      Mis_GetTimeStep_User_Ptr = Mis_GetTimeStep_CCSN;
   }
#  endif // #if ( MODEL == HYDRO )


   if ( MPI_Rank == 0 )    Aux_Message( stdout, "%s ... done\n", __FUNCTION__ );

} // FUNCTION : Init_TestProb_Hydro_CCSN



#ifdef SUPPORT_HDF5
//-------------------------------------------------------------------------------------------------------
// Function    :  LoadField
// Description :  Load a single field from the input compound dataset
//
// Note        :  1. This function works for arbitrary datatype (int, float, char, 1D array ...)
//                2. Memory must be allocated for FieldPtr in advance with sufficient size (except for "char *")
//                3. For loading a string, which has (type(FieldPtr) = (char *)), the memory must be freed
//                   manually by calling free()
//
// Parameter   :  FieldName        : Name of the target field
//                FieldPtr         : Pointer to store the retrieved data
//                H5_SetID_Target  : HDF5 dataset  ID of the target compound variable
//                H5_TypeID_Target : HDF5 datatype ID of the target compound variable
//
// Return      :  Success/fail <-> 0/<0
//-------------------------------------------------------------------------------------------------------
herr_t LoadField( const char *FieldName, void *FieldPtr,
                  const hid_t H5_SetID_Target, const hid_t H5_TypeID_Target )
{

   int    H5_FieldIdx;
   size_t H5_FieldSize;
   hid_t  H5_TypeID_Field;    // datatype ID of the target field in the compound variable
   hid_t  H5_TypeID_Load;     // datatype ID for loading the target field
   herr_t H5_Status;


// load
   H5_FieldIdx = H5Tget_member_index( H5_TypeID_Target, FieldName );

   if ( H5_FieldIdx >= 0 )
   {
      H5_TypeID_Field  = H5Tget_member_type( H5_TypeID_Target, H5_FieldIdx );
      H5_FieldSize     = H5Tget_size( H5_TypeID_Field );

      H5_TypeID_Load   = H5Tcreate( H5T_COMPOUND, H5_FieldSize );
      H5_Status        = H5Tinsert( H5_TypeID_Load, FieldName, 0, H5_TypeID_Field );

      H5_Status        = H5Dread( H5_SetID_Target, H5_TypeID_Load, H5S_ALL, H5S_ALL, H5P_DEFAULT, FieldPtr );
      if ( H5_Status < 0 )    Aux_Error( ERROR_INFO, "failed to load the field \"%s\" !!\n", FieldName );

      H5_Status        = H5Tclose( H5_TypeID_Field );
      H5_Status        = H5Tclose( H5_TypeID_Load  );
   }

   else
   {
      Aux_Error( ERROR_INFO, "target field \"%s\" does not exist in the restart file !!\n", FieldName );
      return -1;
   } // if ( H5_FieldIdx >= 0 ) ... else ...

   return 0;

} // FUNCTION : LoadField
#endif
