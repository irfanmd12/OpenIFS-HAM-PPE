MODULE YOMAERDET

USE PARKIND1, ONLY  : JPIM, JPRB
USE RTTOV_CONST , ONLY  : INST_ID_AIRS, INST_ID_GIIRS 

IMPLICIT NONE

SAVE

! Sets up structures to be used in processing of AIRS and IASI.

! 1st Feb 2006   Original Version    J. Letertre-Danczak
! 7th Jan 2019   Allow for channel-specific rejections.  R. Eresmaa
! 4th May 2020   Aerosol type classification.  R. Eresmaa

INTEGER(KIND=JPIM), Parameter :: JP__Min_Sensor_Index = INST_ID_AIRS
INTEGER(KIND=JPIM), Parameter :: JP__Max_Sensor_Index = INST_ID_GIIRS

TYPE Aerosol_Detect_Type
   INTEGER(KIND=JPIM)          :: M__Sensor        ! Unique ID for sensor

   INTEGER(KIND=JPIM) :: N__Num_Aerosol_Tests

   INTEGER(KIND=JPIM), POINTER :: N__Num_Regression(:)=>NULL()
   INTEGER(KIND=JPIM), POINTER :: N__Num_Aerosol_Chans(:)=>NULL()

   INTEGER(KIND=JPIM), POINTER :: N__Aerosol_Chans(:,:)=>NULL()
   INTEGER(KIND=JPIM)          :: N__Mean_Aerosol_Chans
   REAL(KIND=JPRB),POINTER     :: R__Aerosol_TBD(:,:)=>NULL()
   REAL(KIND=JPRB),POINTER     :: R__coef_AOD(:,:)=>NULL()

   ! Coefficients restricting the rejections to affected channels
   REAL(KIND=JPRB)             :: R__Rank_Thres_Coeff(3)
   REAL(KIND=JPRB)             :: R__Unclassified_Threshold
   REAL(KIND=JPRB)             :: R__LSM_Threshold

END TYPE Aerosol_Detect_Type
    
TYPE(Aerosol_Detect_Type) :: &
&             S__Aerosol_Detect_Setup(JP__Min_Sensor_Index:JP__Max_Sensor_Index)


END MODULE YOMAERDET
