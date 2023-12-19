MODULE YOMTRGASDET

USE PARKIND1, ONLY  : JPIM, JPRB
USE RTTOV_CONST, ONLY : INST_ID_AIRS, INST_ID_GIIRS

IMPLICIT NONE

SAVE

! Sets up structures to be used in trace gas detection for IR sounders.

! 18/02/2019   Original Version        R. Eresmaa
! 01/05/2020   Use both Obs and O-B differences.   R. Eresmaa
! 04/05/2020   Extend to cover GIIRS.  R. Eresmaa

INTEGER(KIND=JPIM), PARAMETER :: JP__MIN_SENSOR_INDEX = INST_ID_AIRS
INTEGER(KIND=JPIM), PARAMETER :: JP__MAX_SENSOR_INDEX = INST_ID_GIIRS

TYPE TRACE_GAS_DETECT_TYPE
   INTEGER(KIND=JPIM)          :: M__SENSOR        ! Unique ID for sensor

   LOGICAL                     :: L__DO_TRACE_GAS_DETECTION  ! Allow trace gas detection

   INTEGER(KIND=JPIM)          :: N__NUM_TRACE_GAS_CHECKS    ! No. of trace gases to be checked
   INTEGER(KIND=JPIM),POINTER  :: N__NUM_TRACER_CHANNELS(:)  ! No. of gas-sensitive channels
   INTEGER(KIND=JPIM),POINTER  :: N__TRACER_CHANNELS(:,:)    ! Gas-sensitive channels
   INTEGER(KIND=JPIM),POINTER  :: N__NUM_CONTROL_CHANNELS(:) ! No. of control channels
   INTEGER(KIND=JPIM),POINTER  :: N__CONTROL_CHANNELS(:,:)   ! Control channels
   INTEGER(KIND=JPIM),POINTER  :: N__NUM_FLAGGED_CHANNELS(:) ! No. of affected channels
   INTEGER(KIND=JPIM),POINTER  :: N__FLAGGED_CHANNELS(:,:)   ! Affected channels

   REAL(KIND=JPRB),POINTER     :: R__D_OBS_THRESHOLD(:)      ! Obs Tb difference threshold
   REAL(KIND=JPRB),POINTER     :: R__D_DEP_THRESHOLD(:)      ! Departure difference threshold

END TYPE TRACE_GAS_DETECT_TYPE

TYPE(TRACE_GAS_DETECT_TYPE) :: &
&    S__TRACE_GAS_DETECT_SETUP(JP__MIN_SENSOR_INDEX:JP__MAX_SENSOR_INDEX)

END MODULE YOMTRGASDET
