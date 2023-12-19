MODULE YOMCLDDET

USE PARKIND1, ONLY  : JPIM, JPRB
USE RTTOV_CONST , ONLY  : INST_ID_AIRS, INST_ID_GIIRS 

IMPLICIT NONE

SAVE

! Sets up structures to be used in processing of AIRS and IASI.

! 1st Feb 2006   Original Version    A. Collard.
! 19-Nov-2014    C. Lupu      Updates to sensors and platform lists from rttov_consts
! 07-Sep-2016    R. Eresmaa   Add trace-gas detection and observation-based cloud detection
! 24-Feb-2017    R. Eresmaa   Add the mid-tropospheric channel rank separator
! 18-Feb-2019    R. Eresmaa   Cleaning to only deal with cloud detection here.
! 11-07-2019     C. Burrows   Increase maximum instrument number in anticipation of GIIRS

INTEGER(KIND=JPIM), PARAMETER :: JP__DIGITAL_FILTER = 1

INTEGER(KIND=JPIM), PARAMETER :: JP__MIN_SENSOR_INDEX = INST_ID_AIRS
INTEGER(KIND=JPIM), PARAMETER :: JP__MAX_SENSOR_INDEX = INST_ID_GIIRS

TYPE CLOUD_DETECT_TYPE
   INTEGER(KIND=JPIM)          :: M__SENSOR                     ! Unique ID for sensor
   INTEGER(KIND=JPIM)          :: N__FILTER_METHOD              ! Averaging filter for 
                                                                ! cloud detection
   INTEGER(KIND=JPIM)          :: N__NUM_BANDS                  ! Number of cloud detection
                                                                ! bands
   INTEGER(KIND=JPIM),POINTER  :: N__GRADCHKINTERVAL(:)=>NULL() ! Window used in 
                                                                ! gradient calculation
   INTEGER(KIND=JPIM),POINTER  :: N__BAND_SIZE(:)=>NULL()       ! No. of chans in each band
   INTEGER(KIND=JPIM),POINTER  :: N__BANDS(:,:)=>NULL()         ! List of chans in bands
   INTEGER(KIND=JPIM),POINTER  :: N__WINDOW_WIDTH(:)=>NULL()    ! List of filter window 
                                                                ! widths per band
   INTEGER(KIND=JPIM),POINTER  :: N__WINDOW_BOUNDS(:,:)=>NULL() ! Channels to use for 
                                                                ! quick exit spectral gradient check
   INTEGER(KIND=JPIM),POINTER  :: N__BANDTOUSE(:)=>NULL()       ! Which band to use for cloud 
                                                                ! height (used in cross-band)

   LOGICAL  :: L__DO_QUICK_EXIT       ! Allow quick exit
   LOGICAL  :: L__DO_CROSSBAND        ! Cross band cloud detection

   ! N.B. The next two could be extended to band arrays 
   REAL(KIND=JPRB),POINTER  :: R__BT_THRESHOLD(:)=>NULL()   ! BT threshold for 
                                                            ! cloud  contamination
   REAL(KIND=JPRB),POINTER  :: R__GRAD_THRESHOLD(:)=>NULL() ! Gradient threshold for 
                                                            ! cloud contamination
   REAL(KIND=JPRB),POINTER  :: R__WINDOW_GRAD_THRESHOLD(:)=>NULL() ! Window gradient 
                                                            ! threshold for quick exit test 
   REAL(KIND=JPRB)          :: R__MIDTROP_THRESHOLD         ! Vertical rank separator for
                                                            ! upper-/lower-tropospheric channels

   ! Imager cloud detection parameters

   LOGICAL  :: L__DO_IMAGER_CLOUD_DETECTION

   INTEGER(KIND=JPIM)          :: N__NUM_IMAGER_CHANS
   INTEGER(KIND=JPIM)          :: N__NUM_IMAGER_CLUSTERS
   INTEGER(KIND=JPIM),POINTER  :: N__IMAGER_CHANS(:)=>NULL()

   REAL(KIND=JPRB),POINTER     :: R__STDDEV_THRESHOLD(:)=>NULL() 
   REAL(KIND=JPRB)             :: R__COVERAGE_THRESHOLD
   REAL(KIND=JPRB)             :: R__FG_DEPARTURE_THRESHOLD

END TYPE CLOUD_DETECT_TYPE
    
TYPE(CLOUD_DETECT_TYPE) :: &
&             S__CLOUD_DETECT_SETUP(JP__MIN_SENSOR_INDEX:JP__MAX_SENSOR_INDEX)


END MODULE YOMCLDDET
