MODULE YOMCLRADLID

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE

LOGICAL             :: LECLRAD              ! .TRUE. if cloud radar observations
LOGICAL             :: LECLLID              ! .TRUE. if cloud lidar observations
LOGICAL             :: LECLRADBIAS          ! .TRUE. if bias correction done for 
                                            !           cloud radar obs
LOGICAL             :: LECLLIDBIAS          ! .TRUE. if bias correction done for 
                                            !           cloud lidar obs
LOGICAL             :: LECLVCORR            ! .TRUE. if vertical error correlation
                                            !           done for cloud radar/lidar obs
                                            
      

REAL (KIND=JPRB)    :: RESFRAD              ! obs.error scalling factor for radar
REAL (KIND=JPRB)    :: RESFLID              ! obs.error scalling factor for lidar
REAL (KIND=JPRB)    :: RVCORR1              ! vertical error correlation coefficient
REAL (KIND=JPRB)    :: RVCORR2              ! vertical error correlation exponent

INTEGER(KIND=JPIM)  :: NSCRRAD              ! type of additional screening 
                                            ! applied for radar:
                                            ! 1 = screening based on cl.fraction
                                            ! 2 = ...
INTEGER(KIND=JPIM)  :: NSCRLID              ! type of additional screening 
                                            ! applied for lidar:
                                            ! 1 = screening based on cl.fraction
                                            ! 2 = ...
                                         
TYPE RADLID_PHYS_TYPE
  INTEGER(KIND=JPIM) :: NLEVELS             ! number of atmospheric levels

  REAL   (KIND=JPRB), POINTER :: P   (:)    ! full-level model pressure (hPa)
  REAL   (KIND=JPRB), POINTER :: PH  (:)    ! half-level model pressure (hPa)
  REAL   (KIND=JPRB), POINTER :: Z   (:)    ! geopotential (m2/(s2))
  REAL   (KIND=JPRB), POINTER :: T   (:)    ! temperature (K)
  REAL   (KIND=JPRB), POINTER :: Q   (:)    ! specific humidity (kg/kg)
  REAL   (KIND=JPRB), POINTER :: RFL (:)    ! stratiform rain flux (kg/(m2))
  REAL   (KIND=JPRB), POINTER :: SFL (:)    ! stratiform snow flux (kg/(m2))
  REAL   (KIND=JPRB), POINTER :: CRFL (:)   ! convective rain flux (kg/(m2))
  REAL   (KIND=JPRB), POINTER :: CSFL (:)   ! convective snow flux (kg/(m2))
  REAL   (KIND=JPRB), POINTER :: CWC (:)    ! cloud liq.water mixing ratio(kg/kg)
  REAL   (KIND=JPRB), POINTER :: CIC (:)    ! ice water mixing ratio (kg/kg)
  REAL   (KIND=JPRB), POINTER :: CC  (:)    ! cloud cover (0-1)
  REAL   (KIND=JPRB), POINTER :: PFRC (:)   ! stratiform precip fraction (0-1)
END TYPE RADLID_PHYS_TYPE

TYPE RADLID_PHYSDIAG_TYPE
  INTEGER(KIND=JPIM) :: NLEVELS             ! number of atmospheric levels

  REAL   (KIND=JPRB), POINTER :: CWAT (:)   ! liquid water content
  REAL   (KIND=JPRB), POINTER :: CICE (:)   ! ice water content
  REAL   (KIND=JPRB), POINTER :: CRAIN(:)   ! rain water content - convection
  REAL   (KIND=JPRB), POINTER :: CSNOW(:)   ! snow water content - convection
  REAL   (KIND=JPRB), POINTER :: SRAIN(:)   ! rain water content - stratiform
  REAL   (KIND=JPRB), POINTER :: SSNOW(:)   ! snow water content - stratiform
END TYPE RADLID_PHYSDIAG_TYPE

TYPE RAD_CLREF_TYPE
  INTEGER (KIND=JPIM) :: NLEVRAD            ! number of vert.levels for cl.radar
  INTEGER (KIND=JPIM), POINTER :: SCREEN (:) ! screening flag

  INTEGER (KIND=JPIM) :: OBTIME             ! observation time (HHMMSS) 
  INTEGER (KIND=JPIM) :: OBDATE             ! observation date (YYYYMMDD)
  REAL    (KIND=JPRB) :: LAT                ! observation latitude (degrees)
  REAL    (KIND=JPRB) :: LON                ! observation longitude (degrees)

  INTEGER (KIND=JPIM) :: MAPOMM             ! mapping index to access GOM arrays
  INTEGER (KIND=JPIM) :: JROF               ! model gridpoint index
  INTEGER (KIND=JPIM) :: PROC               ! PE associated with that gridpoint

  REAL    (KIND=JPRB), POINTER :: OBS (:)   ! obs.cl.rad.reflect. (dBZ)
  REAL    (KIND=JPRB), POINTER :: FW  (:)   ! model.cl.rad.reflect. (dBZ)
  REAL    (KIND=JPRB), POINTER :: TL  (:)   ! model.cl.rad.refl. - perturbation
  REAL    (KIND=JPRB), POINTER :: AD  (:)   ! model.cl.rad.refl. - gradient
  REAL    (KIND=JPRB), POINTER :: BIAS(:)   ! observation bias (dB)
  REAL    (KIND=JPRB), POINTER :: STDV(:)   ! standard deviation of observations
  REAL    (KIND=JPRB), POINTER :: IOERR(:)  ! instrument error
  REAL    (KIND=JPRB), POINTER :: OERR(:)   ! observation error (dB)
  REAL    (KIND=JPRB), POINTER :: ROERR(:)  ! representativity obs error (dB)
  REAL    (KIND=JPRB), POINTER :: CF(:)     ! superob cloud fraction
  REAL    (KIND=JPRB), POINTER :: NOBS(:)   ! number of observations in superob
END TYPE RAD_CLREF_TYPE

TYPE LID_CLBSC_TYPE
  INTEGER (KIND=JPIM) :: NLEVLID            ! number of vert.levels for cl.lidar
  INTEGER (KIND=JPIM), POINTER :: SCREEN (:)  ! screening flag
  INTEGER (KIND=JPIM) :: OBDATE             ! observation date (YYYYMMDD)
  INTEGER (KIND=JPIM) :: OBTIME             ! observation time (HHMMSS) 
  REAL    (KIND=JPRB) :: LAT                ! observation latitude (degrees)
  REAL    (KIND=JPRB) :: LON                ! observation longitude (degrees)

  INTEGER (KIND=JPIM) :: MAPOMM             ! mapping index to access GOM arrays
  INTEGER (KIND=JPIM) :: JROF               ! model gridpoint index
  INTEGER (KIND=JPIM) :: PROC               ! PE associated with that gridpoint

  REAL    (KIND=JPRB), POINTER :: OBS (:)   ! obs.cl.rad.reflect. (km-1 sr-1)
  REAL    (KIND=JPRB), POINTER :: FW  (:)   ! model.cl.rad.reflect. (km-1 sr-1)
  REAL    (KIND=JPRB), POINTER :: TL  (:)   ! model.cl.rad.refl. - perturbation
  REAL    (KIND=JPRB), POINTER :: AD  (:)   ! model.cl.rad.refl. - gradient
  REAL    (KIND=JPRB), POINTER :: BIAS(:)   ! observation bias (km-1 sr-1)
  REAL    (KIND=JPRB), POINTER :: STDV(:)   ! standard deviation of observations
  REAL    (KIND=JPRB), POINTER :: IOERR(:)  ! instrument error
  REAL    (KIND=JPRB), POINTER :: OERR(:)   ! observation error (km-1 sr-1)
  REAL    (KIND=JPRB), POINTER :: ROERR(:)  ! representativity obs error (km-1 sr-1)
  REAL    (KIND=JPRB), POINTER :: CF(:)     ! superob cloud fraction
  REAL    (KIND=JPRB), POINTER :: NOBS(:)   ! number of observations in superob
END TYPE LID_CLBSC_TYPE

! Status code bitfield for cloud radar reflectivity
INTEGER (KIND=JPIM), PARAMETER :: &
 & NRAD_CLREF_ACTIVE        = 0 , & ! Observation active if no other bits set
 & NRAD_CLREF_OBS           = 1 , & ! Observed clref out of bounds
 & NRAD_CLREF_NEGATIVE_Q    = 2 , & ! Negative Q in model profile
 & NRAD_CLREF_NO_OBS        = 3 , & ! No obs for this grid point (GP-space only)
 & NRAD_CLREF_NO_GRID       = 4 , & ! No grid point for this obs
 & NRAD_CLREF_PASSIVE       = 5 , & ! Passive observation
 & NRAD_CLREF_MISSING       = 6 , & ! Observation value is missing (=RMDI)
 & NRAD_CLREF_LAST_TIMESTEP = 7 , & ! Last timestep,when TL/AD gp model doesn't run
 & NRAD_CLREF_FG_DEPARTURE  = 8 , & ! FG departure outside limit 
 & NRAD_CLREF_LOW_CF        = 9 , & ! Low model or obs cloud fraction
 & NRAD_CLREF_MSCAT         = 10, & ! Multiple-scattering
 & NRAD_CLREF_FG_LOW        = 11, & ! Low FG value (below sensitivity)
 & NRAD_CLREF_VERT_THIN     = 12    ! Thinned in vertical

! Signalling flags don't indicate a failure
INTEGER (KIND=JPIM), PARAMETER :: SIGNALLING_R = &
 & IBSET(0,NRAD_CLREF_ACTIVE) + IBSET(0,NRAD_CLREF_PASSIVE) 

! The following list of "non-serious errors" are ones for which we would
! still like to calculate FG and analysis departures, for monitoring purposes.
INTEGER (KIND=JPIM), PARAMETER :: NOTSERIOUS_R = SIGNALLING_R &
 & + IBSET(0,NRAD_CLREF_LOW_CF) + IBSET(0,NRAD_CLREF_FG_DEPARTURE) &
 & + IBSET(0,NRAD_CLREF_VERT_THIN)

! The following list contains statuses for which no departures should be
! calculated, but which should not cause rejection of the whole observation
INTEGER (KIND=JPIM), PARAMETER :: NOREJECTOBS_R = &
 & IBSET(0,NRAD_CLREF_MISSING) + IBSET(0,NRAD_CLREF_NO_OBS) &
 & + IBSET(0,NRAD_CLREF_OBS)

! Status code bitfield for cloud lidar backscatter
INTEGER (KIND=JPIM), PARAMETER :: &
 & NLID_CLBSC_ACTIVE        = 0 , & ! Observation active if no other bits set
 & NLID_CLBSC_OBS           = 1 , & ! Observed clbsc out of bounds
 & NLID_CLBSC_NEGATIVE_Q    = 2 , & ! Negative Q in model profile
 & NLID_CLBSC_NO_OBS        = 3 , & ! No obs for this grid point (GP-space only)
 & NLID_CLBSC_NO_GRID       = 4 , & ! No grid point for this obs
 & NLID_CLBSC_PASSIVE       = 5 , & ! Passive observation
 & NLID_CLBSC_MISSING       = 6 , & ! Observation value is missing (=RMDI)
 & NLID_CLBSC_LAST_TIMESTEP = 7 , & ! Last timestep,when TL/AD gp model doesn't run
 & NLID_CLBSC_FG_DEPARTURE  = 8 , & ! FG departure outside limit 
 & NLID_CLBSC_LOW_CF        = 9 , & ! Low model or obs cloud fraction
 & NLID_CLBSC_MSCAT         = 10, & ! Multiple-scattering
 & NLID_CLBSC_FG_LOW        = 11, & ! Low FG value (below sensitivity)
 & NLID_CLBSC_VERT_THIN     = 12, & ! Thinned in vertical
 & NLID_CLBSC_ATT_HIGH      = 13    ! Excessive attenuation

! Signalling flags don't indicate a failure
INTEGER (KIND=JPIM), PARAMETER :: SIGNALLING_L = &
 & IBSET(0,NLID_CLBSC_ACTIVE) + IBSET(0,NLID_CLBSC_PASSIVE) 

! The following list of "non-serious errors" are ones for which we would
! still like to calculate FG and analysis departures, for monitoring purposes.
INTEGER (KIND=JPIM), PARAMETER :: NOTSERIOUS_L = SIGNALLING_L &
 & + IBSET(0,NLID_CLBSC_LOW_CF) + IBSET(0,NLID_CLBSC_FG_DEPARTURE) &
 & + IBSET(0,NLID_CLBSC_VERT_THIN)

! The following list contains statuses for which no departures should be
! calculated, but which should not cause rejection of the whole observation
INTEGER (KIND=JPIM), PARAMETER :: NOREJECTOBS_L = &
 & IBSET(0,NLID_CLBSC_MISSING) + IBSET(0,NLID_CLBSC_NO_OBS) &
 & + IBSET(0,NLID_CLBSC_OBS)

! ---------------------------------------------------------------------

CONTAINS
 
! ---------------------------------------------------------------------

FUNCTION RAD_CLREF_OK (KSTATUS) 

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: RAD_CLREF_OK

RAD_CLREF_OK = KSTATUS == IBSET(0,NRAD_CLREF_ACTIVE)  &
   &  .OR. KSTATUS == IBSET(IBSET(0,NRAD_CLREF_ACTIVE),NRAD_CLREF_PASSIVE) 

END FUNCTION RAD_CLREF_OK

! ---------------------------------------------------------------------

FUNCTION RAD_CLREF_SERIOUS (KSTATUS)

! Test status flag to see if observation has "serious" errors.
! No FG departure should be computed in these cases.

INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: RAD_CLREF_SERIOUS

INTEGER (KIND=JPIM) :: ISERIOUS_MASK

ISERIOUS_MASK  = NOT( NOTSERIOUS_R )
RAD_CLREF_SERIOUS = IAND(KSTATUS, ISERIOUS_MASK) /= 0 

END FUNCTION RAD_CLREF_SERIOUS 

! ---------------------------------------------------------------------

FUNCTION RAD_CLREF_REJECTOBS (KSTATUS)

! Test status flag to see if observation has errors in some levels
! that should cause rejection of the whole observation.

INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: RAD_CLREF_REJECTOBS

INTEGER (KIND=JPIM) :: IREJECTOBS_MASK

IREJECTOBS_MASK  = NOT(IOR(NOTSERIOUS_R,NOREJECTOBS_R)) 
RAD_CLREF_REJECTOBS = IAND(KSTATUS, IREJECTOBS_MASK) /= 0 

END FUNCTION RAD_CLREF_REJECTOBS

! ---------------------------------------------------------------------

FUNCTION LID_CLBSC_OK (KSTATUS)

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: LID_CLBSC_OK

LID_CLBSC_OK = KSTATUS == IBSET(0,NLID_CLBSC_ACTIVE)  &
   &  .OR. KSTATUS == IBSET(IBSET(0,NLID_CLBSC_ACTIVE),NLID_CLBSC_PASSIVE) 

END FUNCTION LID_CLBSC_OK

! ---------------------------------------------------------------------

FUNCTION LID_CLBSC_SERIOUS (KSTATUS)

! Test status flag to see if observation has "serious" errors.
! No FG departure should be computed in these cases.

INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: LID_CLBSC_SERIOUS

INTEGER (KIND=JPIM) :: ISERIOUS_MASK

ISERIOUS_MASK  = NOT( NOTSERIOUS_L )
LID_CLBSC_SERIOUS = IAND(KSTATUS, ISERIOUS_MASK) /= 0 

END FUNCTION LID_CLBSC_SERIOUS 

! ---------------------------------------------------------------------

FUNCTION LID_CLBSC_REJECTOBS (KSTATUS)

! Test status flag to see if observation has errors in some levels
! that should cause rejection of the whole observation.

INTEGER (KIND=JPIM), INTENT (IN) :: KSTATUS
LOGICAL                          :: LID_CLBSC_REJECTOBS

INTEGER (KIND=JPIM) :: IREJECTOBS_MASK

IREJECTOBS_MASK  = NOT(IOR(NOTSERIOUS_L,NOREJECTOBS_L)) 
LID_CLBSC_REJECTOBS = IAND(KSTATUS, IREJECTOBS_MASK) /= 0 

END FUNCTION LID_CLBSC_REJECTOBS

! ---------------------------------------------------------------------

END MODULE YOMCLRADLID
