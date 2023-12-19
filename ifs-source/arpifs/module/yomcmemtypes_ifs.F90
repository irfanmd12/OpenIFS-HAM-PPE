! Copyright 2006-2019 ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
!
! In applying this licence, ECMWF does not waive the privileges and immunities granted to it by
! virtue of its status as an intergovernmental organisation nor does it submit to any jurisdiction.
!=====================================================================================================

! Purpose :
! -------
!   Type of CMEM used in the IFS
!-----------------------------------------------------------------------------------------------------

MODULE YOMCMEMTYPES_IFS

USE PARKIND1,       ONLY: JPIM, JPRB
USE YOMCMEMTYPES,   ONLY: CMEM_CONF_TYPE
USE YOMCMEMPAR,     ONLY: JPCPOLLEN
USE YOMCMEMPAR_IFS, ONLY: NMAX_CH

IMPLICIT NONE
SAVE


TYPE CMEM_IFS_CONF_EXT_TYPE
  LOGICAL                  :: LECMEM_ACTIVE ! Execute CMEM
  LOGICAL                  :: LUSE_TEFF     ! Use effective temperature for RTTOV as skin temperature
  INTEGER(KIND=JPIM)       :: CH_ID         ! Channel ID 
  CHARACTER(LEN=JPCPOLLEN) :: POL           ! Polaraization character ID ('H' or 'V') 
END TYPE CMEM_IFS_CONF_EXT_TYPE


TYPE CMEM_IFS_CONF_MW_ID_TYPE
  LOGICAL                      :: LECMEM_ACTIVE         ! active flag for sat-sensor.
  INTEGER(KIND=JPIM)           :: SATSERIES             ! satellite series number.    e.g. NOAA=1, DMSP=2, etc.
  INTEGER(KIND=JPIM)           :: SATID                 ! satellite platform ID.      e.g. NOAA-17=17, F-15=15. 
  INTEGER(KIND=JPIM)           :: SENSID                ! sensor ID.                  e.g. SSMI=6, TMI=9, AMSUA=3.
  INTEGER(KIND=JPIM)           :: NCHANNELS             ! No of channels on sensor.   e.g. SSMI=7, AMSUB=5.
  TYPE(CMEM_CONF_TYPE)         :: CH_CONF    (NMAX_CH)  ! CMEM configuration for each channel.
  TYPE(CMEM_IFS_CONF_EXT_TYPE) :: CH_CONF_EXT(NMAX_CH)  ! CMEM configuration for each channel.
END TYPE CMEM_IFS_CONF_MW_ID_TYPE


TYPE CMEM_IFS_RAD_TYPE
  REAL   (KIND=JPRB) :: EMISSV  ! Emissivity at V pol  
  REAL   (KIND=JPRB) :: EMISSH  ! Emissivity at H pol 
  REAL   (KIND=JPRB) :: TBTOAV  ! TB at V pol 
  REAL   (KIND=JPRB) :: TBTOAH  ! TB at H pol
  REAL   (KIND=JPRB) :: TEFF_V  ! Effective temperature at V pol 
  REAL   (KIND=JPRB) :: TEFF_H  ! Effective temperature at H pol
  REAL   (KIND=JPRB) :: TB_AUP  ! TB atm upward  
  REAL   (KIND=JPRB) :: TAUVGV  ! Tau veg at V pol 
  REAL   (KIND=JPRB) :: TAUVGH  ! Tau veg at H pol
  REAL   (KIND=JPRB) :: BPA_HI  ! B parameter for high veg 
  REAL   (KIND=JPRB) :: BPA_LO  ! B parameter for low veg 
  REAL   (KIND=JPRB) :: VWC_HI  ! VWC of high veg
  REAL   (KIND=JPRB) :: VWC_LO  ! VWC of low veg 
  REAL   (KIND=JPRB) :: VWCSUM  ! Sum of VWC 
  REAL   (KIND=JPRB) :: WP_PAR  ! Wilting point soil moisture
  REAL   (KIND=JPRB) :: FFRAC1  ! Bare soil fraction (without snow)
  REAL   (KIND=JPRB) :: FFRAC3  ! Low veg fraction (without snow) 
  REAL   (KIND=JPRB) :: FH_PAR  ! Roughness param h
  REAL   (KIND=JPRB) :: FRBARE  ! Bare soil fraction 
  REAL   (KIND=JPRB) :: FSAND   ! Sand fraction
  REAL   (KIND=JPRB) :: FCLAY   ! Clay fraction
END TYPE CMEM_IFS_RAD_TYPE 


TYPE CMEM_IFS_PHYS_TYPE
  INTEGER(KIND=JPIM)          :: NLEVELSUR ! number of surface levels
  REAL   (KIND=JPRB), POINTER :: LON       ! longitude 
  REAL   (KIND=JPRB), POINTER :: LAT       ! latitude 
                                           ! prognostic/diagnostic meteo variables 
  REAL   (KIND=JPRB), POINTER :: SM(:)     !   soil moisture 
  REAL   (KIND=JPRB), POINTER :: ST(:)     !   soil temperature
  REAL   (KIND=JPRB), POINTER :: SKT       !   skin temperature
  REAL   (KIND=JPRB), POINTER :: T2M       !   2m   temperature
  REAL   (KIND=JPRB), POINTER :: TLK       !   mixed-layer lake temperature
  REAL   (KIND=JPRB), POINTER :: SNDT      !   snow density
  REAL   (KIND=JPRB), POINTER :: SNDP      !   snow depth
                                           ! vegetation
  REAL   (KIND=JPRB), POINTER :: LAIH      !   LAI high vegetation
  REAL   (KIND=JPRB), POINTER :: LAIL      !   LAI low  vegetation
  REAL   (KIND=JPRB), POINTER :: FCH       !   fraction cover high vegetation
  REAL   (KIND=JPRB), POINTER :: FCL       !   fraction cover low  vegetation
  REAL   (KIND=JPRB), POINTER :: VEGTH     !   high vegetation type (type change int -> real) 
  REAL   (KIND=JPRB), POINTER :: VEGTL     !   low  vegetation type (type change int -> real)
                                           ! static variables
  REAL   (KIND=JPRB), POINTER :: OR        !   geopotential at surface (orography)
  REAL   (KIND=JPRB), POINTER :: LSM       !   land-sea mask
  REAL   (KIND=JPRB), POINTER :: STP       !   soil type (type change int -> real)
END TYPE CMEM_IFS_PHYS_TYPE 


END MODULE YOMCMEMTYPES_IFS
