! Copyright 2006-2019 ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
!
! In applying this licence, ECMWF does not waive the privileges and immunities granted to it by
! virtue of its status as an intergovernmental organisation nor does it submit to any jurisdiction.
!=====================================================================================================

MODULE YOMCMEMPAR_IFS

! Purpose :
! -------
!   Universal constants of CMEM in the IFS (Default parameters)
!-----------------------------------------------------------------------------------------------------

USE PARKIND1,   ONLY : JPIM, JPRB
USE YOMCMEMPAR, ONLY : JPCHARLEN

IMPLICIT NONE

INTEGER(KIND=JPIM),       PARAMETER :: NMAX_CH                     = 24      ! Max number of channels allowed
LOGICAL,                  PARAMETER :: IFS_LGPRINT                 = .FALSE. ! Print debug info
LOGICAL,                  PARAMETER :: IFS_LOFFCMEM                = .FALSE. ! Offline mode
LOGICAL,                  PARAMETER :: IFS_LOFIELDEXP              = .FALSE. ! For field experiment application (1pixel) 
LOGICAL,                  PARAMETER :: IFS_LOMASK_OCEAN            = .FALSE. ! For ocean masking
LOGICAL,                  PARAMETER :: IFS_LOMASK_AUTO             = .FALSE. ! For masking in case of wrong input data 
LOGICAL,                  PARAMETER :: IFS_LWATERTILE_TLAKE        = .TRUE.  ! Use lake temperature for water tile 
INTEGER(KIND=JPIM),       PARAMETER :: IFS_JPHISTLEV               = 1_JPIM  ! Defines levels of outputs 
CHARACTER(LEN=JPCHARLEN), PARAMETER :: IFS_CFINOUT                 = 'IFS'   ! Input/output file format
INTEGER(KIND=JPIM),       PARAMETER :: IFS_CK_LEVEL                = 1_JPIM  ! Parameters check level 
INTEGER(KIND=JPIM),       PARAMETER :: IFS_NLAY_SOIL_MW            = 1_JPIM  ! Number of soil layers in the MW emission model
INTEGER(KIND=JPIM),       PARAMETER :: IFS_NLAY_SOIL_LS            = 3_JPIM  ! Number of soil layers in the Land Surface Model 
INTEGER(KIND=JPIM),       PARAMETER :: IFS_NLAY_SNOW               = 1_JPIM  ! Number of snow layers in the Snow emission Model
REAL   (KIND=JPRB),       PARAMETER :: IFS_Z_LSM(IFS_NLAY_SOIL_LS) = (/0.07_JPRB, 0.28_JPRB, 1.0_JPRB/) 
                                                                             ! Default Soil layers depths (m) (HTESSEL)

 
END MODULE YOMCMEMPAR_IFS
