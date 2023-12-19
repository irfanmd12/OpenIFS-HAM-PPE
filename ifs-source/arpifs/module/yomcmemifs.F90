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
!   CMEM config variables in structure in the IFS
!-----------------------------------------------------------------------------------------------------

MODULE YOMCMEMIFS
      
USE PARKIND1,         ONLY: JPIM, JPRB
USE YOMCMEMTYPES,     ONLY: CMEM_CONF_TYPE
USE YOMCMEMTYPES_IFS, ONLY: CMEM_IFS_CONF_MW_ID_TYPE

IMPLICIT NONE

SAVE

LOGICAL                                 :: LUSE_CMEM_MW
TYPE(CMEM_CONF_TYPE)                    :: YD_SMOS_CMEM_CONF      ! CMEM config variables in structure for SMOS TBs
TYPE(CMEM_IFS_CONF_MW_ID_TYPE), POINTER :: CMEM_IFS_CONF_MW_ID(:) ! CMEM config variables in structure array for Microwave TBs


END MODULE YOMCMEMIFS
