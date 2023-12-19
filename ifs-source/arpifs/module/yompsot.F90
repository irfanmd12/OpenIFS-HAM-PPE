MODULE YOMPSOT
  USE PARKIND1 , ONLY : JPIM, JPRB
  IMPLICIT NONE
  SAVE
  PUBLIC
  !
  !     Author.
  !      -------
  !      Yann Michel, METEO-FRANCE/CNRM/GMAP, 29th Oct. 2019
  !
  !* ------------------------------------------------------------
  !* A structure for Pseudo-Single Observation Test (PSOT)
  !* ------------------------------------------------------------
  !* 3d variable
  TYPE TYPE_PSOT
     INTEGER(KIND=JPIM) :: NBALTYPE_PSOT
     INTEGER(KIND=JPIM) :: NLOC_PSOT_I
     INTEGER(KIND=JPIM) :: NLOC_PSOT_J
     INTEGER(KIND=JPIM) :: NLOC_PSOT_K
  END TYPE TYPE_PSOT
  !* ------------------------------------------------------------
  !* The data itself
  !* ------------------------------------------------------------
  TYPE(TYPE_PSOT) :: PSOT
  LOGICAL :: LJB_PSOT
END MODULE YOMPSOT
