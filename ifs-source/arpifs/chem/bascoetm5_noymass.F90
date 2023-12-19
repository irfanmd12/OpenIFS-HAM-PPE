 SUBROUTINE BASCOETM5_NOYMASS &
 &    (YGFL,PCONC_IN,PCONC_OUT,PNOYTEND)
 
  


!**   DESCRIPTION 
!     ----------
!
!   routine for C-IFS-BASCOE to check convergence of NOy-mass
!
!
!
!**   INTERFACE.
!     ----------
!          BASCOETM5_NOYMASS* IS CALLED FROM *CHEM_BASCOETM5*.

! INPUTS:
! -------
!PCONC_IN(NCHEM)   : Input initial concentrations (molec/cm3)
!PCONC_OUT(NCHEM)   : chemistry modified concentrations, to be corrected (molec/cm3)

!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        ORIGINAL : 2015-09-04
!
!     MODIFICATIONS.
!     --------------
!
!     --------------------------------------------------------------




USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOM_YGFL , ONLY : TYPE_GFLD
USE BASCOETM5_MODULE, ONLY : INO,INO2,INO3, IHO2NO2, IN2O5, IHNO3, &
    & ICLONO2, IBRONO2, ICLNO2, IN 
   

IMPLICIT NONE

!*       0.1  ARGUMENTS
!             ---------

TYPE(TYPE_GFLD),INTENT(IN)    :: YGFL
REAL(KIND=JPRB),INTENT(IN)    :: PCONC_IN(YGFL%NCHEM)
REAL(KIND=JPRB),INTENT(INOUT) :: PCONC_OUT(YGFL%NCHEM)
REAL(KIND=JPRB),INTENT(IN)    :: PNOYTEND
REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE


!*       0.5   LOCAL VARIABLES
!              ---------------
REAL(KIND=JPRB)          :: ZNOY_START,ZNOY_END, ZSCAL

!-------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOETM5_NOYMASS',0,ZHOOK_HANDLE )
!-----------------------------------------------------------------------
! chemistry scheme name - this will later also come from external input
ASSOCIATE( NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM )
!-----------------------------------------------------------------------

ZNOY_START = PCONC_IN(INO)+PCONC_IN(INO2)+PCONC_IN(INO3)+&
  & PCONC_IN(IHO2NO2)+2.0 * PCONC_IN(IN2O5)+PCONC_IN(IHNO3)+&
  & PCONC_IN(ICLONO2) + PCONC_IN(IBRONO2) + PCONC_IN(ICLNO2) +&
  & PCONC_IN(IN) +&
! Add the applied NOy tendencies onto the initial field
  & PNOYTEND 


ZNOY_END = PCONC_OUT(INO)+PCONC_OUT(INO2)+PCONC_OUT(INO3)+&
  & PCONC_OUT(IHO2NO2)+2.0 * PCONC_OUT(IN2O5)+PCONC_OUT(IHNO3)+&
  & PCONC_OUT(ICLONO2) + PCONC_OUT(IBRONO2) + PCONC_OUT(ICLNO2) +&
  & PCONC_OUT(IN)

! As first trial, scale all NOx-components such that total N matches again.
! Not sure if this is the best approach though... - only scale components that have N & O

ZSCAL=ZNOY_START/ZNOY_END


PCONC_OUT(INO)    =PCONC_OUT(INO    ) * ZSCAL
PCONC_OUT(INO2)   =PCONC_OUT(INO2   ) * ZSCAL
PCONC_OUT(INO3)   =PCONC_OUT(INO3   ) * ZSCAL
PCONC_OUT(IHO2NO2)=PCONC_OUT(IHO2NO2) * ZSCAL
PCONC_OUT(IN2O5)  =PCONC_OUT(IN2O5  ) * (0.5_JPRB* (ZSCAL-1._JPRB)+1._JPRB)
PCONC_OUT(IHNO3)  =PCONC_OUT(IHNO3  ) * ZSCAL
PCONC_OUT(ICLONO2)=PCONC_OUT(ICLONO2) * ZSCAL
PCONC_OUT(IBRONO2)=PCONC_OUT(IBRONO2) * ZSCAL
PCONC_OUT(ICLNO2) =PCONC_OUT(ICLNO2)  * ZSCAL
PCONC_OUT(IN)     =PCONC_OUT(IN)      * ZSCAL



END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BASCOETM5_NOYMASS',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOETM5_NOYMASS

