SUBROUTINE LAIDDIOBS(KPROMA,KFIELDS,PCLA,PDLO,PCLO,KL0,PRE,POST)  

!**** *LAIDDIOBS-  Observation interpolator:
!                  BI-dimensional 12 points interpolations (adjoint)

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.
!       Version designed for observation interpolator.
!       Differences with LAIDDI are the following ones:
!        - the position of the interpolation point and the weights
!          are considered as constants.

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      F. Vana    20-Aug-2008 adapted to weights driven interp. data-flow
!      A. Geer    23-Mar-2012 GOM simplification
!      M.Hamrud (May 2018) : changed PRE to use stride 1
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA    ! Number of grid (model) points
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS   ! Number fields to be interpolated
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(3)   ! Latitude interpolation weights
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(0:3) ! Longitude interpolation weights
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO(3,2) ! Longitude interpolation weights
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(0:3,0:3)  ! Indices of surrounding grid points
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE(:,:) ! Fields on grid points
                                             ! Note (:,:) is important as field may not be contigous
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POST(:)  ! Fields in observation space

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IP01, IP02, IP10, IP11, IP12, IP13, IP20,&
 & IP21, IP22, IP23, IP31, IP32 ,JF 

REAL(KIND=JPRD) :: Z0, Z1, Z2, Z3
REAL(KIND=JPRD) :: ZCLA(3), ZDLO(0:3), ZCLO(3,2)
LOGICAL, PARAMETER :: LLDOUBLE = (JPRB == JPRD) ! True if double precision IFS
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDDIOBS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------
IP31 = KL0(3,1)
IP32 = KL0(3,2)
IP20 = KL0(2,0)
IP21 = KL0(2,1)
IP22 = KL0(2,2)
IP23 = KL0(2,3)
IP10 = KL0(1,0)
IP11 = KL0(1,1)
IP12 = KL0(1,2)
IP13 = KL0(1,3)
IP01 = KL0(0,1)
IP02 = KL0(0,2)

IF (LLDOUBLE) THEN ! double precision
   ! interpolations in longitude
  DO JF=1,KFIELDS
    Z0 = PRE(JF,IP01) + PDLO(0) * ( PRE(JF,IP02)-PRE(JF,IP01) )
    Z1 = PRE(JF,IP10)&
      & +PCLO(1,1)*( PRE(JF,IP11)-PRE(JF,IP10) )&
      & +PCLO(2,1)*( PRE(JF,IP12)-PRE(JF,IP10) )&
      & +PCLO(3,1)*( PRE(JF,IP13)-PRE(JF,IP10) )  
    Z2 = PRE(JF,IP20)&
      & +PCLO(1,2)*( PRE(JF,IP21)-PRE(JF,IP20) )&
      & +PCLO(2,2)*( PRE(JF,IP22)-PRE(JF,IP20) )&
      & +PCLO(3,2)*( PRE(JF,IP23)-PRE(JF,IP20) )  
    Z3 = PRE(JF,IP31) + PDLO(3) * ( PRE(JF,IP32)-PRE(JF,IP31) )
  
    ! final interpolation in latitude
    POST(JF) = Z0 + PCLA(1)*(Z1-Z0) + PCLA(2)*(Z2-Z0) + PCLA(3)*(Z3-Z0)
  ENDDO
ELSE ! single precision -- potentially more operations than in d/p version
   ! Tiny arrays -- low cost (but cannot copy PRE to ZRE without noticeable performange penalty)
   ZDLO = PDLO
   ZCLO = PCLO
   ZCLA = PCLA

   ! interpolations in longitude (diffs/substractions occasionally need higher precision ...) 
   DO JF=1,KFIELDS
     Z0 = REAL(PRE(JF,IP01),JPRD) + ZDLO(0) * ( REAL(PRE(JF,IP02),JPRD)-REAL(PRE(JF,IP01),JPRD) )
     Z1 = REAL(PRE(JF,IP10),JPRD)&
       & +ZCLO(1,1)*( REAL(PRE(JF,IP11),JPRD)-REAL(PRE(JF,IP10),JPRD) )&
       & +ZCLO(2,1)*( REAL(PRE(JF,IP12),JPRD)-REAL(PRE(JF,IP10),JPRD) )&
       & +ZCLO(3,1)*( REAL(PRE(JF,IP13),JPRD)-REAL(PRE(JF,IP10),JPRD) )  
     Z2 = REAL(PRE(JF,IP20),JPRD)&
       & +ZCLO(1,2)*( REAL(PRE(JF,IP21),JPRD)-REAL(PRE(JF,IP20),JPRD) )&
       & +ZCLO(2,2)*( REAL(PRE(JF,IP22),JPRD)-REAL(PRE(JF,IP20),JPRD) )&
       & +ZCLO(3,2)*( REAL(PRE(JF,IP23),JPRD)-REAL(PRE(JF,IP20),JPRD) )  
     Z3 = REAL(PRE(JF,IP31),JPRD) + ZDLO(3) * ( REAL(PRE(JF,IP32),JPRD)-REAL(PRE(JF,IP31),JPRD) )
     
     ! final interpolation in latitude ! Will this blow ?
     POST(JF) = Z0 + PCLA(1)*(Z1-Z0) + PCLA(2)*(Z2-Z0) + PCLA(3)*(Z3-Z0)
   ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDDIOBS',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDDIOBS
