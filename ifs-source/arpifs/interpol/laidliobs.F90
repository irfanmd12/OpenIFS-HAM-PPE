SUBROUTINE LAIDLIOBS(KPROMA,KFIELDS,PDLAT,PDLO,KL0,PRE,POST)

!**** *LAIDLIOBS- Observation interpolator: 
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.
!       Version designed for observation interpolator.
!       Differences with LAIDLI are the following ones:
!        - the position of the interpolation point and the weights
!          are considered as constants.

!     Author.
!     -------
!        K. YESSAD, after the subroutines LAGINL3
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad (Sept 2008): correct false comments + cleanings.
!        A.Geer (Mar 2012) GOM simplification
!        M.Hamrud (May 2018) : changed PRE to use stride 1
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA    ! Number of grid (model) points
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS   ! Number fields to be interpolated
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT     ! Latitude weights
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(1:2) ! Longitude weights
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(2,2)  ! Index of four surrounding grid points

REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE(:,:)  ! Fields on grid points
                                              ! Note (:,:) is important as field may not be contigous
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POST(:)   ! Fields in observation space

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IP11, IP12, IP21, IP22, JF

REAL(KIND=JPRB) :: ZDLAT, ZDLO1, ZDLO2, ZVALLO1, ZVALLO2
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!IF (LHOOK) CALL DR_HOOK('LAIDLIOBS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

  !     Computation of coordinates and distances.

ZDLAT =PDLAT

ZDLO1 =PDLO(1)
ZDLO2 =PDLO(2)

IP11 = KL0(1,1)
IP12 = KL0(1,2)
IP21 = KL0(2,1)
IP22 = KL0(2,2)

  !     Interpolation.

DO JF=1,KFIELDS
  ZVALLO1=PRE(JF,IP11) + ZDLO1*( PRE(JF,IP12)-PRE(JF,IP11) )
  ZVALLO2=PRE(JF,IP21) + ZDLO2*( PRE(JF,IP22)-PRE(JF,IP21) )

  POST(JF) = ZVALLO1 + ZDLAT*(ZVALLO2-ZVALLO1)
ENDDO

!     ------------------------------------------------------------------
!IF (LHOOK) CALL DR_HOOK('LAIDLIOBS',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDLIOBS
