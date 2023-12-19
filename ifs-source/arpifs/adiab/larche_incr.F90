SUBROUTINE LARCHE_INCR(YDTCCO,YDTSCO,KPROMA,KSTART,KPROF,KFLEV,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,PGEMU,PGSQM2,PGESLO,PGECLO,PSILON,PCOLON,&
 & PSCO,KROT,PCCO)  

!**** *LARCHE_INCR  -  semi-LAgrangian scheme:
!                 Research of the Coordinates (of the medium or origin point).

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.

!**   Interface.
!     ----------
!        *CALL* *LARCHE_INCR(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of arrays where computations are performed.
!          KPROF    - depth of work.
!          KFLEV    - vertical dimension.
!          KSTTYP   - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET  - 2*c (where c is the stretching factor).
!          PC2M1    - c*c-1.
!          PC2P1    - c*c+1.
!          PI       - number PI
!          PDEPI    - 2 * PI
!          PLOCEN   - geographic longitude of the stretching pole. 
!          PMUCEN   - sinus of the geographic latitude of the stretching pole. 
!          PGEMU,PGSQM2,PGESLO,PGECLO - sin/cos of lat/lon of grid point geometry of ref. point.
!          PSILON,PCOLON - sin/cos of reference point longitude on comput sphere
!          PSCO     - information about geographic position of interpol. point.
!          KROT     - KROT=1: computation of the elements po and pq
!                     of the wind displacement matrix.
!                     KROT=0: no computation.

!        OUTPUT:
!          PCCO     - information about comput. space position of interpol. point.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        F. Vana, following LARCHE
!        (c) ECMWF,  January 2018

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE INTDYNSL_MOD, ONLY: TCCO, TSCO

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCCO)        ,INTENT(IN)    :: YDTCCO
TYPE(TSCO)        ,INTENT(IN)    :: YDTSCO
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1                 ! not used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1                 ! not used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN                ! not used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN                ! not used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU (KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA,KFLEV)  ! not used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA,KFLEV)  ! not used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCO(KPROMA,KFLEV,YDTSCO%NDIM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCCO(KPROMA,KFLEV,YDTCCO%NDIM)

!     ------------------------------------------------------------------

LOGICAL :: LLSTR

REAL(KIND=JPRD) :: ZTMP1(KPROMA)
REAL(KIND=JPRD) :: ZTMP2(KPROMA)
REAL(KIND=JPRD) :: ZTMP3(KPROMA)
REAL(KIND=JPRD) :: ZTMP4(KPROMA)
REAL(KIND=JPRD) :: ZTMP5(KPROMA)
REAL(KIND=JPRD) :: ZTMP6(KPROMA)
REAL(KIND=JPRD) :: ZZA(KPROMA)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRD) :: Z1ST, ZCOSCO, ZCOSLA, ZCOSLR, ZDECO, ZEPS, ZEPS1, ZMU, &
 & ZSINCO, ZXX, ZYY, ZZW
REAL(KIND=JPRD) :: ZANGLE, ZPIH, ZPIH52

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHE_INCR',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PCCO(.,.,YDTCCO%M_RQX)= ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PCCO(.,.,YDTCCO%M_RQY)= (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

ZEPS =100._JPRD*EPSILON(ZEPS)
ZEPS1=100.0_JPRD*TINY(1.0_JPRD)
LLSTR=(ABS(0.5_JPRD*PDSTRET-1.0_JPRD)>ZEPS1)
ZANGLE = SQRT(0.5_JPRD)
ZPIH=0.5_JPRD*PI
ZPIH52=2.5_JPRD*PI  ! PDEPI+ZPIH 

IF(KSTTYP == 1 .AND. (.NOT. LLSTR)) THEN

!   NO POLE STRETCHING, NO POLE TILTING. (=IFS)

!   ---- standard vector code

    DO JLEV=1,KFLEV
!DIR$ NOFUSION
!DIR$ PREFERVECTOR
      DO JROF=KSTART,KPROF
        ZCOSLR=SQRT(PSCO(JROF,JLEV,YDTSCO%M_COSCO)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)&
         &         +PSCO(JROF,JLEV,YDTSCO%M_SINCO)*PSCO(JROF,JLEV,YDTSCO%M_SINCO))  
        ZCOSLR=MAX(ZEPS,ZCOSLR)
        ZCOSCO= PSCO(JROF,JLEV,YDTSCO%M_COSCO)
        ZSINCO= PSCO(JROF,JLEV,YDTSCO%M_SINCO)
        ZCOSLA= ZCOSLR
        ZTMP1(JROF)=ZCOSLA
        ZXX   = PCOLON(JROF,JLEV)*ZCOSCO-PSILON(JROF,JLEV)*ZSINCO
        ZYY   = PSILON(JROF,JLEV)*ZCOSCO+PCOLON(JROF,JLEV)*ZSINCO
        ZTMP4(JROF) = SIGN(1.0_JPRD,ZYY)
        ZTMP6(JROF) = SIGN(1.0_JPRD,ZXX)
        ZMU   = PSCO(JROF,JLEV,YDTSCO%M_SINLA)
        !ZMU   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZMU))
        ZTMP2(JROF)   = MAX(-1.0_JPRD,MIN(1.0_JPRD,ZMU))
        ZZW   = ZXX/ZCOSLA
        !ZZW   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZZW))
        ZTMP3(JROF)   = MAX(-1.0_JPRD,MIN(1.0_JPRD,ZZW))
        ZZA(JROF)     = MAX(-1.0_JPRD,MIN(1.0_JPRD,ZYY/ZCOSLA))
      ENDDO
!DIR$ PREFERVECTOR
      DO JROF=KSTART,KPROF
        ZTMP2(JROF)=ASIN(ZTMP2(JROF))
        ZTMP3(JROF)=ACOS(ZTMP3(JROF))
        ZTMP5(JROF)=ASIN(ZZA(JROF))
      ENDDO
      DO JROF=KSTART,KPROF
        PCCO(JROF,JLEV,YDTCCO%M_RLAT)=ZTMP2(JROF)
        PCCO(JROF,JLEV,YDTCCO%M_RLON)=MERGE(MOD(PI+ZTMP4(JROF)*(ZTMP3(JROF)-PI),PDEPI),&
         & MOD(ZPIH52+ZTMP6(JROF)*(ZTMP5(JROF)-ZPIH),PDEPI),ABS(ZZA(JROF)) >= ZANGLE )
      ENDDO
      IF (KROT == 1) THEN
        DO JROF=KSTART,KPROF
          ZDECO =1.0_JPRD/(1.0_JPRD+PSCO(JROF,JLEV,YDTSCO%M_COPHI))
          Z1ST  =1.0_JPRD/ZTMP1(JROF)
          PCCO(JROF,JLEV,YDTCCO%M_RQX)=(PGSQM2(JROF,JLEV)*ZTMP1(JROF)   &
           & +(1.0_JPRD+PGEMU(JROF,JLEV)*PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *PSCO(JROF,JLEV,YDTSCO%M_COSCO)*Z1ST )*ZDECO  
          PCCO(JROF,JLEV,YDTCCO%M_RQY)=-(PGEMU(JROF,JLEV)+PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *(PSCO(JROF,JLEV,YDTSCO%M_SINCO)*Z1ST)*ZDECO  
        ENDDO
      ENDIF
    ENDDO

ELSE
!        STRETCHING AND/OR POLE TILTING.
  CALL ABOR1(' LARCHE_INCR: Only available with non-stretched sphere with NSTTYP=1')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHE_INCR',1,ZHOOK_HANDLE)

END SUBROUTINE LARCHE_INCR
