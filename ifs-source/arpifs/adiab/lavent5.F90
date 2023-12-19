SUBROUTINE LAVENT5(YDGEOMETRY,YDGMV,YDML_DYN,KST,KPROF,&
 & PWRL95,PRDELP5,PEVEL5,PALPHA5)

!**** *LAVENT5* Semi-Lagrangian scheme.  (trajectory)
!                Computation of wind components necessary 
!                to find the SL trajectory.

!     Purpose.
!     --------
!          trajectory code of LAVENT; see comments in LAVENT.

!**   Interface.
!     ----------
!        *CALL* *LAVENT5(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST     - first element of work.
!          KPROF   - depth of work.

!        TRAJECTORY INPUT:
!          PRDELP5 - trajectory version of PRDELP.
!          PEVEL5  - trajectory version of PEVEL.
!          PWRL95  - trajectory vertical velocity from t-dt
!        TRAJECTORY OUTPUT:
!          PALPHA5  - weighting function switching the 2nd order scheme to 1st order


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYNAD.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!      F. Vana (ECMWF)
!      Original : 26-Oct-2018

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCT3             , ONLY : NSTEP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PALPHA5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JLEV, JROF
LOGICAL :: LLSETTLSV

REAL(KIND=JPRB) :: ZTANH5, ZALPHA5, ZALPHA
REAL(KIND=JPRB) :: ZWRL05(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENT5',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,&
 & YDVETA=>YDGEOMETRY%YRVETA, YDCVER=>YDGEOMETRY%YRCVER, &
 & YDDYN=>YDML_DYN%YRDYN,YDDYNA=>YDML_DYN%YRDYNA)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NFLEVG=>YDDIMV%NFLEVG,&
 & LVERTFE=>YDCVER%LVERTFE, &
 & LSETTLSVF=>YDDYN%LSETTLSVF, LSETTLSV=>YDDYNA%LSETTLSV, LELTRA=>YDDYNA%LELTRA, &
 & LTWOTL=>YDDYNA%LTWOTL, &
 & NFLEVSF=>YDDYN%NFLEVSF, RSCALE=>YDDYN%RSCALE, RSCALEOFF=>YDDYN%RSCALEOFF, &
 & LSETTLSVF_DIFF=>YDDYN%LSETTLSVF_DIFF)
!     ------------------------------------------------------------------

LLSETTLSV=LSETTLSV.AND.(.NOT.LELTRA)

IF (LTWOTL.AND.(.NOT.LELTRA).AND.(LLSETTLSV).AND.(LSETTLSVF).AND.(NSTEP /= 0) &
 &  .AND. LSETTLSVF_DIFF) THEN

  IF(LVERTFE) THEN
    ! PEVEL5 and PEVEL are at full levels.
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZWRL05(JROF,JLEV)=PEVEL5(JROF,JLEV)&
         & *(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    ! PEVEL5 and PEVEL are at half levels.
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZWRL05(JROF,JLEV)= 0.5_JPRB*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))&
         & *(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  DO JLEV=1,NFLEVSF
    DO JROF=KST,KPROF
      ZTANH5 = TANH(-RSCALE*(ZWRL05(JROF,JLEV)*PWRL95(JROF,JLEV)+RSCALEOFF))
      ZALPHA5=0.5_JPRB*(1._JPRB - ZTANH5)
      PALPHA5(JROF,JLEV)= 1._JPRB - ZALPHA5
    ENDDO
  ENDDO
  DO JLEV=NFLEVSF+1,NFLEVG
    PALPHA5(KST:KPROF,JLEV)= 0._JPRB
  ENDDO
ELSE
  PALPHA5(KST:KPROF,1:NFLEVG)= 0._JPRB
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LAVENT5',1,ZHOOK_HANDLE)
END SUBROUTINE LAVENT5
