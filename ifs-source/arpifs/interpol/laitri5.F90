SUBROUTINE LAITRI5(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KFLDN,KFLDX,KQM,&
 & PDLAT5,PCLA5,PDLO5,PCLO5,KL0,PVINTW5,PXSL5,&
 & PF1115, PF2115, PF1215, PF2215, PF1125, PF2125, PF1225, PF2225,&
 & PCLO115, PCLO215, PCLO315, PCLO125, PCLO225, PCLO325,&
 & P105, P205, P015, P115, P215, P315, P025, P125, P225, P325, P135, P235,&
 & P11_5, P21_5, P12_5, P22_5, P05, P15, P25, P35, P1_5, P2_5,&
 & PXF_5)  

!**** *LAITRI5 - semi-LAgrangian scheme:   (trajectory)
!                 TRI-dimensional 32 points interpolations.

!     Purpose.
!     --------
!       Computes trajectory for tri-dimensional 32 points interpolations.
!       The only reason to do it this complicated and expansive way (rather
!       then inline the relevant computation to the relevant routine) is
!       to ensure the TL and AD code get the absolutely identical trajectory.

!**   Interface.
!     ----------
!        *CALL* *LAITRI5(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KSTART  - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KQM     - index of monotonicity
!              -1: Bermejo, Staniforth MWR 1992, Vol. 20.
!               0: not monotonous interpolation
!               1: horizontally quasi-monotonous interpolation
!               2: quasi-monotonous interpolation
!               3: vertically quasi-monotonous interpolation
!          PDLAT5  - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          PCLO5   - weights for horizontal cubic interpolations in longitude 
!                    (latitude rows 1, 2)
!----------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!---------------------- trajectory variables --------------------------
!          PVINTW5 - weights for cubic vertical interpolation
!---------------------- trajectory variables --------------------------
!          PXSL5   - semi-lagrangian variable.
!----------------------------------------------------------------------

!        OUTPUT:
!          PF1115, PF2115, PF1215, PF2215, PF1125, PF2125, PF1225, PF2225
!                  - pre-fetched quantities of innermost stencil corners
!          PCLO115, PCLO215, PCLO315, PCLO125, PCLO225, PCLO325  
!                  - pre-fetched PCLO5 values
!          P105, P205, P015, P115, P215, P315, P025, P125, P225, P325, P135, P235
!                  - results of longitudinal interpolations
!          P11_5, P21_5, P12_5, P22_5  
!                  - values of P115, P215, P125, P225 before QM fix
!          P05, P15, P25, P35 - results of latitudinal interpolations
!          P1_5, P2_5 - values of P15, P25 before QM fix
!          PXF_5   - interpolated variable. (not secured by vertical QM)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.

!     Reference.
!     ----------

!     Author.
!     -------
!      F. Vana (ECMWF) after LAITRITL/AD
!      Original : 16/11/2020

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPIA
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KQM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO5(KPROMB,KFLEV,3,2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL5(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF1115(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF2115(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF1215(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF2215(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF1125(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF2125(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF1225(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PF2225(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO115(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO215(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO315(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO125(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO225(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO325(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P105(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P205(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P015(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P115(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P215(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P315(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P025(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P125(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P225(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P325(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P135(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P235(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P11_5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P21_5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P12_5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P22_5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P05(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P15(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P25(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P35(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P1_5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P2_5(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF_5(KPROMB,KFLEV)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIA) :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3,&
 & IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZMIN5, ZMAX5

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: X,Y, MAXJ, MINJ

#ifdef RS6K
MAXJ(X,Y)=FSEL(X-Y,X,Y)
MINJ(X,Y)=FSEL(X-Y,Y,X)
#else
MAXJ(X,Y)=MAX(X,Y)
MINJ(X,Y)=MIN(X,Y)
#endif

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRI5',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


IV0L1=1
IV0L2=2
IV1L0=  KPROMA
IV1L1=1+KPROMA
IV1L2=2+KPROMA
IV1L3=3+KPROMA
IV2L0=IV1L0+KPROMA
IV2L1=IV1L1+KPROMA
IV2L2=IV1L2+KPROMA
IV2L3=IV1L3+KPROMA
IV3L1=IV2L1+KPROMA
IV3L2=IV2L2+KPROMA


!CDIR OUTERUNROLL=4
DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF

    ! Make sure the global arrays are being copied to local arrays
    !  with quick access from CPU
    PF1115(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV1L1)
    PF2115(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV1L2)
    PF1215(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV1L1)
    PF2215(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV1L2)
    PF1125(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV2L1)
    PF2125(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV2L2)
    PF1225(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV2L1)
    PF2225(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV2L2)

    ! interpolation weights in longitude (latitude rows 1, 2)
    ! (can we justify this local copy?)
    PCLO115(JROF,JLEV)=PCLO5(JROF,JLEV,1,1)
    PCLO215(JROF,JLEV)=PCLO5(JROF,JLEV,2,1)
    PCLO315(JROF,JLEV)=PCLO5(JROF,JLEV,3,1)
    PCLO125(JROF,JLEV)=PCLO5(JROF,JLEV,1,2)
    PCLO225(JROF,JLEV)=PCLO5(JROF,JLEV,2,2)
    PCLO325(JROF,JLEV)=PCLO5(JROF,JLEV,3,2)


    ! interpolations in longitude, stencil level 0
    P105(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,1))*PXSL5(KL0(JROF,JLEV,1)+IV0L1) &
     &                      +PDLO5(JROF,JLEV,1) *PXSL5(KL0(JROF,JLEV,1)+IV0L2)
    P205(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,2))*PXSL5(KL0(JROF,JLEV,2)+IV0L1) &
     &                      +PDLO5(JROF,JLEV,2) *PXSL5(KL0(JROF,JLEV,2)+IV0L2)

    ! interpolations in longitude, stencil level 1
    P015(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,0))*PXSL5(KL0(JROF,JLEV,0)+IV1L1) &
     &                      +PDLO5(JROF,JLEV,0) *PXSL5(KL0(JROF,JLEV,0)+IV1L2)
    P115(JROF,JLEV)= &
     & (1._JPRB-PCLO115(JROF,JLEV)-PCLO215(JROF,JLEV)-PCLO315(JROF,JLEV)) &
     &    * PXSL5(KL0(JROF,JLEV,1)+IV1L0)   &
     & +PCLO115(JROF,JLEV)*PF1115(JROF,JLEV)&
     & +PCLO215(JROF,JLEV)*PF2115(JROF,JLEV)&
     & +PCLO315(JROF,JLEV)*PXSL5(KL0(JROF,JLEV,1)+IV1L3)
    P215(JROF,JLEV)= &
     & (1._JPRB-PCLO125(JROF,JLEV)-PCLO225(JROF,JLEV)-PCLO325(JROF,JLEV)) &
     &    * PXSL5(KL0(JROF,JLEV,2)+IV1L0)   &
     & +PCLO125(JROF,JLEV)*PF1215(JROF,JLEV)&
     & +PCLO225(JROF,JLEV)*PF2215(JROF,JLEV)&
     & +PCLO325(JROF,JLEV)*PXSL5(KL0(JROF,JLEV,2)+IV1L3)
    P315(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,3))*PXSL5(KL0(JROF,JLEV,3)+IV1L1) &
     &                      +PDLO5(JROF,JLEV,3) *PXSL5(KL0(JROF,JLEV,3)+IV1L2)
    IF ((KQM == 1).OR.(KQM == 2)) THEN
      ! bound Z11:
      ZMIN5=MINJ(PF1115(JROF,JLEV),PF2115(JROF,JLEV))
      ZMAX5=MAXJ(PF1115(JROF,JLEV),PF2115(JROF,JLEV))
      P11_5(JROF,JLEV)=P115(JROF,JLEV)
      P115(JROF,JLEV) =MAXJ(ZMIN5,MINJ(ZMAX5,P115(JROF,JLEV)))
      ! bound Z21:
      ZMIN5=MINJ(PF1215(JROF,JLEV),PF2215(JROF,JLEV))
      ZMAX5=MAXJ(PF1215(JROF,JLEV),PF2215(JROF,JLEV))
      P21_5(JROF,JLEV)=P215(JROF,JLEV)
      P215(JROF,JLEV) =MAXJ(ZMIN5,MINJ(ZMAX5,P215(JROF,JLEV)))
    ENDIF

    ! interpolations in longitude, stencil level 2
    P025(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,0))*PXSL5(KL0(JROF,JLEV,0)+IV2L1) &
     &                      +PDLO5(JROF,JLEV,0) *PXSL5(KL0(JROF,JLEV,0)+IV2L2)
    P125(JROF,JLEV)= &
     & (1._JPRB-PCLO115(JROF,JLEV)-PCLO215(JROF,JLEV)-PCLO315(JROF,JLEV)) &
     &    * PXSL5(KL0(JROF,JLEV,1)+IV2L0)   &
     & +PCLO115(JROF,JLEV)*PF1125(JROF,JLEV)&
     & +PCLO215(JROF,JLEV)*PF2125(JROF,JLEV)&
     & +PCLO315(JROF,JLEV)*PXSL5(KL0(JROF,JLEV,1)+IV2L3)
    P225(JROF,JLEV)= &
     & (1._JPRB-PCLO125(JROF,JLEV)-PCLO225(JROF,JLEV)-PCLO325(JROF,JLEV)) &
     &    * PXSL5(KL0(JROF,JLEV,2)+IV2L0)   &
     & +PCLO125(JROF,JLEV)*PF1225(JROF,JLEV)&
     & +PCLO225(JROF,JLEV)*PF2225(JROF,JLEV)&
     & +PCLO325(JROF,JLEV)*PXSL5(KL0(JROF,JLEV,2)+IV2L3)
    P325(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,3))*PXSL5(KL0(JROF,JLEV,3)+IV2L1) &
     &                      +PDLO5(JROF,JLEV,3) *PXSL5(KL0(JROF,JLEV,3)+IV2L2)
    IF ((KQM == 1).OR.(KQM == 2)) THEN
      ! bound Z12:
      ZMIN5=MINJ(PF1125(JROF,JLEV),PF2125(JROF,JLEV))
      ZMAX5=MAXJ(PF1125(JROF,JLEV),PF2125(JROF,JLEV))
      P12_5(JROF,JLEV)=P125(JROF,JLEV)
      P125(JROF,JLEV) =MAXJ(ZMIN5,MINJ(ZMAX5,P125(JROF,JLEV)))
      ! bound Z22:
      ZMIN5=MINJ(PF1225(JROF,JLEV),PF2225(JROF,JLEV))
      ZMAX5=MAXJ(PF1225(JROF,JLEV),PF2225(JROF,JLEV))
      P22_5(JROF,JLEV)=P225(JROF,JLEV)
      P225(JROF,JLEV)=MAXJ(ZMIN5,MINJ(ZMAX5,P225(JROF,JLEV)))
    ENDIF

    ! interpolations in longitude, stencil level 3
    P135(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,1))*PXSL5(KL0(JROF,JLEV,1)+IV3L1) &
     &                      +PDLO5(JROF,JLEV,1) *PXSL5(KL0(JROF,JLEV,1)+IV3L2)
    P235(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,2))*PXSL5(KL0(JROF,JLEV,2)+IV3L1) &
     &                      +PDLO5(JROF,JLEV,2) *PXSL5(KL0(JROF,JLEV,2)+IV3L2)


    ! interpolations in latitude, stencil levels 0, 1, 2, 3
    P05(JROF,JLEV)= &
     &   (1._JPRB-PDLAT5(JROF,JLEV))*P105(JROF,JLEV) &
     &           +PDLAT5(JROF,JLEV) *P205(JROF,JLEV)
    P15(JROF,JLEV)= &
     &   (1._JPRB-PCLA5(JROF,JLEV,1)-PCLA5(JROF,JLEV,2)-PCLA5(JROF,JLEV,3)) &
     &                                      *P015(JROF,JLEV) &
     &                   +PCLA5(JROF,JLEV,1)*P115(JROF,JLEV) &
     &                   +PCLA5(JROF,JLEV,2)*P215(JROF,JLEV) &
     &                   +PCLA5(JROF,JLEV,3)*P315(JROF,JLEV)
    P25(JROF,JLEV)= &
     &   (1._JPRB-PCLA5(JROF,JLEV,1)-PCLA5(JROF,JLEV,2)-PCLA5(JROF,JLEV,3)) &
     &                                      *P025(JROF,JLEV) &
     &                   +PCLA5(JROF,JLEV,1)*P125(JROF,JLEV) &
     &                   +PCLA5(JROF,JLEV,2)*P225(JROF,JLEV) &
     &                   +PCLA5(JROF,JLEV,3)*P325(JROF,JLEV)
    P35(JROF,JLEV)= &
     &   (1._JPRB-PDLAT5(JROF,JLEV))*P135(JROF,JLEV) &
     &           +PDLAT5(JROF,JLEV) *P235(JROF,JLEV)
    IF ((KQM == 1).OR.(KQM == 2)) THEN
      ! bound Z1:
      ZMIN5=MINJ(P115(JROF,JLEV),P215(JROF,JLEV))
      ZMAX5=MAXJ(P115(JROF,JLEV),P215(JROF,JLEV))
      P1_5(JROF,JLEV) =P15(JROF,JLEV)
      P15(JROF,JLEV)  =MAXJ(ZMIN5,MINJ(ZMAX5,P15(JROF,JLEV)))
      ! bound Z2:
      ZMIN5=MINJ(P125(JROF,JLEV),P225(JROF,JLEV))
      ZMAX5=MAXJ(P125(JROF,JLEV),P225(JROF,JLEV))
      P2_5(JROF,JLEV) =P25(JROF,JLEV)
      P25(JROF,JLEV)  =MAXJ(ZMIN5,MINJ(ZMAX5,P25(JROF,JLEV)))
    ENDIF

    ! final interpolation in vertical
    ! Not needed when no QM fix in AD
    PXF_5(JROF,JLEV) = &
     & (1._JPRB-PVINTW5(JROF,JLEV,1)-PVINTW5(JROF,JLEV,2)-PVINTW5(JROF,JLEV,3)) &
     &   *P05(JROF,JLEV) &
     & +PVINTW5(JROF,JLEV,1)*P15(JROF,JLEV) &
     & +PVINTW5(JROF,JLEV,2)*P25(JROF,JLEV) &
     & +PVINTW5(JROF,JLEV,3)*P35(JROF,JLEV)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRI5',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRI5
