!option! -O extendreorder
SUBROUTINE LAITRI_WENO_5(YDDYN,KSLB1,KPROMA,KST,KPROF,KFLEV,KFLDN,KFLDX,KQM, &
 & PDLAT5,PCLA5,PDLO5,PCLO5,KL0,KNOWENO,PCW5,PVINTW5,PXSL5,PALPHA,PC, &
 & PZF1115,PZF1125,PZF1215,PZF1225,PZF2115,PZF2125,PZF2215,PZF2225, &
 & PZF1105,PZF1135,PZF1205,PZF1235,PZF2105,PZF2135,PZF2205,PZF2235, &
 & PZ195,PZ295,PZ005,PZ105,PZ205,PZ305,PZ015,PZ115,PZ215,PZ315, &
 & PZ025,PZ125,PZ225,PZ325,PZ035,PZ135,PZ235,PZ335,PZ145,PZ245, &
 & P11M5, P21M5, P12M5, P22M5, PZ5, PZM5, &
 & PFX5,PBETA5,PWW5,PWW15,PWW25,PSW5,PXF_5)

! Purpose :
! -------
!   LAITRI_WENO_5 - semi-Lagrangian scheme: (adjoint version)
!   tri-dimensional 56-point interpolations (using three overlapping
!   32-points stencils). Interpolator property fully controlled by 
!   weights. The vertical interpolation is treated by the WENO technique.

! Interface :
! ---------
!   INPUT:
!     KSLB1  - horizontal dimension for grid-point quantities
!     KPROMA  - horizontal dimension for interpolation point quantities
!     KST     - first element of arrays where computations are performed
!     KPROF   - depth of work
!     KFLEV   - vertical dimension
!     KFLDN   - number of the first field
!     KFLDX   - number of the last field
!     KQM     - index of monotonicity
!              -1: Bermejo, Staniforth MWR 1992, Vol. 20.
!               0: not monotonous interpolation
!               1: horizontally quasi-monotonous interpolation
!               2: quasi-monotonous interpolation
!               3: vertically quasi-monotonous interpolation
!     PDLAT5  - distance for horizontal linear interpolations in latitude
!     PCLA5   - weights for horizontal cubic interpolations in latitude
!     PDLO5   - distances for horizontal linear interpolations
!               in longitude (latitude rows 0, 1, 2, 3)
!     PCLO5   - weights for horizontal cubic interpolations in longitude 
!               (latitude rows 1, 2)
!------------------------------------------------------------------------
!     KL0     - indices of the four western points of the 16 point
!               interpolation grid
!     KNOWENO - special boundary treatment for WENO
!     PCW5    - C_k functions for WENO
!------------------------------------------------------------------------
!     PVINTW5 - weights for cubic vertical interpolation
!------------------------------------------------------------------------
!     PXSL5   - quantity to be interpolated (trajectory)
!     PALPHA  - ALPHA (known as p) exponent for WENO (initialized in TL/AD routinme)

!   OUTPUT:
!     PZF???5 - Pre-fetched quantities to be interpolated
!     PZ??5   - Results of longitudinal interpolation
!     P11M5, P21M5, P12M5, P22M5 - results of longitud. interpolation after QM fix
!     PZ5     - Results of latitudinal interpolation
!     PZM5    - Results of latitudinal interpolation after QM fix
!     PFX5, PBETA5, PWW5, PWW15, PWW25, PSW5 - WENO/quintic specific vatiables
!     PXF_5   - interpolated variable

! Externals :
! ---------
!   None.

! Method :
! ------
!   See documentation.

! Reference :
! ---------

! Author :
! ------
!   Filip Vana   18-Nov-2020 after the LAITRI_WENO_TL/AD code.
!   (c) ECMWF

! Modifications :
! -------------

!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB     ,JPIA
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK, JPHOOK

! arp/ifs dependencies to be solved later.
USE YOMDYN   , ONLY : TDYN

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KQM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO5(KPROMA,KFLEV,3,2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOWENO(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCW5(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMA,KFLEV,9)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL5(KSLB1*(KFLDX-KFLDN+1))
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPHA(KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC(3,10)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1115(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1125(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1215(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1225(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2115(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2125(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2215(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2225(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1105(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1135(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1205(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF1235(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2105(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2135(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2205(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZF2235(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ195(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ295(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ005(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ105(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ205(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ305(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ015(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ115(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ215(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ315(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ025(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ125(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ225(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ325(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ035(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ135(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ235(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ335(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ145(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ245(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P11M5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P21M5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P12M5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P22M5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ5(KPROMA,KFLEV,0:5)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZM5(KPROMA,KFLEV,0:5)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFX5(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBETA5(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWW5(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWW15(KPROMA,KFLEV,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWW25(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSW5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF_5(KPROMA,KFLEV)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIA) :: IV9L1, IV9L2, IV0L0, IV0L1, IV0L2, IV0L3, &
 & IV1L0, IV1L1, IV1L2, IV1L3, IV2L0, IV2L1, IV2L2, IV2L3, &
 & IV3L0, IV3L1, IV3L2, IV3L3, IV4L1, IV4L2

INTEGER(KIND=JPIM) :: JLEV, JROF
INTEGER(KIND=JPIM) :: J0
INTEGER(KIND=JPIM) :: ISHIFT1, ISHIFT2

REAL(KIND=JPRB) :: ZCLA05, ZCLO015, ZCLO025
REAL(KIND=JPRB) :: ZMIN5, ZMAX5

! WENO specific variables
REAL(KIND=JPRB) :: ZEPS_MAX, ZEPS

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: X,Y, MAXJ, MINJ

#ifdef RS6K
MAXJ(X,Y)=FSEL(X-Y,X,Y)
MINJ(X,Y)=FSEL(X-Y,Y,X)
#else
MAXJ(X,Y)=MAX(X,Y)
MINJ(X,Y)=MIN(X,Y)
#endif

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRI_WENO_5',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

! 0. Set up
!    ------

ZEPS=1.E-6_JPRB  ! Note: The value here is not (directly) related to any machine precision
ZEPS_MAX=100._JPRB*EPSILON(ZEPS)

! offsets for getting values on interpolation stencil
IV9L1=1-KSLB1
IV9L2=2-KSLB1
IV0L0=0
IV0L1=1
IV0L2=2
IV0L3=3
IV1L0=  KSLB1
IV1L1=1+KSLB1
IV1L2=2+KSLB1
IV1L3=3+KSLB1
IV2L0=IV1L0+KSLB1
IV2L1=IV1L1+KSLB1
IV2L2=IV1L2+KSLB1
IV2L3=IV1L3+KSLB1
IV3L0=IV2L0+KSLB1
IV3L1=IV2L1+KSLB1
IV3L2=IV2L2+KSLB1
IV3L3=IV2L3+KSLB1
IV4L1=IV3L1+KSLB1
IV4L2=IV3L2+KSLB1


! 1. Interpolations
!    --------------

! BEWARE: Only vector code is available so far.

! Warning: Always make sure that compiler is moving
!          the IF blocks outside the loops.

DO JLEV=1,KFLEV

!CDIR NODEP
!cdir gthreorder
!DIR$ PREFERVECTOR
  DO JROF=KST,KPROF

    ISHIFT1=MAX(0,KNOWENO(JROF,JLEV))*KSLB1
    ISHIFT2=MIN(0,KNOWENO(JROF,JLEV))*KSLB1
    ZCLO015=1._JPRB-PCLO5(JROF,JLEV,1,1)-PCLO5(JROF,JLEV,2,1)-PCLO5(JROF,JLEV,3,1)
    ZCLO025=1._JPRB-PCLO5(JROF,JLEV,1,2)-PCLO5(JROF,JLEV,2,2)-PCLO5(JROF,JLEV,3,2)
    ZCLA05 =1._JPRB-PCLA5(JROF,JLEV,1)  -PCLA5(JROF,JLEV,2)  -PCLA5(JROF,JLEV,3)


    ! interpolations in longitude, stencil level 9
    PZ195(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,1))*PXSL5(KL0(JROF,JLEV,1)+IV9L1+ISHIFT1) &
     &                       +PDLO5(JROF,JLEV,1) *PXSL5(KL0(JROF,JLEV,1)+IV9L2+ISHIFT1)
    PZ295(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,2))*PXSL5(KL0(JROF,JLEV,2)+IV9L1+ISHIFT1) &
     &                       +PDLO5(JROF,JLEV,2) *PXSL5(KL0(JROF,JLEV,2)+IV9L2+ISHIFT1)
    ! interpolations in longitude, stencil level 0
    PZ005(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,0))*PXSL5(KL0(JROF,JLEV,0)+IV0L1) &
     &                       +PDLO5(JROF,JLEV,0) *PXSL5(KL0(JROF,JLEV,0)+IV0L2)
    PZF1105(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV0L1)
    PZF2105(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV0L2)
    PZ105(JROF,JLEV)=ZCLO015*PXSL5(KL0(JROF,JLEV,1)+IV0L0) &
     & +PCLO5(JROF,JLEV,1,1)*PZF1105(JROF,JLEV)+PCLO5(JROF,JLEV,2,1)*PZF2105(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,1)*PXSL5(KL0(JROF,JLEV,1)+IV0L3)
    PZF1205(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV0L1)
    PZF2205(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV0L2)
    PZ205(JROF,JLEV)=ZCLO025*PXSL5(KL0(JROF,JLEV,2)+IV0L0) &
     & +PCLO5(JROF,JLEV,1,2)*PZF1205(JROF,JLEV)+PCLO5(JROF,JLEV,2,2)*PZF2205(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,2)*PXSL5(KL0(JROF,JLEV,2)+IV0L3)
    PZ305(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,3))*PXSL5(KL0(JROF,JLEV,3)+IV0L1) &
     &                       +PDLO5(JROF,JLEV,3) *PXSL5(KL0(JROF,JLEV,3)+IV0L2)
    ! interpolations in longitude, stencil level 1
    PZ015(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,0))*PXSL5(KL0(JROF,JLEV,0)+IV1L1) &
     &                       +PDLO5(JROF,JLEV,0) *PXSL5(KL0(JROF,JLEV,0)+IV1L2)
    PZF1115(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV1L1)
    PZF2115(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV1L2)
    PZ115(JROF,JLEV)=ZCLO015*PXSL5(KL0(JROF,JLEV,1)+IV1L0) &
     & +PCLO5(JROF,JLEV,1,1)*PZF1115(JROF,JLEV)+PCLO5(JROF,JLEV,2,1)*PZF2115(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,1)*PXSL5(KL0(JROF,JLEV,1)+IV1L3)
    PZF1215(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV1L1)
    PZF2215(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV1L2)
    PZ215(JROF,JLEV)=ZCLO025*PXSL5(KL0(JROF,JLEV,2)+IV1L0) &
     & +PCLO5(JROF,JLEV,1,2)*PZF1215(JROF,JLEV)+PCLO5(JROF,JLEV,2,2)*PZF2215(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,2)*PXSL5(KL0(JROF,JLEV,2)+IV1L3)
    PZ315(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,3))*PXSL5(KL0(JROF,JLEV,3)+IV1L1) &
     &                       +PDLO5(JROF,JLEV,3) *PXSL5(KL0(JROF,JLEV,3)+IV1L2)
    ! interpolations in longitude, stencil level 2
    PZ025(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,0))*PXSL5(KL0(JROF,JLEV,0)+IV2L1) &
     &                       +PDLO5(JROF,JLEV,0) *PXSL5(KL0(JROF,JLEV,0)+IV2L2)
    PZF1125(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV2L1)
    PZF2125(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV2L2)
    PZ125(JROF,JLEV)=ZCLO015*PXSL5(KL0(JROF,JLEV,1)+IV2L0) &
     & +PCLO5(JROF,JLEV,1,1)*PZF1125(JROF,JLEV)+PCLO5(JROF,JLEV,2,1)*PZF2125(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,1)*PXSL5(KL0(JROF,JLEV,1)+IV2L3)
    PZF1225(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV2L1)
    PZF2225(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV2L2)
    PZ225(JROF,JLEV)=ZCLO025*PXSL5(KL0(JROF,JLEV,2)+IV2L0) &
     & +PCLO5(JROF,JLEV,1,2)*PZF1225(JROF,JLEV)+PCLO5(JROF,JLEV,2,2)*PZF2225(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,2)*PXSL5(KL0(JROF,JLEV,2)+IV2L3)
    PZ325(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,3))*PXSL5(KL0(JROF,JLEV,3)+IV2L1) &
     &                       +PDLO5(JROF,JLEV,3) *PXSL5(KL0(JROF,JLEV,3)+IV2L2)
    ! interpolations in longitude, stencil level 3
    PZ035(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,0))*PXSL5(KL0(JROF,JLEV,0)+IV3L1) &
     &                       +PDLO5(JROF,JLEV,0) *PXSL5(KL0(JROF,JLEV,0)+IV3L2)
    PZF1135(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV3L1)
    PZF2135(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,1)+IV3L2)
    PZ135(JROF,JLEV)=ZCLO015*PXSL5(KL0(JROF,JLEV,1)+IV3L0) &
     & +PCLO5(JROF,JLEV,1,1)*PZF1135(JROF,JLEV)+PCLO5(JROF,JLEV,2,1)*PZF2135(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,1)*PXSL5(KL0(JROF,JLEV,1)+IV3L3)
    PZF1235(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV3L1)
    PZF2235(JROF,JLEV)=PXSL5(KL0(JROF,JLEV,2)+IV3L2)
    PZ235(JROF,JLEV)=ZCLO025*PXSL5(KL0(JROF,JLEV,2)+IV3L0) &
     & +PCLO5(JROF,JLEV,1,2)*PZF1235(JROF,JLEV)+PCLO5(JROF,JLEV,2,2)*PZF2235(JROF,JLEV) &
     & +PCLO5(JROF,JLEV,3,2)*PXSL5(KL0(JROF,JLEV,2)+IV3L3)
    PZ335(JROF,JLEV)=(1._JPRB-PDLO5(JROF,JLEV,3))*PXSL5(KL0(JROF,JLEV,3)+IV3L1) &
     &                       +PDLO5(JROF,JLEV,3) *PXSL5(KL0(JROF,JLEV,3)+IV3L2)
    ! interpolations in longitude, stencil level 4
    PZ145(JROF,JLEV)= (1._JPRB-PDLO5(JROF,JLEV,1))*PXSL5(KL0(JROF,JLEV,1)+IV4L1+ISHIFT2) &
     &                        +PDLO5(JROF,JLEV,1) *PXSL5(KL0(JROF,JLEV,1)+IV4L2+ISHIFT2)
    PZ245(JROF,JLEV)= (1._JPRB-PDLO5(JROF,JLEV,2))*PXSL5(KL0(JROF,JLEV,2)+IV4L1+ISHIFT2) &
     &                        +PDLO5(JROF,JLEV,2) *PXSL5(KL0(JROF,JLEV,2)+IV4L2+ISHIFT2)
    IF ((KQM == 1).OR.(KQM == 2)) THEN
      ! bound ZZ11
      ZMIN5=MINJ(PZF1115(JROF,JLEV),PZF2115(JROF,JLEV))
      ZMAX5=MAXJ(PZF1115(JROF,JLEV),PZF2115(JROF,JLEV))
      P11M5(JROF,JLEV)=MAXJ(ZMIN5,MINJ(ZMAX5,PZ115(JROF,JLEV)))
      ! bound ZZ21
      ZMIN5=MINJ(PZF1215(JROF,JLEV),PZF2215(JROF,JLEV))
      ZMAX5=MAXJ(PZF1215(JROF,JLEV),PZF2215(JROF,JLEV))
      P21M5(JROF,JLEV)=MAXJ(ZMIN5,MINJ(ZMAX5,PZ215(JROF,JLEV)))
      ! bound ZZ12
      ZMIN5=MINJ(PZF1125(JROF,JLEV),PZF2125(JROF,JLEV))
      ZMAX5=MAXJ(PZF1125(JROF,JLEV),PZF2125(JROF,JLEV))
      P12M5(JROF,JLEV)=MAXJ(ZMIN5,MINJ(ZMAX5,PZ125(JROF,JLEV)))
      ! bound ZZ22
      ZMIN5=MINJ(PZF1225(JROF,JLEV),PZF2225(JROF,JLEV))
      ZMAX5=MAXJ(PZF1225(JROF,JLEV),PZF2225(JROF,JLEV))
      P22M5(JROF,JLEV)=MAXJ(ZMIN5,MINJ(ZMAX5,PZ225(JROF,JLEV)))
    ELSE
      P11M5(JROF,JLEV)=PZ115(JROF,JLEV)
      P21M5(JROF,JLEV)=PZ215(JROF,JLEV)
      P12M5(JROF,JLEV)=PZ125(JROF,JLEV)
      P22M5(JROF,JLEV)=PZ225(JROF,JLEV)
    ENDIF

    ! interpolations in latitude, stencil levels 9, 0, 1, 2, 3, 4
    PZ5(JROF,JLEV,0)=(1._JPRB-PDLAT5(JROF,JLEV))*PZ195(JROF,JLEV) &
     &                       +PDLAT5(JROF,JLEV) *PZ295(JROF,JLEV)
    PZ5(JROF,JLEV,1)=         ZCLA05*PZ005(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,1)*PZ105(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,2)*PZ205(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,3)*PZ305(JROF,JLEV)
    PZ5(JROF,JLEV,2)=         ZCLA05*PZ015(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,1)*P11M5(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,2)*P21M5(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,3)*PZ315(JROF,JLEV)
    PZ5(JROF,JLEV,3)=         ZCLA05*PZ025(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,1)*P12M5(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,2)*P22M5(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,3)*PZ325(JROF,JLEV)
    PZ5(JROF,JLEV,4)=         ZCLA05*PZ035(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,1)*PZ135(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,2)*PZ235(JROF,JLEV) &
     &           +PCLA5(JROF,JLEV,3)*PZ335(JROF,JLEV)
    PZ5(JROF,JLEV,5)=(1._JPRB-PDLAT5(JROF,JLEV))*PZ145(JROF,JLEV) &
     &                       +PDLAT5(JROF,JLEV) *PZ245(JROF,JLEV)
    IF ((KQM == 1).OR.(KQM == 2)) THEN
      PZM5(JROF,JLEV,0:1)=PZ5(JROF,JLEV,0:1)
      ! bound Z(2):
      ZMIN5=MINJ(P11M5(JROF,JLEV),P21M5(JROF,JLEV))
      ZMAX5=MAXJ(P11M5(JROF,JLEV),P21M5(JROF,JLEV))
      PZM5(JROF,JLEV,2)=MAXJ(ZMIN5,MINJ(ZMAX5,PZ5(JROF,JLEV,2)))
      ! bound Z(3):
      ZMIN5=MINJ(PZ125(JROF,JLEV),PZ225(JROF,JLEV))
      ZMAX5=MAXJ(PZ125(JROF,JLEV),PZ225(JROF,JLEV))
      PZM5(JROF,JLEV,3)=MAXJ(ZMIN5,MINJ(ZMAX5,PZ5(JROF,JLEV,3)))
      PZM5(JROF,JLEV,4:5)=PZ5(JROF,JLEV,4:5)
    ELSE
      PZM5(JROF,JLEV,0:5)=PZ5(JROF,JLEV,0:5)
    ENDIF

    ! final interpolation in vertical by WENO scheme

    ! manually unrolled code to ensure vectorization
    !JJ=1,J0=1
    PFX5(JROF,JLEV,1)=(1._JPRB-PVINTW5(JROF,JLEV,1)-PVINTW5(JROF,JLEV,2) &
     &                        -PVINTW5(JROF,JLEV,3))  *PZM5(JROF,JLEV,1) &
     &  + PVINTW5(JROF,JLEV,1)*PZM5(JROF,JLEV,2)                         &
     &  + PVINTW5(JROF,JLEV,2)*PZM5(JROF,JLEV,3)                         &
     &  + PVINTW5(JROF,JLEV,3)*PZM5(JROF,JLEV,4)
    IF (YDDYN%LWENOBC .OR. (KNOWENO(JROF,JLEV) == 0)) THEN
      PBETA5(JROF,JLEV,1)=PC(1,1)*PZM5(JROF,JLEV,4)*PZM5(JROF,JLEV,4) &
       &                 +PC(1,2)*PZM5(JROF,JLEV,3)*PZM5(JROF,JLEV,3) &
       &                 +PC(1,3)*PZM5(JROF,JLEV,2)*PZM5(JROF,JLEV,2) &
       &                 +PC(1,4)*PZM5(JROF,JLEV,1)*PZM5(JROF,JLEV,1) &
       &                 +PC(1,5)*PZM5(JROF,JLEV,4)*PZM5(JROF,JLEV,3) &
       &                 +PC(1,6)*PZM5(JROF,JLEV,4)*PZM5(JROF,JLEV,2) &
       &                 +PC(1,7)*PZM5(JROF,JLEV,4)*PZM5(JROF,JLEV,1) &
       &                 +PC(1,8)*PZM5(JROF,JLEV,3)*PZM5(JROF,JLEV,2) &
       &                 +PC(1,9)*PZM5(JROF,JLEV,3)*PZM5(JROF,JLEV,1) &
       &                 +PC(1,10)*PZM5(JROF,JLEV,2)*PZM5(JROF,JLEV,1)
      !JJ=2,J0=2
      J0=2+MIN(0,KNOWENO(JROF,JLEV))
      PFX5(JROF,JLEV,2)=(1._JPRB-PVINTW5(JROF,JLEV,4)-PVINTW5(JROF,JLEV,5) &
       &                        -PVINTW5(JROF,JLEV,6)) *PZM5(JROF,JLEV,J0) &
       &  + PVINTW5(JROF,JLEV,4)*PZM5(JROF,JLEV,J0+1)                      &
       &  + PVINTW5(JROF,JLEV,5)*PZM5(JROF,JLEV,J0+2)                      &
       &  + PVINTW5(JROF,JLEV,6)*PZM5(JROF,JLEV,J0+3)
      PBETA5(JROF,JLEV,2)=PC(2,1)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0+3) &
       &                 +PC(2,2)*PZM5(JROF,JLEV,J0+2)*PZM5(JROF,JLEV,J0+2) &
       &                 +PC(2,3)*PZM5(JROF,JLEV,J0+1)*PZM5(JROF,JLEV,J0+1) &
       &                 +PC(2,4)*PZM5(JROF,JLEV,J0)*PZM5(JROF,JLEV,J0)     &
       &                 +PC(2,5)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0+2) &
       &                 +PC(2,6)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0+1) &
       &                 +PC(2,7)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0)   &
       &                 +PC(2,8)*PZM5(JROF,JLEV,J0+2)*PZM5(JROF,JLEV,J0+1) &
       &                 +PC(2,9)*PZM5(JROF,JLEV,J0+2)*PZM5(JROF,JLEV,J0)   &
       &                 +PC(2,10)*PZM5(JROF,JLEV,J0+1)*PZM5(JROF,JLEV,J0)
      ! JJ=3,J0=0
      J0=MAX(0,KNOWENO(JROF,JLEV))
      PFX5(JROF,JLEV,3)=(1._JPRB-PVINTW5(JROF,JLEV,7)-PVINTW5(JROF,JLEV,8) &
       &                        -PVINTW5(JROF,JLEV,9)) *PZM5(JROF,JLEV,J0) &
       &  + PVINTW5(JROF,JLEV,7)*PZM5(JROF,JLEV,J0+1)                      &
       &  + PVINTW5(JROF,JLEV,8)*PZM5(JROF,JLEV,J0+2)                      &
       &  + PVINTW5(JROF,JLEV,9)*PZM5(JROF,JLEV,J0+3)
      PBETA5(JROF,JLEV,3)=PC(3,1)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0+3) &
       &                 +PC(3,2)*PZM5(JROF,JLEV,J0+2)*PZM5(JROF,JLEV,J0+2) &
       &                 +PC(3,3)*PZM5(JROF,JLEV,J0+1)*PZM5(JROF,JLEV,J0+1) &
       &                 +PC(3,4)*PZM5(JROF,JLEV,J0)*PZM5(JROF,JLEV,J0)     &
       &                 +PC(3,5)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0+2) &
       &                 +PC(3,6)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0+1) &
       &                 +PC(3,7)*PZM5(JROF,JLEV,J0+3)*PZM5(JROF,JLEV,J0)   &
       &                 +PC(3,8)*PZM5(JROF,JLEV,J0+2)*PZM5(JROF,JLEV,J0+1) &
       &                 +PC(3,9)*PZM5(JROF,JLEV,J0+2)*PZM5(JROF,JLEV,J0)   &
       &                 +PC(3,10)*PZM5(JROF,JLEV,J0+1)*PZM5(JROF,JLEV,J0)

      PWW25(JROF,JLEV,1)=(PBETA5(JROF,JLEV,1)+ZEPS)**PALPHA(JLEV) ! Denominator
      PWW25(JROF,JLEV,2)=(PBETA5(JROF,JLEV,2)+ZEPS)**PALPHA(JLEV) ! Denominator
      PWW25(JROF,JLEV,3)=(PBETA5(JROF,JLEV,3)+ZEPS)**PALPHA(JLEV) ! Denominator
      ! Security (not projected to TL/AD)
      PWW25(JROF,JLEV,1)=SIGN(MAX(ABS(PWW25(JROF,JLEV,1)),ZEPS_MAX),PWW25(JROF,JLEV,1))
      PWW25(JROF,JLEV,2)=SIGN(MAX(ABS(PWW25(JROF,JLEV,2)),ZEPS_MAX),PWW25(JROF,JLEV,2))
      PWW25(JROF,JLEV,3)=SIGN(MAX(ABS(PWW25(JROF,JLEV,3)),ZEPS_MAX),PWW25(JROF,JLEV,3))
      PWW5(JROF,JLEV,1)=PCW5(JROF,JLEV,1)/PWW25(JROF,JLEV,1)
      PWW5(JROF,JLEV,2)=PCW5(JROF,JLEV,2)/PWW25(JROF,JLEV,2)
      PWW5(JROF,JLEV,3)=PCW5(JROF,JLEV,3)/PWW25(JROF,JLEV,3)

      PSW5(JROF,JLEV)=PWW5(JROF,JLEV,1)+PWW5(JROF,JLEV,2)+PWW5(JROF,JLEV,3)

      PWW15(JROF,JLEV,1)=PWW5(JROF,JLEV,1)/PSW5(JROF,JLEV) 
      PWW15(JROF,JLEV,2)=PWW5(JROF,JLEV,2)/PSW5(JROF,JLEV)

      PXF_5(JROF,JLEV)=PWW15(JROF,JLEV,1)*(PFX5(JROF,JLEV,1)-PFX5(JROF,JLEV,3))  &
       &             + PWW15(JROF,JLEV,2)*(PFX5(JROF,JLEV,2)-PFX5(JROF,JLEV,3))  &
       &                                 + PFX5(JROF,JLEV,3)
    ELSE
      PXF_5(JROF,JLEV)=PFX5(JROF,JLEV,1)
    ENDIF

  ENDDO
ENDDO

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRI_WENO_5',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRI_WENO_5
