SUBROUTINE LARMES_XYZ5(YDGEOMETRY,YDRIP,YDML_DYN,KST,KPROF, &
 & YDSL,KSTABUF,PB15,PB2,PWRL95,PSAVEDP5,&
 & PLSDEPI,KIBL,KDEP,KNOWENO,PSCO5,PLEV5,PCCO5,PUF5,   &
 & PVF5,PZF5,KL0,KLH0,KLEV,PLSCAW5,PRSCAW5)

!**** *LARMES_XYZ5 - semi-LAgrangian scheme:
!       calculates DP on the sphere in Cartesian co-ordinate system XYZ

!     Purpose.
!     --------

!     The computation of the location of the interpolation point of
!     the lagrangian trajectory is performed by SETTLS iterative
!     scheme expressed in a horizontal Cartesian/vertical eta co-ordinate system (X,Y,Z,eta)
!     where X,Y,Z are coordinates of points on the surface of the sphere while
!     eta is the vertical coordinate.
!     

!**   Interface.
!     ----------
!        *CALL* *LARMES_XYZ5(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST      - first element of arrays where computations are performed.
!          KPROF    - depth of work.
!          YDSL     - SL_STRUCT definition
!          KSTABUF  - for a latitude IGL, KSTABUF(IGL) is the
!                     address of the element corresponding to
!                     (ILON=1,IGL) in the NPROMA arrays.
!          PB15     - SLBUF1-buffer for interpolations (trajectory).
!          PB2      - SLBUF2-buf to communicate info from non lag. to lag. dyn.
!          PWRL95   - Etadot vertical velocity at t-dt
!          PSAVEDP5 - departure point coordinates (lon,lat,eta) from previous timestep
!          PLSDEPI  - (Number of points by latitude) / (2 * PI) .
!          KIBL     - index into YRCSGEOM/YRGSGEOM instances in YDGEOMETRY

!        OUTPUT:
!          PSCO5     - information about geographic position of interpol. point. (not used
!                     here but provided for compatibility with larcina)
!          PLEV5     - vertical coordinate of the interpolation point.
!          PCCO5     - information about comput. space position of interpol. point.
!          PUF5      - U-comp of wind necessary to
!                     find the position of the origin point,
!                     in a local repere linked to computational sphere.
!          PVF5      - V-comp of wind necessary to
!                     find the position of the origin point,
!                     in a local repere linked to computational sphere.
!          PWF5      - interpolated etadot used to find the vertical displacement.
!          KL0       - index of the four western points
!                     of the 16 points interpolation grid.
!          KLH0      - second value of index of the four western points
!                     of the 16 points interpolation grid if needed.
!          KLEV      - lower level of the vertical interpolation
!                     grid needed for vertical interpolations.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See tech memo XXX.

!     Externals.
!     ----------
!        Calls  LARCINA.
!        Is called by LAPINEA5 (3D model)

!     Reference.
!     ----------

!     Author.
!     -------
!     M. Diamantakis

!     Modifications.
!     --------------
! End Modifications
!     ------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST             , ONLY : RPI
USE YOMRIP             , ONLY : TRIP
USE YOMCT3             , ONLY : NSTEP
USE EINT_MOD           , ONLY : SL_STRUCT
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
TYPE(TRIP)        ,INTENT(IN)    :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(YDSL%NDGSAH:YDSL%NDGENH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(YDSL%NASLB1,YDML_DYN%YRPTRSLB15%NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB2%NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(YDSL%NDGSAH:YDSL%NDGENH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSAVEDP5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTSCO%NDIM, &
 & YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTCCO%NDIM, &
 & YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP-1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP-1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP-1)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3,YDML_DYN%YRDYN%NITMP)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTLSCAW%NDIM, &
 & YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTRSCAW%NDIM, &
 & YDML_DYN%YRDYN%NITMP)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDEP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNOWENO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVI, IROT, ITIP
INTEGER(KIND=JPIM) :: JLEV, JROF, JITER
INTEGER(KIND=JPIM) :: ISTEPSAVE
INTEGER(KIND=JPIM) :: IUN_VSEPC, IUN_VSEPL

LOGICAL :: LLINTV, LLSLHD, LLSLHDQUAD
LOGICAL :: LL_SLDPSAVE_ACTIVE, LLFINDVSEP

REAL(KIND=JPRB) :: ZDT2
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX
REAL(KIND=JPRB) :: ZSINLAT05, ZCOSLAT05, ZSINDLON5, ZCOSDLON5
REAL(KIND=JPRB) :: ZQ115, ZQ125, ZQ215, ZQ225, ZQ335
REAL(KIND=JPRB) :: ZUN_KAPPA(1),ZUN_KAPPAT(1),ZUN_KAPPAM(1),ZUN_KAPPAH(1)
REAL(KIND=JPRB) :: ZRDP5, ZXDP5, ZYDP5, ZZDP5, ZLEVO5, ZLON25, ZPI2
REAL(KIND=JPRB) :: ZUN_STDDISU(1),ZUN_STDDISV(1),ZUN_STDDISW(1)

REAL(KIND=JPRB) :: ZWF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZUN_WFSM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "larcina.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMES_XYZ5',0,ZHOOK_HANDLE)

ASSOCIATE( YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM,   &
 &  YDMP=>YDGEOMETRY%YRMP,YDSTA=>YDGEOMETRY%YRSTA,YDVETA=>YDGEOMETRY%YRVETA,            &
 &  YDCSGEOM=>YDGEOMETRY%YRCSGEOM(KIBL),YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL),            &
 &  YDDYN=>YDML_DYN%YRDYN,YDPTRSLB15=>YDML_DYN%YRPTRSLB15,YDPTRSLB2=>YDML_DYN%YRPTRSLB2,&
 &  YDTCCO=>YDML_DYN%YYTCCO)

ASSOCIATE(LSLDP_SAVE=>YDDYN%LSLDP_SAVE,LRHS_CURV=>YDDYN%LRHS_CURV,          &  
 &   NPROMA=>YDDIM%NPROMA, NFLEVG=>YDDIMV%NFLEVG,NITMP=>YDDYN%NITMP,        & 
 &   VETAON=>YDDYN%VETAON, VETAOX=>YDDYN%VETAOX,                            &
 &   MSLB1UR05=>YDPTRSLB15%MSLB1UR05, MSLB1VR05=>YDPTRSLB15%MSLB1VR05,      &
 &   MSLB1ZR05=>YDPTRSLB15%MSLB1ZR05, MSLB1WR05=>YDPTRSLB15%MSLB1WR05,      &
 &   MSLB2URL5=>YDPTRSLB2%MSLB2URL5, MSLB2VRL5=>YDPTRSLB2%MSLB2VRL5,        & 
 &   MSLB2WRL5=>YDPTRSLB2%MSLB2WRL5, MSLB2ZRL5=>YDPTRSLB2%MSLB2ZRL5,        & 
 &   RTDT=>YDRIP%RTDT)
!------------------------------------------------------------------
!             PRELIMINARY INITIALISATIONS AND TESTS.
!------------------------------------------------------------------
ZPI2=2.0_JPRB*RPI
ZDT2=0.5_JPRB*RTDT
ZVETAON=(1.0_JPRB-VETAON)*YDVETA%VETAH(0)+VETAON*YDVETA%VETAF(1)
ZVETAOX=(1.0_JPRB-VETAOX)*YDVETA%VETAH(NFLEVG)+VETAOX*YDVETA%VETAF(NFLEVG)
ISTEPSAVE=1
IF (LSLDP_SAVE .AND. NSTEP<ISTEPSAVE) THEN
  LL_SLDPSAVE_ACTIVE=.FALSE.
ELSE
  LL_SLDPSAVE_ACTIVE=LSLDP_SAVE
ENDIF
!*       Flags for LARCINA call
!
IHVI=0 
IROT=0
ITIP=1
LLINTV=.TRUE.
LLSLHD=.FALSE.
LLSLHDQUAD=.FALSE.
LLFINDVSEP=.FALSE.
!------------------------------------------------------------------------------------
! Starting values for SETTLS iter in cartesian coordinates X,Y,Z
!------------------------------------------------------------------------------------
JITER=1
IF (LL_SLDPSAVE_ACTIVE) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PCCO5(JROF,JLEV,YDTCCO%M_RLON,JITER)=PSAVEDP5(JROF,JLEV,1)
      PCCO5(JROF,JLEV,YDTCCO%M_RLAT,JITER)=PSAVEDP5(JROF,JLEV,2)
      IF ( PWRL95(JROF,JLEV)*PB2(JROF,MSLB2WRL5+JLEV-1) > 0.0_JPRB ) THEN
        PLEV5(JROF,JLEV,JITER)=PSAVEDP5(JROF,JLEV,3)
      ELSE ! use 1st order Euler predictor if time oscilation detected
        ZLEVO5=YDVETA%VETAF(JLEV)-RTDT*PB2(JROF,MSLB2WRL5+JLEV-1)  
        PLEV5(JROF,JLEV,JITER)=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
      ENDIF
    ENDDO
  ENDDO
ELSE !
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZXDP5  = YDGSGEOM%GEXCO(JROF) - RTDT*PB2(JROF,MSLB2URL5+JLEV-1)
      ZYDP5  = YDGSGEOM%GEYCO(JROF) - RTDT*PB2(JROF,MSLB2VRL5+JLEV-1)
      ZZDP5  = YDGSGEOM%GEZCO(JROF) - RTDT*PB2(JROF,MSLB2ZRL5+JLEV-1)
      ZRDP5  = ZZDP5/SQRT(ZXDP5*ZXDP5+ZYDP5*ZYDP5+ZZDP5*ZZDP5)
! Compute corresponding longitude,latitude of the DP
      ZLON25 = ATAN2(ZYDP5,ZXDP5)
      PCCO5(JROF,JLEV,YDTCCO%M_RLON,JITER)=(0.5_JPRB-SIGN(0.5_JPRB,ZLON25))*ZPI2+ZLON25
      PCCO5(JROF,JLEV,YDTCCO%M_RLAT,JITER)=ASIN(ZRDP5)
      ZLEVO5 = YDVETA%VETAF(JLEV) - RTDT*PB2(JROF,MSLB2WRL5+JLEV-1)
      PLEV5(JROF,JLEV,JITER)=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
    ENDDO
  ENDDO
ENDIF
!------------------------------------------------------------------------------------
! Iterate to find the DP
!------------------------------------------------------------------------------------
DO JITER=2, NITMP
  CALL LARCINA(YDGEOMETRY,YDML_DYN,KST,KPROF,YDSL,IHVI,KSTABUF,LLFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
    & ITIP,IROT,.FALSE.,PLSDEPI,&
    & KIBL,PSCO5(:,:,:,JITER-1),PLEV5(:,:,JITER-1), &
    & ZUN_KAPPA,ZUN_KAPPAT,ZUN_KAPPAM,ZUN_KAPPAH,&
    & ZUN_STDDISU,ZUN_STDDISV,ZUN_STDDISW,&
    & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1ZR05),PB15(1,MSLB1WR05), &
    & IUN_VSEPC,IUN_VSEPL,PCCO5(:,:,:,JITER-1), &
    & PUF5(:,:,JITER-1),PVF5(:,:,JITER-1),PZF5(:,:,JITER-1),ZWF5,ZUN_WFSM,&
    & KL0(:,:,:,JITER-1),KLH0,KLEV,PLSCAW5(:,:,:,JITER-1),PRSCAW5(:,:,:,JITER-1),    &
    & KDEP(:,:,JITER-1),KNOWENO(:,:,JITER-1))
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZXDP5 = YDGSGEOM%GEXCO(JROF) - ZDT2*(PUF5(JROF,JLEV,JITER-1)+PB2(JROF,MSLB2URL5+JLEV-1))
      ZYDP5 = YDGSGEOM%GEYCO(JROF) - ZDT2*(PVF5(JROF,JLEV,JITER-1)+PB2(JROF,MSLB2VRL5+JLEV-1))
      ZZDP5 = YDGSGEOM%GEZCO(JROF) - ZDT2*(PZF5(JROF,JLEV,JITER-1)+PB2(JROF,MSLB2ZRL5+JLEV-1))
      ZRDP5 = ZZDP5/SQRT(ZXDP5*ZXDP5+ZYDP5*ZYDP5+ZZDP5*ZZDP5)
! Compute corresponding spherical coordinates of DP: lambda_d, theta_d
      ZLON25 = ATAN2(ZYDP5,ZXDP5)
      PCCO5(JROF,JLEV,YDTCCO%M_RLON,JITER)=(0.5_JPRB-SIGN(0.5_JPRB,ZLON25))*ZPI2+ZLON25
      PCCO5(JROF,JLEV,YDTCCO%M_RLAT,JITER)=ASIN(ZRDP5)
!-------------------------------------------------------------------------------------------
! Compute vertical coordinate of DP eta_d
!-------------------------------------------------------------------------------------------
      ZLEVO5 = YDVETA%VETAF(JLEV) - ZDT2*(ZWF5(JROF,JLEV)+PB2(JROF,MSLB2WRL5+JLEV-1))
      PLEV5(JROF,JLEV,JITER) = MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
    ENDDO
  ENDDO
ENDDO
!----------------------------------------------------------------------------------
! Compute rotation matrix elements according to Staniforth et al, QJRMS 2010
! equivalent to Temperton et al, QJRMS 2001
!----------------------------------------------------------------------------------
IF (.NOT.LRHS_CURV) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZSINLAT05=SIN(PCCO5(JROF,JLEV,YDTCCO%M_RLAT,NITMP))
      ZCOSLAT05=COS(PCCO5(JROF,JLEV,YDTCCO%M_RLAT,NITMP))
      ZSINDLON5=SIN(YDGSGEOM%GELAM(JROF)-PCCO5(JROF,JLEV,YDTCCO%M_RLON,NITMP))
      ZCOSDLON5=COS(YDGSGEOM%GELAM(JROF)-PCCO5(JROF,JLEV,YDTCCO%M_RLON,NITMP))
      ZQ115=ZCOSDLON5
      ZQ125=ZSINLAT05*ZSINDLON5
      ZQ215=-YDGSGEOM%GEMU(JROF)*ZSINDLON5
      ZQ225=YDGSGEOM%GSQM2(JROF)*ZCOSLAT05+YDGSGEOM%GEMU(JROF)*ZSINLAT05*ZCOSDLON5
      ZQ335=YDGSGEOM%GEMU(JROF)*ZSINLAT05+YDGSGEOM%GSQM2(JROF)*ZCOSLAT05*ZCOSDLON5
      PCCO5(JROF,JLEV,YDTCCO%M_RQX,NITMP)=(ZQ115+ZQ225)/(1.0_JPRB+ZQ335)
      PCCO5(JROF,JLEV,YDTCCO%M_RQY,NITMP)=(ZQ125-ZQ215)/(1.0_JPRB+ZQ335)
    ENDDO
  ENDDO
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARMES_XYZ5',1,ZHOOK_HANDLE)
END SUBROUTINE LARMES_XYZ5
