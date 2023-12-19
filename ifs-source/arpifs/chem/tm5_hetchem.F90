SUBROUTINE TM5_HETCHEM(YDEAERSNK,YDEAERATM,&
     & KIDIA, KFDIA, KLON, KAEROC, PQP, PTP, PRSF1, PAEROP, &
     & PRAT_N2O5)



!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!   evaluation of reaction rates (and photolysis rates)
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_calrates* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KAEROC : dimension of aerosol field
! PQP     (KLON)         :  SPECIFIC HUMIDITY            (kg/kg)
! PTP     (KLON)         :  TEMPERATURE                  (K)
! PRSF1(KLON)             : FULL-LEVEL PRESSURE          (Pa)
! PAEROP(KLON,KAEROC)  : Aerosol concentrations  (kg/kg)
!
!
! OUTPUTS:
! -------
! PRAT_N2O5  (KLON)      : N2O5 heterogeneous reaction rate
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2018-09-25 extracted from tm5_calrates.F90



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOMCST   , ONLY : RPI, RD
USE YOEAERATM, ONLY : TEAERATM
USE YOEAERSNK ,ONLY : TEAERSNK

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(TEAERSNK),    INTENT(IN)    :: YDEAERSNK
TYPE(TEAERATM),    INTENT(IN)    :: YDEAERATM
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA, KFDIA, KLON, KAEROC  
REAL(KIND=JPRB),   INTENT(IN)    :: PRSF1(KLON)
REAL(KIND=JPRB),   INTENT(IN)    :: PTP(KLON)   
REAL(KIND=JPRB),   INTENT(IN)    :: PQP(KLON)

REAL(KIND=JPRB),   INTENT(IN)    :: PAEROP(KLON,KAEROC)

REAL(KIND=JPRB),   INTENT(OUT)   :: PRAT_N2O5(KLON)    

! * LOCAL 

INTEGER(KIND=JPIM)            :: IAER,IAERH,ISSO4,INBSS,INBDU, INBBC, INBSU, INBST, INBOM
INTEGER(KIND=JPIM)            :: IRH, JTAB

! * aerosol chemistry of n2o5
REAL(KIND=JPRB)               :: ZKT_AER_N2O5, ZM_AER, ZRHO_P, ZVFRAC
REAL(KIND=JPRB)               :: ZRH,ZWV, ZTR, ZR_EFF
REAL(KIND=JPRB), PARAMETER    :: ZRHO_SS=2.2 ! gr/cm^3 ! mean density sea salt. Is this correct?
REAL(KIND=JPRB), PARAMETER    :: ZRHO_DD=2.5 ! gr/cm^3 ! mean density dessert dust. Is this correct?
REAL(KIND=JPRB), PARAMETER    :: ZRHO_OM=1.8  ! gr/cm^3
REAL(KIND=JPRB), PARAMETER    :: ZRHO_BC=1.0  ! gr/cm^3
REAL(KIND=JPRB), PARAMETER    :: ZRHO_SO4=1.7  ! gr/cm^3
REAL(KIND=JPRB), PARAMETER    :: ZRHO_H2O=1.0  ! gr/cm^3 (water)

!* tentative sea salt effective radii (cm).
REAL(KIND=JPRB), DIMENSION(3), PARAMETER    :: ZR_SS=(/0.1E-4,0.7E-4,8.E-4/)
!* Taken from J.J.Morcrette
REAL(KIND=JPRB), DIMENSION(3), PARAMETER    :: ZR_DD=(/0.051E-4,0.81E-4,18.E-4/)
REAL(KIND=JPRB), PARAMETER    :: ZR_OM = 0.13E-4 !cm
REAL(KIND=JPRB), PARAMETER    :: ZR_BC = 0.04E-4 !cm
REAL(KIND=JPRB), PARAMETER    :: ZR_SO4 = 0.18E-4   !cm SO4 dry particle radius, Martin et al., 2003

!* Growth factors corresponding to RH table as given in RRHTAB, according to J.J. Morcrette
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_SO4= &
         & (/1.00,1.00,1.00,1.00,1.169,1.220,1.282,1.363,1.485,1.581,1.732,2.085/)
! According to Chin et al., AMS 2002
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_BC= &
         & (/1.00,1.00,1.00,1.00,1.00 ,1.000,1.000,1.000,1.200,1.300,1.400,1.500/)
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_OM= &
         & (/1.00,1.00,1.00,1.00,1.169,1.200,1.300,1.400,1.500,1.550,1.600,1.800/)
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_SS= &
         & (/1.00,1.00,1.00,1.00,1.200,1.600,1.700,1.800,2.000,2.200,2.400,2.900/)

REAL(KIND=JPRB):: ZDG, ZRHO

!VH Standard settings for g_n2o5
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_SS=0.02
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_DD=0.01 ! Tang et al., ACP 2010
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_OM=0.02
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_BC=0.01 ! Tang et al., ACP 2010
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_SO4=0.02 ! e.g. Macintyre and Evans, ACP 2010
REAL(KIND=JPRB)               :: ZC_THERMAL_N2O5
! NO3 uptake...

REAL(KIND=JPRB)               :: ZSAD_AER,ZSAD_AERT

REAL(KIND=JPRB)               :: ZMH2O=18.0152
REAL(KIND=JPRB)               :: ZMAIR=28.9644
REAL(KIND=JPRB), PARAMETER    :: ZM_N2O5 =  (2*14+5*16.)/6.02E23 *1E-3 ! N2O5 mass, kg/molec

! * help variables
REAL(KIND=JPRB)      :: ZTEMP


REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "abor1.intfb.h"


IF (LHOOK) CALL DR_HOOK('TM5_HETCHEM',0,ZHOOK_HANDLE )
ASSOCIATE(RRHTAB=>YDEAERSNK%RRHTAB, RSSGROWTH_RHTAB=>YDEAERSNK%RSSGROWTH_RHTAB, &
 & RSSDENS_RHTAB=>YDEAERSNK%RSSDENS_RHTAB, &
 & NTYPAER=>YDEAERATM%NTYPAER, &
 & RSS_DRY_DIAFAC=>YDEAERATM%RSS_DRY_DIAFAC, &
 & RSS_DRY_MASSFAC=>YDEAERATM%RSS_DRY_MASSFAC)


!1.0 calculate heterogeneous removal constants of n2o5
!*   via kt=(r/Dg + 4/vgamma)^{-1} * A [cm2/cm3]
!*   on aerosol
!*   to be included in gas phase chemistry

DO JL = KIDIA,KFDIA

    ZTEMP=PTP(JL)
    ! air density (kg/m3)
    ZRHO = PRSF1(JL)/(RD*ZTEMP)

    !* 1.1 initialize to zero
    PRAT_N2O5(JL) = 0._JPRB

    !
    ZC_THERMAL_N2O5 = SQRT (8*1.38E-23 *ZTEMP /(RPI* ZM_N2O5 ) )  * 1E2 ! m/s -> cm/sec
    ZDG=0.1E5_JPRB/PRSF1(JL)     !simple approximation for diffusion coeff. [cm2/s]

    ZSAD_AERT=0.
    INBSS=NTYPAER(1)
    INBDU=NTYPAER(1)+NTYPAER(2)
    INBOM=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)
    INBBC=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)
    INBSU=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)
    INBST=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(7)

    ! relative humidity
    ZTR = 1._JPRB - 373.15/ZTEMP
    ZWV = EXP((((-.1299_JPRB*ZTR-.6445)*ZTR-1.976_JPRB)*ZTR+13.3185_JPRB)*ZTR)
    ZRH = PQP(JL)*PRSF1(JL)*ZMAIR /(ZMH2O* 1013.25_JPRB*ZWV)
    ZRH = MAX(MIN(ZRH,99.9_JPRB),0.01_JPRB)   !limit rh between 0-100%

    ! Get table index...
    DO JTAB=1,12
      IF (ZRH > RRHTAB(JTAB)) THEN
        IRH = JTAB
      ENDIF
    ENDDO
    
    ! Sea salt...
      IF (NTYPAER(1) /= 0) THEN
        IAERH=1
        DO IAER=1,INBSS
        ! kg/kg -> g/cm^3 ...
          ZM_AER=PAEROP(JL,IAER)*RSS_DRY_MASSFAC*ZRHO * 1E-3

          ! effective wet particle radius
          ZR_EFF=ZR_SS(IAERH)*RSS_DRY_DIAFAC * ZRH_GROWTH_SS(IRH)

          ! Volume fraction dry over full aerosol particle
          ZVFRAC = 1.0 / ZRH_GROWTH_SS(IRH)**3
 
          ! particle density (combination of dry aerosol + water)
          ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_SS 

          !aerosol SAD (cm^2/cm^3)
          ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 

          ! accumulate total SAD
          ZSAD_AERT=ZSAD_AERT+ZSAD_AER 

          ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_SS)))
          PRAT_N2O5(JL) = PRAT_N2O5(JL) + ZKT_AER_N2O5*ZSAD_AER

          IAERH=IAERH+1
        ENDDO
      ENDIF
    ! Dust... (independent to RH)
      IF (NTYPAER(2) /= 0) THEN
        IAERH=1
        DO IAER=INBSS+1,INBDU
          ! kg/kg -> g/cm^3 ...
          ZM_AER=PAEROP(JL,IAER)*ZRHO * 1E-3
          ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_DD * ZR_DD(IAERH) ) 
          ZSAD_AERT=ZSAD_AERT+ZSAD_AER 
          ! Only assume aged (hydrophilic ?) dust aerosol
          ! will contain some water 
        
          ZKT_AER_N2O5=1._JPRB/((ZR_DD(IAERH)/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_DD)))
          PRAT_N2O5(JL) = PRAT_N2O5(JL) + ZKT_AER_N2O5*ZSAD_AER
 
          IAERH=IAERH+1
        ENDDO
      ENDIF
    ! Particulate Organic Matter... (only hydrophylic...)
      IF (NTYPAER(3) /= 0) THEN
        IAERH=1
        DO IAER=INBDU+1,INBDU+1
          ! kg/kg -> g/cm^3 ...
          ZM_AER=PAEROP(JL,IAER)*ZRHO * 1E-3
          ! Volume fraction dry over full aerosol particle
          ZR_EFF=ZR_OM * ZRH_GROWTH_OM(IRH)
          ZVFRAC = 1.0 / ZRH_GROWTH_OM(IRH)**3
          ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_OM 

          ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF) 
          ZSAD_AERT=ZSAD_AERT+ZSAD_AER 

          ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_OM)))
          PRAT_N2O5(JL) = PRAT_N2O5(JL) + ZKT_AER_N2O5*ZSAD_AER

          IAERH=IAERH+1
        ENDDO
      ENDIF
      ! Black Carbon... (only hydrophylic...)
      IF (NTYPAER(4) /= 0) THEN
        IAERH=1
        DO IAER=INBOM+1,INBOM+1
          ! kg/kg -> g/cm^3 ...
          ZM_AER=PAEROP(JL,IAER)*ZRHO * 1E-3

          ! Volume fraction dry over full aerosol particle
          ZR_EFF=ZR_BC * ZRH_GROWTH_BC(IRH)
          ZVFRAC = 1.0 / ZRH_GROWTH_BC(IRH)**3
          ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_BC 

          ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF) 
          ZSAD_AERT=ZSAD_AERT+ZSAD_AER 
          ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_BC)))

          PRAT_N2O5(JL) = PRAT_N2O5(JL) + ZKT_AER_N2O5*ZSAD_AER

          IAERH=IAERH+1
        ENDDO
      ENDIF

    ! SO4...
      IF (NTYPAER(5) /= 0) THEN
        ISSO4=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+1
        ! kg/kg -> g/cm^3 
        ZM_AER=PAEROP(JL,ISSO4)*ZRHO * 1E-3

      ! Volume fraction dry over full aerosol particle
        ZR_EFF=ZR_SO4 * ZRH_GROWTH_SO4(IRH)
        ZVFRAC = 1.0/ ZRH_GROWTH_SO4(IRH)**3
        ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_SO4 
      !ZSAD_AER: Units: (cm^2/cm^3)

        ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 
        ZSAD_AERT=ZSAD_AERT+ZSAD_AER
        ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_SO4)))

        !Pozzoli et al.,2008  / Liao & Seinfeld, JGR 2005
        ! ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(2.4e4_JPRB*Zg_n2o5_Liao)))
        PRAT_N2O5(JL) = PRAT_N2O5(JL) + ZKT_AER_N2O5*ZSAD_AER
      ENDIF
  
ENDDO


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TM5_HETCHEM',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_HETCHEM

