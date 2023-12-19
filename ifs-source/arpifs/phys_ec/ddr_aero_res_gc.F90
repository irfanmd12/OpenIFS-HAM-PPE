SUBROUTINE DDR_AERO_RES_GC(PTS, PZ0, PLEV_HEIGHT, PUSTAR, PAIRDEN, PHFLUX, PRAERO)

!!**** Subroutine to compute aerodynamic resistances for wesely scheme
!!       
!!
!!    INTERFACE.
!!    ----------
!!    Called from depvel_gc.F90
!!  
!!    PURPOSE
!!    -------
!!    The purpose of this routine is to compute aerodynamic resistances.
!!   
!!    METHOD
!!    ------
!!
!! INPUTS:
!! -------
!!
!! PTS          : Surface temperature
!! PZ0          : Roughness height
!! PLEV_HEIGHT  : Height of first layer of model
!! PUSTER       : Ustar
!! PAIRDEN      : Air density, kg/m3
!! HFLEX        : Sensible heat flux
!!
!! OUTPUTS:
!! -------
!! PRAERO      : Aerodynamic resistance
!!
!! LOCAL:
!! -------
!!
!!    AUTHOR
!!    ------
!!    D. Finch 19/11/2020
!!
!!-------------------------------------------------------------------------------
  

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMCST,    ONLY : RG
USE DRYDEP_PAR,ONLY : PPKARMAN
USE YOMHOOK,   ONLY : LHOOK,   DR_HOOK, JPHOOK

IMPLICIT NONE

REAL (KIND=JPRB), INTENT(IN)  :: PTS ! Surface temperature
REAL (KIND=JPRB), INTENT(IN)  :: PLEV_HEIGHT ! Height of the first model layer (m)
REAL (KIND=JPRB), INTENT(IN)  :: PZ0 ! Roughness height
REAL (KIND=JPRB), INTENT(IN)  :: PUSTAR ! U*
REAL (KIND=JPRB), INTENT(IN)  :: PAIRDEN ! Density of air
REAL (KIND=JPRB), INTENT(IN)  :: PHFLUX ! Sensible Heat flux
REAL (KIND=JPRB), INTENT(OUT) :: PRAERO ! Aerodynamic resistance

!! Local variables
REAL(KIND=JPRB) ::    ZREYNO ! Reynolds number - defines is a surface is aerodynamically rough
REAL(KIND=JPRB) ::    ZCORR1
REAL(KIND=JPRB) ::    ZCZ ! Mid point of 1st model lev (m)
REAL(KIND=JPRB) ::    ZMOL ! Monin-Obukov length (m)
REAL(KIND=JPRB) ::    Z0MOL
REAL(KIND=JPRB) ::    ZXNU ! Kinematic vistocity of air (m2/s)
REAL(KIND=JPRB) ::    ZTEMP1, ZTEMP2, ZTEMP3, ZTEMP4 ! Mid-point steps in calculation
REAL(KIND=JPRB) ::    ZNUMERATOR, ZDENOMINATOR ! For Monin-Obukov calc.
REAL(KIND=JPRB) ::    ZCKUSTR,ZC1


REAL(KIND=JPRB), PARAMETER ::    ZCP = 1000._JPRB ! Specific heat of air at constant P

REAL(KIND=JPHOOK) ::    ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DDR_AERO_RES_GC',0,ZHOOK_HANDLE)

!   The aerodynamic resistance PRAERO is integrated from altitude z0+d up
!   to the altitude z1 at which the dry deposition velocity is to be
!   referenced. The integration corrects for stability using Monin-
!   Obukhov similarity formulas from Businger et al. [1971] which
!   apply over the range -2.5 < z/zMO < 1.5 (see their Figure 2).
!   Under very unstable conditions when z1 > -2.5 zMO, we assume that
!   there is no resistance to transfer in the convective column
!   between zMO and z1. Under very stable conditions when z1 > 1.5 zMO
!   we assume that vertical transfer in the column between zMO and z1
!   is strongly suppressed so that the deposition velocity at altitude
!   z1 is very low.

ZCKUSTR = PPKARMAN * PUSTAR ! Von karman * Ustar

! Calculate the kinematic viscosity XNU (m2 s-1) of air
! as a function of temperature.
! The kinematic viscosity is used to calculate the roughness heights
! over water surfaces and to diagnose whether such surfaces are
! aerodynamically rough or smooth using a Reynolds number criterion.
! The expression for the temperature dependence of XNU
! is from the FORTRAN code in Appendix II of Wesely [1988];

ZC1 = PTS/273.15_JPRB
ZXNU = 0.151_JPRB*(ZC1**1.77_JPRB)*1.E-4_JPRB

!   The Reynolds number REYNO diagnoses whether a surface is
!   aerodynamically rough (REYNO > 1) or smooth.
ZREYNO = PUSTAR*PZ0/ZXNU

!  ZCZ = PLEV_HEIGHT / 2.0_JPRB ! Get mid point of first mode level - devision is not needed !!
ZCZ = PLEV_HEIGHT ! Get mid point of first mode level

! Calculate Monin-Obukov length
!=================================================================
! The direct computation of the Monin-Obhukov length is:
!
!            - Air density * CP * T(surface air) * Ustar^3
!    OBK =  -----------------------------------------------
!              K       * g  * Sensible Heat flux
!
! CP    = 1000 J / kg / K = specific heat of air at constant P
! K     = 0.4             = Von Karman's constant
!
!
!  Also test the denominator in order to prevent div by zero.
!=================================================================

ZNUMERATOR = - PAIRDEN * ZCP * PTS * (PUSTAR**3)
ZDENOMINATOR = PPKARMAN * RG * PHFLUX

! Prevent divide by zero
IF ( ABS( ZDENOMINATOR ) > 0._JPRB ) THEN
    ZMOL = ZNUMERATOR / ZDENOMINATOR
ELSE
    ZMOL = 1.E+5_JPRB
ENDIF

ZCORR1 = ZCZ/ZMOL
Z0MOL = PZ0/ZMOL

! Set a minimum value to -2.5
ZCORR1 = MAX(-2.5_JPRB,ZCORR1)

IF ( ZREYNO < 0.1_JPRB ) THEN
    ! Suppress drydep over smooth surfaces by setting PRAERO to
    ! a large value (1e4).  This prevents negative dry deposition
    ! velocities when u* is very small
    PRAERO = 1.E+4_JPRB
ELSE

    ! Aerodynamically rough surface.
    IF (ZCORR1 < 0._JPRB) THEN
        ZTEMP1 = (1._JPRB - 15._JPRB*ZCORR1)**0.5_JPRB
        ZTEMP2 = (1._JPRB - 15._JPRB*Z0MOL)**0.5_JPRB
        ZTEMP3 = ABS((ZTEMP1 - 1._JPRB)/(ZTEMP1 + 1._JPRB))
        ZTEMP4 = ABS((ZTEMP2 - 1._JPRB)/(ZTEMP2 + 1._JPRB))
        PRAERO = 1._JPRB * (1._JPRB/ZCKUSTR) * LOG(ZTEMP3/ZTEMP4)

    ELSEIF((ZCORR1 >= 0._JPRB).AND.(ZCORR1 <= 1._JPRB)) THEN

        PRAERO = (1._JPRB/ZCKUSTR) * (1._JPRB*LOG(ZCORR1/Z0MOL) + &
    &    5._JPRB*(ZCORR1-Z0MOL))

    ELSE ! ZCORR1 > 1.
        PRAERO = (1._JPRB/ZCKUSTR) * (5._JPRB*LOG(ZCORR1/Z0MOL) + &
    &    1._JPRB*(ZCORR1-Z0MOL))

    ENDIF

    ! Make sure PRAERO is > 0 < 1e4)
    PRAERO   = MAX(0._JPRB,MIN(PRAERO,1.E+4_JPRB))

ENDIF

IF (LHOOK) CALL DR_HOOK('DDR_AERO_RES_GC',1,ZHOOK_HANDLE)

END SUBROUTINE DDR_AERO_RES_GC
