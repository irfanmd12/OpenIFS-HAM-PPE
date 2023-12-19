MODULE YEMLBC_INIT

! Purpose :
! -------
!    Forcing a LAM model by another model: part 0A
!    - forcing by lateral boundary conditions
!    - pressure tendency coupling
!    - spectral nudging

! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------

! Author :
! ------
!    K. YESSAD (CNRM/GMAP) after YOMCT0, YEMCT0, YEMSPCPL, SUCT0, SUECT0.

! Modifications :
! -------------
! Original : December 2010
! H. Dhouioui (Sep 2017) renamed from yemgeolbc.F90 
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK

USE YOMLUN   , ONLY : NULNAM   ,NULOUT
USE YOMCT0   , ONLY : NCONF    ,LELAM


IMPLICIT NONE
SAVE

!=============================================================================

!      1.    TYPE DEFINITION
!            ---------------

! none for the time being

!=============================================================================

!      2.    DECLARATIONS
!            ------------


!=============================================================================


!      3.    SET-UP


!=============================================================================

END MODULE YEMLBC_INIT
