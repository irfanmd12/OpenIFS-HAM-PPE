MODULE PPE_vars

! ╒════════════════════════════════════════════════════════════════════════════╕
! │ MODULE PPE_vars                                    (updated 07-APRIL-2025) │
! │                                                                            │
! │  Contains all the variables for needed to make PPE simulations in OIFS.    │
! │  The variables need to be in the namelist to use!!                         │
! │  Thus, if adding new variables, need to modify namelist occurences         │
! │                                                                            │
! │ Author : Eemeli Holopainen (FORTH)   holopainen@iceht.forth.gr             │
! │ -------                                                                    │
! │                                                                            │
! │ Modifications :                                                            │
! │ Carl Svenhag (AU) for MM-PPE MIP project                                                              │
! │                                                                            │
! ╘════════════════════════════════════════════════════════════════════════════╛

  USE PARKIND1, ONLY : JPIM  , JPRB
  
  IMPLICIT NONE

  !casve:Aerosol MM-PPE weights
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_ant_so2
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_ant_bc
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_ant_oc
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_bb_so2
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_bb_bc
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_bb_oc
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_dms
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_ssa
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_ssc
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_du
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_cmr_ff
  REAL(KIND=JPRB),	PUBLIC	::	scale_emi_cmr_bb
  REAL(KIND=JPRB),	PUBLIC	::	bc_rad_ni
  REAL(KIND=JPRB),	PUBLIC	::	oc_rad_ni
  REAL(KIND=JPRB),	PUBLIC	::	du_rad_ni
  REAL(KIND=JPRB),	PUBLIC	::	scale_wetdep_ic
  REAL(KIND=JPRB),	PUBLIC	::	scale_drydep_acc
  REAL(KIND=JPRB),	PUBLIC	::	scale_kappa_so4
  REAL(KIND=JPRB),	PUBLIC	::	scale_so4_coating
  REAL(KIND=JPRB),	PUBLIC	::	scale_ss_expo
  REAL(KIND=JPRB),	PUBLIC	::	scale_nuc_ft
  REAL(KIND=JPRB),	PUBLIC	::	scale_so2_reactions
  REAL(KIND=JPRB),	PUBLIC	::	scale_dms_reactions
  REAL(KIND=JPRB),	PUBLIC	::	scale_vertical_velocity


  !mirfan: include cloud variables
  !==================================================
  ! Microphysics
  !==================================================
  REAL(KIND=JPRB), PUBLIC :: ppe_scale_NACT                     ! Scale factor for activated aerosols
  REAL(KIND=JPRB), PUBLIC :: ppe_RCL_INHOMOGAUT                 ! Stratiform autoconversion (ZEAUT)
  REAL(KIND=JPRB), PUBLIC :: ppe_CCRAUT_LWP_EXPO            ! LWP exponent in Khairoutdinov & Kogan autoconversion scheme
  REAL(KIND=JPRB), PUBLIC :: ppe_CCRAUT_CDNC_EXPO           ! CDNC exponent in Khairoutdinov & Kogan autoconversion scheme
  REAL(KIND=JPRB), PUBLIC :: ppe_RSNOWLIN1                      ! Snow aggregation threshold (kg kg-1)
  REAL(KIND=JPRB), PUBLIC :: ppe_RVICE                          ! Ice particle fall-speed scaling factor
  REAL(KIND=JPRB), PUBLIC :: ppe_RCLOUD_FRAC_STD                ! Cloud heterogeneity factor
  !==================================================
  ! Relative humidity thresholds
  !==================================================
  REAL(KIND=JPRB), PUBLIC :: ppe_RHCRIT_SFC                     ! Critical relative humidity at the surface
  REAL(KIND=JPRB), PUBLIC :: ppe_RHCRIT_ALOFT                   ! Critical relative humidity aloft
  !==================================================
  ! Convection
  !==================================================
  ! NOTE:
  ! ENTRORG is the base entrainment coefficient defined internally as:
  !   ENTRORG = 1.75E-3 * RPLRG
  ! and applies to all positively buoyant convection.
  ! It is NOT perturbed in the PPE.
  !==================================================
  REAL(KIND=JPRB), PUBLIC :: ppe_ENT_DEEP                      ! Deep convection entrainment scaling (dimensionless)
  REAL(KIND=JPRB), PUBLIC :: ppe_ENT_MID                       ! Mid-level entrainment scaling (dimensionless)
  REAL(KIND=JPRB), PUBLIC :: ppe_ENT_SHALLOW                   ! Shallow-level entrainment scaling (dimensionless)
  REAL(KIND=JPRB), PUBLIC :: ppe_RPRCON                        ! Conversion rate from cloud water to rain in convective clouds
  !==================================================
  ! Turbulence
  !==================================================
  REAL(KIND=JPRB), PUBLIC :: ppe_PRANDTL                        !Prandtl Number
  
END MODULE PPE_vars
