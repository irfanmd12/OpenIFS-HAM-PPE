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
! │ -------------                                                              │
! │                                                                            │
! ╘════════════════════════════════════════════════════════════════════════════╛

  USE PARKIND1, ONLY : JPIM  , JPRB
  
  IMPLICIT NONE

  !eehol: add PPE weights
  REAL(KIND=JPRB), PUBLIC :: scale_nuc_ft
  REAL(KIND=JPRB), PUBLIC :: scale_emi_cmr_ff
  REAL(KIND=JPRB), PUBLIC :: scale_emi_cmr_bb
  REAL(KIND=JPRB), PUBLIC :: scale_emi_cmr_bf
  REAL(KIND=JPRB), PUBLIC :: scale_emi_ff
  REAL(KIND=JPRB), PUBLIC :: scale_emi_bb
  REAL(KIND=JPRB), PUBLIC :: scale_emi_bf
  REAL(KIND=JPRB), PUBLIC :: scale_emi_dms
  REAL(KIND=JPRB), PUBLIC :: scale_emi_ssa
  REAL(KIND=JPRB), PUBLIC :: scale_emi_so2
  REAL(KIND=JPRB), PUBLIC :: scale_emi_du
  REAL(KIND=JPRB), PUBLIC :: scale_drydep_ait
  REAL(KIND=JPRB), PUBLIC :: scale_drydep_acc
  REAL(KIND=JPRB), PUBLIC :: scale_drydep_coa
  REAL(KIND=JPRB), PUBLIC :: scale_wetdep_ic
  REAL(KIND=JPRB), PUBLIC :: scale_wetdep_bc
  REAL(KIND=JPRB), PUBLIC :: bc_rad_ni
  REAL(KIND=JPRB), PUBLIC :: du_rad_ni
  REAL(KIND=JPRB), PUBLIC :: scale_so4_coating
  REAL(KIND=JPRB), PUBLIC :: scale_kappa_ss
  REAL(KIND=JPRB), PUBLIC :: scale_kappa_so4
  REAL(KIND=JPRB), PUBLIC :: pH_pert
  REAL(KIND=JPRB), PUBLIC :: scale_so2_reactions
  REAL(KIND=JPRB), PUBLIC :: scale_vertical_velocity
  
END MODULE PPE_vars
