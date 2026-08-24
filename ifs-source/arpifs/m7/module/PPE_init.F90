SUBROUTINE PPE_init(YDMODEL)

! ╭────────────────────────────────────────────────────────────────────────────╮                                                                      
! │                                                      (updated 7-APRIL-2025)│                                                                      
! │ Purpose :                                                                  │                                                                      
! │ -------                                                                    │                                                                      
! │    init PPEs for OpenIFS                                                   │                                                                      
! │                                                                            │                                                                      
! │                                                                            │                                                                      
! │ Author : Eemeli Holopainen (FORTH)   holopainen@iceht.forth.gr             │
! │ Carl Svenhag (AU) for MM-PPE MIP project 
!   carl.svenhag@envs.au.dk                                                                 |
! │                                                                            │                                                                      
! │                                                                            │                                                                      
! │ Interface :                                                                │                                                                      
! │ ---------                                                                  │                                                                      
! │   *PPE_init* is called from *CNT4*.                                        │
! │                                                                            │                                                                      
! ╰────────────────────────────────────────────────────────────────────────────╯ 
USE PARKIND1, ONLY : JPIM  , JPRB
!USE YOM_YGFL, ONLY : TYPE_GFLD   ! Gives type for YGFL
USE TYPE_MODEL,   ONLY: MODEL

USE PPE_vars, ONLY: scale_emi_ant_so2 ,	&
&	scale_emi_ant_bc	,	&
&	scale_emi_ant_oc	,	&
&	scale_emi_bb_so2	,	&
&	scale_emi_bb_bc		,	&
&	scale_emi_bb_oc		,	&
&	scale_emi_dms		,	&
&	scale_emi_ssa		,	&
&	scale_emi_ssc		,	&
&	scale_emi_du		,	&
&	scale_emi_cmr_ff	,	&
&	scale_emi_cmr_bb	,	&
&	bc_rad_ni		,	&
&	oc_rad_ni		,	&
&	du_rad_ni		,	&
&	scale_wetdep_ic		,	&
&	scale_drydep_acc	,	&
&	scale_kappa_so4		,	&
&	scale_so4_coating	,	&
&	scale_ss_expo		,	&
&	scale_nuc_ft		,	&
&	scale_so2_reactions	,	&
&	scale_dms_reactions	,	&
&	scale_vertical_velocity	,	&
&	ppe_RCL_INHOMOGAUT	,	&
&       ppe_CCRAUT_LWP_EXPO     ,       &
&       ppe_CCRAUT_CDNC_EXPO    ,       &
&	ppe_RSNOWLIN1		,	&
&	ppe_RVICE		,	&
&	ppe_RHCRIT_SFC		,	&
&	ppe_RHCRIT_ALOFT	,	&
&	ppe_ENT_DEEP		,	&
&	ppe_ENT_SHALLOW		,	&
&	ppe_RPRCON		,	&
&	ppe_RCLOUD_FRAC_STD	,	&
&	ppe_PRANDTL		,	&
&	ppe_scale_NACT

!USE TM5M7_DATA, ONLY: Kap_su,Kap_ss !casve: old ppe setup
!USE MO_HAM_M7CTL, ONLY: so4_coating_threshold
!USE M7_DATA, ONLY: cmr_ff,cmr_bb,cmr_bg  ! PPE scales applied in compo_emis.namelist
!USE TM5M7_EMIS_DATA, ONLY: rad_emi_ff_sol,rad_emi_ff_insol, &
!     rad_emi_ene_sol,rad_emi_ene_insol,rad_emi_ind_sol, &
!     rad_emi_ind_insol, rad_emi_tra_sol, rad_emi_tra_insol, &
!     rad_emi_shp_sol, rad_emi_shp_insol, rad_emi_air_sol, &
!     rad_emi_air_insol, rad_emi_bb_sol, rad_emi_bb_insol, &
!     rad_emi_bf_sol, rad_emi_bf_insol

IMPLICIT NONE
!TYPE(TYPE_GFLD), INTENT(IN)    :: YGFL
!TYPE(TRIP),      INTENT(IN)    :: YRRIP
TYPE(MODEL),     INTENT(IN)    :: YDMODEL
!----------------------------------------------------------------------                                                                               
!*       0.5   LOCAL VARIABLES                                                                                                                        
!              ---------------                                                                                                                                                                                                                                                       

!REAL(KIND=JPHOOK) :: ZHOOK_HANDLE                      ! return status 

!----------------------------------------------------------------------                                                                               
!*       1.0   EXECUTABLE CODE                                                                                                                        
!              ---------------                                                                                                                        
!ASSOCIATE(NACTAERO=>YGFL%NACTAERO, LAERCHEM=>YGFL%LAERCHEM)                                                                                          

!IF (LHOOK) CALL DR_HOOK('PPE_INIT',0,ZHOOK_HANDLE)

!-->eehol: init PPE weights according to namelist                                                                                                     
!<---casve:
scale_emi_ant_so2	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_ant_so2
scale_emi_ant_bc	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_ant_bc
scale_emi_ant_oc	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_ant_oc
scale_emi_bb_so2	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_bb_so2
scale_emi_bb_bc		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_bb_bc
scale_emi_bb_oc		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_bb_oc
scale_emi_dms		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_dms
scale_emi_ssa		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_ssa
scale_emi_ssc		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_ssc
scale_emi_du		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_du
scale_emi_cmr_ff	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_cmr_ff
scale_emi_cmr_bb	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_emi_cmr_bb
bc_rad_ni		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	bc_rad_ni
oc_rad_ni		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	oc_rad_ni
du_rad_ni		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	du_rad_ni
scale_wetdep_ic		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_wetdep_ic
scale_drydep_acc	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_drydep_acc
scale_kappa_so4		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_kappa_so4
scale_so4_coating	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_so4_coating
scale_ss_expo		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_ss_expo
scale_nuc_ft		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_nuc_ft
scale_so2_reactions	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_so2_reactions
scale_dms_reactions	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_dms_reactions
scale_vertical_velocity	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	scale_vertical_velocity
ppe_RCL_INHOMOGAUT	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_RCL_INHOMOGAUT
ppe_CCRAUT_LWP_EXPO     =       YDMODEL%YRML_PHY_RAD%YREAERATM% ppe_CCRAUT_LWP_EXPO
ppe_CCRAUT_CDNC_EXPO    =       YDMODEL%YRML_PHY_RAD%YREAERATM% ppe_CCRAUT_CDNC_EXPO
ppe_RSNOWLIN1		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_RSNOWLIN1
ppe_RVICE		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_RVICE
ppe_RHCRIT_SFC		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_RHCRIT_SFC
ppe_RHCRIT_ALOFT	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_RHCRIT_ALOFT
ppe_ENT_DEEP		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_ENT_DEEP
ppe_ENT_SHALLOW		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_ENT_SHALLOW
ppe_RPRCON		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_RPRCON
ppe_RCLOUD_FRAC_STD	=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_RCLOUD_FRAC_STD
ppe_PRANDTL		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_PRANDTL
ppe_scale_NACT		=	YDMODEL%YRML_PHY_RAD%YREAERATM%	ppe_scale_NACT




!WRITE(4356,*) 'Kap_su =', Kap_su
!WRITE(4356,*) 'scale_kappa_so4 =', scale_kappa_so4!
!WRITE(4356,*) 'Kap_ss =', Kap_ss
!WRITE(4356,*) 'scale_kappa_ss =', scale_kappa_ss

!eehol (ppe): tm5 weigh the initial values with scales (those that are parameters so updating original values)
!Kap_su=Kap_su*scale_kappa_so4                                                                                                  
!Kap_ss=Kap_ss*scale_kappa_ss                                                                                                   
!so4_coating_threshold = so4_coating_threshold*scale_so4_coating

END SUBROUTINE PPE_init
