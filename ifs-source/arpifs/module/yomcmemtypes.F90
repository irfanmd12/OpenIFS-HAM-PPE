! Copyright 2006-2019 ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
!
! In applying this licence, ECMWF does not waive the privileges and immunities granted to it by
! virtue of its status as an intergovernmental organisation nor does it submit to any jurisdiction.
!=====================================================================================================

! Purpose :
! -------
!   Type of CMEM used in the IFS
!-----------------------------------------------------------------------------------------------------

MODULE YOMCMEMTYPES

USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMCMEMPAR, ONLY: JPCHARLEN,           &
&                     JPNAMEIDLEN,         &
&                     NLAY_SOIL_LS_DEFAULT

IMPLICIT NONE
SAVE


TYPE CMEM_CONF_TYPE
  !----------------------------------------------
  ! Model Configurations (with default setting) : 
  ! ---------------------------------------------
  !   CIDIEL        Dielectric mixing model 
  !                   'Wang'         Wang and Schmugge, 1980
  !                   'Dobson'       Dobson et al., 1985
  !                   'Mironov'      Mironov et al., 2004
  !
  !   CITEFF        Effective temperature parametrization  
  !                   'Tsoil'        teff = tsoil1
  !                   'Choudhury'    Choudhury et al., 1982
  !                   'Wigneron'     Wigneron et al., 2001
  !                   'Holmes'       Holmes et al., 2006
  !
  !   CISMR         Model for Smooth Surface Emissivity
  !                   'Fresnel'      (Njoku and Kong, 1977)
  !                   'Wilheit'      Wilheit, 1978
  !
  !   CIRGHR        Surface roughness model
  !                   'No'           Use Smooth Surface Emissivity
  !                   'Choudhury'    Choudhury, 1979
  !                   'Wsimple'      Wigneron et al., 2001
  !                   'Wegmueller'   Wegmueller and Maetzler, 1999
  !                   'Wtexture'     Wigneron et al, fn of texture 
  !                   'Wigneron'     Wigneron with moisture dependance, test phase
  !                   'Wa_Wang'      Wang et al., 2015 
  !                   'Ww_WangWig'   Wang with with moisture dependance, test phase
  !
  !   CIVEG         Vegetation opacity model
  !                   'No'           no vegetation
  !                   'Kirdyashev'   Kirdyashev et al., 1979
  !                   'Wegmueller'   Wegmueller et al., 1995
  !                   'Wigneron'     Wigneron et al., 2007
  !                   'Jackson'      Jackson and Schmugge, 1991
  !
  !   CIATM         Atmospheric radiative transfer model
  !                   'No'           no atmosphere and no cosmic background radiation
  !                   'Pellarin'     Pellarin and Calvet
  !                   'Ulaby'        Ulaby, 1986
  !
  !   CITVEG        Temperature of vegetation
  !                   'Tsurf'        tveg=tsurf   (lmeb)
  !                   'Tair'         tveg=tair    (lsmem)
  !
  !   CIDVEG        Vegetation cover input data
  !                   'Ecoclimap'    ecoclimap
  !                   'Tessel'       Tessel  (ECMWF mars)
  !                   'HTessel'      HTessel (ECMWF mars)
  !
  !   CITDIEL       Temperature for dielectric model
  !                   'Teff'         tdiel=teff   (lmeb)
  !                   'Tsurf'        tdiel=tsurf  (lsmem and for iteff=3) 
  !
  !   CIDESERT      Desert model
  !                   'No'           no desert parameterization
  !                   'Gw_Grody'     Grody and Weng, 2008
  !
  !   CISNOW        Snow emission model
  !                   'Hs_HUTsingle' Pulliainen et al.,  1999 
  !                   'Hm_HUTmulti'  Lemmetyinen et al., 2010 
  !
  !   CISNOWSET     Snow layers setting
  !                   'Co_Const'     Constant
  !                   'Ms_Msnow_a'   Array
  !
  !   CISNOWTEMP    Temperature of snow
  !                   'Ts_Tsoil'     tsnow=tsoil(1) 
  !
  !   CISNOWNV      Volume fraction of liquid water 
  !                   'Co_Const'     Constant (MV_CONST)
  !                   'Ht_HTessel'   Calculated as HTessel
  !
  !   CIOTEFF       Output of effective temperature
  !                   'Ef_Teff'      teff
  !                   'Sk_Tskin'     tskin
  !
  !   CNAMEIDTYPE   Type of CNAMEID 
  !                   'CI-0'         No character 
  !                   'CI-8'         8 config characters
  !                   'CI-ALL'       all config characters
  !
  !   CNAMEID       Summarize of options
  !--------------------------------------------------------------------------------------------------------------------
  !   Z_LSM         Soil layers depths (m)
  !   FGHZ          Microwave frequency (GHz)
  !   THETA         Incidence angle (degres)
  !   NLAY_SOIL_MW  Number of soil layer in the MW emission model
  !   NLAY_SOIL_LS  Number of soil layer in the land surface model
  !   NLAY_SNOW     Number of snow layer in the snow emission model 
  !   JPHISTLEV     Defines levels of outputs
  !                   1:  Level1 (TB, Teff)
  !                   2:  Level2 (Level1 +  VWC, frbare)
  !                   3:  Level3 (Level2 + salwat, Bpa, WP, falpha, fh, ffraci)
  !
  !   CK_LEVEL      Check level of model configulations
  !                   0:  No check
  !                   1:  Warning
  !                   2:  Warning & Reset option
  !                   3:  Abort
  !
  !   CFINOUT       Input/output file format
  !                   'netcdf'   netCDF
  !                   'gribabi'  GRIB
  !                   'ascii'    ASCII
  !                   'IFS'      IFS
  !--------------------------------------------------------------------------------------------------------------------
  !   LOFFCMEM                 Offline mode
  !   LGPRINT                  Print debug info 
  !   LOMASK_OCEAN             For ocean masking  
  !   LOMASK_AUTO              For masking in case of wrong input data
  !   LOFIELDEXP               For field experiment application (1pixel)  
  !   LVEG_FREEZE              Account for frozen vegetation 
  !   LMOD_FREEZE_HRMODEL      Change roughness parameter for frozen soil
  !   LZ_GEOPOTENTIAL          Use geopotential for calclating height
  !   LWATERTILE_TLAKE         Use lake temperature for water tile
  !   LHUT_M_MOD_KAB           Prevent cancellation of significant digits in multi-layer HUT 
  !   LHUT_S_MOD_KAB           Prevent cancellation of significant digits in single-layer HUT 
  !   LHUT_S_MOD_XML           Calclate XML as multi-layer HUT in single-layer HUT
  !   LHUT_DIAM_CONST          Set constant grain size
  !   LHUT_SWE                 Use snow water equivalent for H in HUT model 
  !   LKEEP_SOIL_WC_MOD_LOCAL  Adjust volumetric soil water content of layer only in suroutine DIEL_WAT
  !   LKEEP_V2                 Calclate as CMEM ver.2 in some subroutines (e.g. Rough Surface Emissivity subroutines)
  !   LMOD_TBTOV_TB_AD         Modify the effect of downward atmospheric radiation for the caluclating TB 
  !--------------------------------------------------------------------------------------------------------------------
  REAL(KIND=JPRB), POINTER   :: Z_LSM(:)                => null()
  CHARACTER(LEN=JPCHARLEN)   :: CIDIEL                  = 'Wang'
  CHARACTER(LEN=JPCHARLEN)   :: CITEFF                  = 'Wigneron'
  CHARACTER(LEN=JPCHARLEN)   :: CISMR                   = 'Fresnel'
  CHARACTER(LEN=JPCHARLEN)   :: CIRGHR                  = 'Wsimple'
  CHARACTER(LEN=JPCHARLEN)   :: CIVEG                   = 'Wigneron'
  CHARACTER(LEN=JPCHARLEN)   :: CIATM                   = 'Pellarin'
  CHARACTER(LEN=JPCHARLEN)   :: CITVEG                  = 'Tsurf'
  CHARACTER(LEN=JPCHARLEN)   :: CIDVEG                  = 'HTessel'
  CHARACTER(LEN=JPCHARLEN)   :: CITDIEL                 = 'Teff'
  CHARACTER(LEN=JPCHARLEN)   :: CIDESERT                = 'No'
  CHARACTER(LEN=JPCHARLEN)   :: CISNOW                  = 'Hs_HUTsingle'
  CHARACTER(LEN=JPCHARLEN)   :: CISNOWSET               = 'Co_Const'
  CHARACTER(LEN=JPCHARLEN)   :: CISNOWTEMP              = 'Ts_Tsoil'
  CHARACTER(LEN=JPCHARLEN)   :: CISNOWMV                = 'Co_Const'
  CHARACTER(LEN=JPCHARLEN)   :: CIOTEFF                 = 'Ef_Teff'
  CHARACTER(LEN=JPCHARLEN)   :: CNAMEIDTYPE             = 'CI-8'
  CHARACTER(LEN=JPNAMEIDLEN) :: CNAMEID                 = ''
  REAL(KIND=JPRB)            :: FGHZ                    = 1.4_JPRB
  REAL(KIND=JPRB)            :: THETA                   = 50._JPRB
  INTEGER(KIND=JPIM)         :: NLAY_SOIL_MW            = 1_JPIM 
  INTEGER(KIND=JPIM)         :: NLAY_SOIL_LS            = NLAY_SOIL_LS_DEFAULT
  INTEGER(KIND=JPIM)         :: NLAY_SNOW               = 1_JPIM
  INTEGER(KIND=JPIM)         :: JPHISTLEV               = 1_JPIM
  INTEGER(KIND=JPIM)         :: CK_LEVEL                = 3_JPIM
  CHARACTER(LEN=JPCHARLEN)   :: CFINOUT                 = 'gribapi'
  LOGICAL                    :: LOFFCMEM                = .True.
  LOGICAL                    :: LGPRINT                 = .False. 
  LOGICAL                    :: LOMASK_OCEAN            = .False.
  LOGICAL                    :: LOMASK_AUTO             = .True.
  LOGICAL                    :: LOFIELDEXP              = .False.
  LOGICAL                    :: LVEG_FREEZE             = .False.
  LOGICAL                    :: LMOD_FREEZE_HRMODEL     = .True.   ! default False, off21-IFS-bit True
  LOGICAL                    :: LZ_GEOPOTENTIAL         = .True.   ! default True,  off21-IFS-bit False
  LOGICAL                    :: LTHETA_CONST            = .True.
  LOGICAL                    :: LWATERTILE_TLAKE        = .False.
  LOGICAL                    :: LHUT_M_MOD_KAB          = .True.
  LOGICAL                    :: LHUT_S_MOD_KAB          = .False.  ! default True,  off21-IFS-bit False
  LOGICAL                    :: LHUT_S_MOD_XML          = .False.
  LOGICAL                    :: LHUT_DIAM_CONST         = .True.   ! default False, off21-IFS-bit True
  LOGICAL                    :: LHUT_SWE                = .True.   ! default False, off21-IFS-bit True
  LOGICAL                    :: LKEEP_SOIL_WC_MOD_LOCAL = .True.   ! default False, off21-IFS-bit True
  LOGICAL                    :: LKEEP_V2                = .True.   ! default False, off21-IFS-bit True
  LOGICAL                    :: LMOD_TBTOV_TB_AD        = .False.  ! default True,  off21-IFS-bit False
END TYPE CMEM_CONF_TYPE


TYPE CMEM_SNOW_HUT_M_TYPE
  !---------------------------------------------------------
  ! HUT-multilayer model parameters (with default setting) :
  ! --------------------------------------------------------
  !   K_E: extinction coefficient model
  !           0:  Hallikainen et al.
  !           1:  Roy et al.
  !
  !   GZ:  grain size model  
  !           0:  use grainsize value given in dmax
  !           1:  use effective grainsize correction doeff=1.5*(1-EXP(-1.5*dmax)) (Kontu et al. 2010)
  !----------------------------------------------------------------------------------------------------
  INTEGER(KIND=JPIM) :: K_E = 0
  INTEGER(KIND=JPIM) :: GZ  = 0
END TYPE CMEM_SNOW_HUT_M_TYPE


TYPE CMEM_SNOW_TYPE
  ! ----------------------------------------
  ! Snow variables (with default setting) :
  ! ----------------------------------------
  REAL   (KIND=JPRB)          :: MV_CONST       = 0.1_JPRB     ! constant volume fraction of liquid water (0-1)
  REAL   (KIND=JPRB)          :: DMAX_CONST     = 5._JPRB      ! constant grain size (mm) (used for CMEM ver.2 (PPDIAM))
  REAL   (KIND=JPRB)          :: SAL_SNOW_CONST = 0._JPRB      ! constant snow salinity (ppm)
  REAL   (KIND=JPRB)          :: ZGRAINA        = 1.6e-4_JPRB  ! snow grain size function parameter a
  REAL   (KIND=JPRB)          :: ZGRAINB        = 1.1e-13_JPRB ! snow grain size function parameter b 
  REAL   (KIND=JPRB), POINTER :: tsnow(:)       => null()      ! snowlayer N temperature (K)
  REAL   (KIND=JPRB), POINTER :: mv(:)          => null()      ! layer N volume fraction of liquid water (0-1)
  REAL   (KIND=JPRB), POINTER :: dmax(:)        => null()      ! snow grain size (effective diameter) in layer N (mm)
  REAL   (KIND=JPRB), POINTER :: pdsw(:)        => null()      ! snow layer N density including contributions of dry and wet snow
  REAL   (KIND=JPRB), POINTER :: h(:)           => null()      ! layer thickness
  REAL   (KIND=JPRB), POINTER :: ss(:)          => null()      ! layer (effective) salinity (ppm)
  REAL   (KIND=JPRB)          :: SNOW_TEMP                     ! snow temperature (K)
  TYPE(CMEM_SNOW_HUT_M_TYPE)  :: HUT_M                         ! HUT-multilayer model parameters
END TYPE CMEM_SNOW_TYPE


TYPE CMEM_SOILS_TYPE
  ! ----------------------------------------
  ! Soil variables (with default setting) :
  ! ----------------------------------------
  REAL(KIND=JPRB)             :: rho_s          = 2.66_JPRB      ! soil specific density (g/cm3), ATBD 2.664 
  REAL(KIND=JPRB)             :: sal_soil       = 0._JPRB        ! soil water salinity (psu = ppt(weight) ) , ATBD 0, (~0.65) 
  REAL(KIND=JPRB)             :: w0             = 0.41_JPRB      ! teff wign parameter (f(texture))
                                                                 !   avignon (0.3) smosrex (0.33) ATBD (0.3)
  REAL(KIND=JPRB)             :: bw             = 0.35_JPRB      ! teff wign parameter (f(texture)) 
                                                                 !   avignon (0.3) smosrex (0.63) ATBD (0.3)
  REAL(KIND=JPRB)             :: eps0           = 0.08_JPRB      ! teff holm parameter (f(texture)) smosrex (0.08)
  REAL(KIND=JPRB)             :: bh             = 0.87_JPRB      ! teff holm parameter (f(texture)) smosrex (0.87)
  REAL(KIND=JPRB)             :: eps_winf       = 4.9_JPRB       ! dielectric constant at infinite frequency (Stogryn 1971)
                                                                 !   also called: high frequency dielectric constant
                                                                 !   (4.9 Lane and Saxton)
  REAL(KIND=JPRB)             :: eps_0          = 8.854e-12_JPRB ! permittivity of free space (Klein and Swift 1977) [Farads/meter]
  COMPLEX(KIND=JPRB)          :: ea             = (1.0, 0.0)     ! dielectric constant of air 
  COMPLEX(KIND=JPRB)          :: er             = (5.5, 0.2)     ! dielectric constant of rock
  COMPLEX(KIND=JPRB)          :: ef             = (5.0, 0.5)     ! dielectric constant of frozen soil
                                                                 !   (Hallikainen et al. 1984,1985)
  REAL(KIND=JPRB)             :: th_desert_wc   = 0.02_JPRB      ! threshold value of water content
                                                                 !   for desert model (Grody and Weng, 2008)
  REAL(KIND=JPRB)             :: th_desert_sand = 0._JPRB        ! threshold value of sand fraction
                                                                 !   for desert model (Grody and Weng, 2008)
  REAL(KIND=JPRB),    POINTER :: tsoil(:)       => null()        ! temperature of each soil layer (K)
  REAL(KIND=JPRB),    POINTER :: zsoil(:)       => null()        ! thickness of the soil layers (cm) 
  REAL(KIND=JPRB),    POINTER :: z_lsm(:)       => null()        ! depth of the land surface model layers (m) 
  REAL(KIND=JPRB),    POINTER :: wcsoil(:)      => null()        ! volumetric soil water content of profile (cm3/cm3)
  REAL(KIND=JPRB),    POINTER :: sal_sea(:)     => null()        ! sea water salinity (psu = ppt(weight) ),
                                                                 !   lmeb 32.5, range 6-60psu
  COMPLEX(KIND=JPRB), POINTER :: eps_soil(:)    => null()        ! dielectric constant for each soil layer
  REAL(KIND=JPRB)             :: tb_soil(2)                      ! soil brightness temperature (K), 
                                                                 !   Index 1 = hor. pol., 2 = ver. pol.
  REAL(KIND=JPRB)             :: t_eff(3)                        ! effective soil temperature (K), 
                                                                 !   Index 1 for C param, 2 or 3 for H & V teff
  REAL(KIND=JPRB)             :: surf_emis(2)                    ! surface emissivity  (-), 
                                                                 !   Index 1 = hor. pol., 2 = ver. pol.
  REAL(KIND=JPRB)             :: r_r(2)                          ! reflectivity of smooth soil surface (-), 
                                                                 !   index 1 = h-pol., 2 = v-pol.
  REAL(KIND=JPRB)             :: r_s(2)                          ! reflectivity of rough soil surface (-),  
                                                                 !   index 1 = h-pol., 2 = v-pol.
  REAL(KIND=JPRB)             :: tsoildeep                       ! temperature of deep soil layer (10-35cm?) (K)
  REAL(KIND=JPRB)             :: tc                              ! soil temperature in Celsius (C)
  REAL(KIND=JPRB)             :: wc1                             ! volumetric soil water content of surface (cm3/cm3)
  REAL(KIND=JPRB)             :: wc                              ! volumetric soil water content of layer (cm3/cm3)
  REAL(KIND=JPRB)             :: p                               ! porosity of dry soil (cm3/cm3)
  REAL(KIND=JPRB)             :: rho_b                           ! soil bulk density (g/cm3) ~1.3,  f(soiltexture)
  REAL(KIND=JPRB)             :: sand                            ! sand fraction (% of dry weight of soil)
  REAL(KIND=JPRB)             :: clay                            ! clay fraction (% of dry weight of soil)
  REAL(KIND=JPRB)             :: wp                              ! wilting point (cm3/cm3)
  REAL(KIND=JPRB)             :: alpha                           ! fitting parameter (Wang and Schmugge, 1980)
  REAL(KIND=JPRB)             :: sal_wat                         ! water salinity (psu = ppt(weight) )
  REAL(KIND=JPRB)             :: Nrv                             ! exponent in surface roughness expression (v-pol)
  REAL(KIND=JPRB)             :: Nrh                             ! exponent in surface roughness expression (h-pol)
  REAL(KIND=JPRB)             :: hrmodel                         ! roughness parameter h
  COMPLEX(KIND=JPRB)          :: eps                             ! dielectric constant of the soil layer
  INTEGER(KIND=JPIM)          :: JLAYER                          ! index 
END TYPE CMEM_SOILS_TYPE


TYPE CMEM_VEGET_TYPE
  ! ---------------------------------------------
  ! Vegetation variables (with default setting) :
  ! ---------------------------------------------
  REAL   (KIND=JPRB) :: sal_vw    = 6.0_JPRB       ! salinity of vegetation water (psu = ppt (weight))
  REAL   (KIND=JPRB) :: a_geoL(2) = (/0.33,0.33/)  ! low  vegetation structure coefficient  (index 1.h-pol, 2.v-pol)
  REAL   (KIND=JPRB) :: a_geoH(2) = (/0.66,0.66/)  ! high vegetation structure coefficient  (index 1.h-pol, 2.v-pol)
  REAL   (KIND=JPRB) :: w_eff(2)                   ! single scattering albedo of vegetation (index 1.h-pol, 2.v-pol)
                                                   !   ATBD (0,0) ,  C-band (0.06)
  REAL   (KIND=JPRB) :: w_effL(2)                  ! single scattering albedo of low  vegetation (index 1.h-pol, 2.v-pol)
  REAL   (KIND=JPRB) :: w_effH(2)                  ! single scattering albedo of high vegetation (index 1.h-pol, 2.v-pol)
  REAL   (KIND=JPRB) :: a_geo(2)                   ! vegetation structure coefficient (index 1.h-pol, 2.v-pol)
  REAL   (KIND=JPRB) :: tau_veg(2)                 ! effective vegetation opacity (index 1.h-pol, 2.v-pol)
  REAL   (KIND=JPRB) :: tb_veg(2)                  ! microwave emission from vegetation (K) (index 1.h-pol, 2.v-pol)
  REAL   (KIND=JPRB) :: t_veg                      ! vegetation temperature (K)
  REAL   (KIND=JPRB) :: wc_veg                     ! vegetation water content (kg/m2)
  REAL   (KIND=JPRB) :: bj                         ! b-parameter Jackson (tauN=bj*wc_veg)
  REAL   (KIND=JPRB) :: tauN                       ! tauN=bj*wc_veg
  REAL   (KIND=JPRB) :: ttv                        ! empirical parameter to account for incidence angle in tau at v-pol.
  REAL   (KIND=JPRB) :: tth                        ! empirical parameter to account for incidence angle in tau at h-pol.
  COMPLEX(KIND=JPRB) :: eps_vw                     ! dielectric constant of vegetation water
END TYPE CMEM_VEGET_TYPE


TYPE CMEM_ATMOS_TYPE
  ! ---------------------------------------------
  ! Atmosphere variables (with default setting) :
  ! ---------------------------------------------
  REAL(KIND=JPRB)          :: t_sky = 2.7_JPRB  ! cosmic background radiation (K)
  REAL(KIND=JPRB), POINTER :: fZ(:) => null()   ! field value of Z (km)
  REAL(KIND=JPRB)          :: tb_toa(2)         ! top-of-atmosphere brightness temperature (K)
  REAL(KIND=JPRB)          :: tb_tov(2)         ! top-of-vegetation(snow) brightness temperatures (K)
  REAL(KIND=JPRB)          :: tb_tov_no_ad(2)   ! top-of-vegetation(snow) brightness temperatures (without the effect of tb_ad) (K)
  REAL(KIND=JPRB)          :: tb_au             ! upward atmospheric radiation (K)
  REAL(KIND=JPRB)          :: tb_ad             ! downward atmospheric radiation (K)
  REAL(KIND=JPRB)          :: tau_atm           ! optical thickness of atmosphere (zenith opacity / costheta)
  REAL(KIND=JPRB)          :: tair              ! 2m air temperature (K) 
  REAL(KIND=JPRB)          :: Z                 ! average altitude above sea level for the pixel (km)
END TYPE CMEM_ATMOS_TYPE


TYPE CMEM_PARAM_TYPE
  ! ---------------------------------------------
  ! Parameter variables (with default setting) :
  ! ---------------------------------------------
  REAL   (KIND=JPRB) :: PPG         = 9.81_JPRB     ! gravity constant (m/s2)
  REAL   (KIND=JPRB) :: C           = 2.998E8_JPRB  ! light speed (m/s)
  REAL   (KIND=JPRB) :: tfreeze     = 273.15_JPRB   ! freezing point of water (K)
  REAL   (KIND=JPRB) :: rhowat      = 1000._JPRB    ! water density (kg/m3)
  REAL   (KIND=JPRB) :: ip_rgh_surf = 2.2_JPRB      ! soil surface roughness (cm)
                                                    !  (Attention: surface roughness in Choudhury (~0.35)
                                                    !   is not the same as in Wegmueller (~0-5cm))
  CHARACTER(LEN=3)   :: CFREQ                       ! CHARACTER: Frequency of observation (GHz) 
  CHARACTER(LEN=2)   :: CANGLE                      ! CHARACTER: Angle of observation (degrees)
  REAL   (KIND=JPRB) :: pi                          ! Pi  
  REAL   (KIND=JPRB) :: FGHZ                        ! microwave frequency (GHz)
  REAL   (KIND=JPRB) :: THETA                       ! incidence angle (degrees)
  REAL   (KIND=JPRB) :: F                           ! microwave frequency (Hz)
  REAL   (KIND=JPRB) :: OMEGA                       ! radian frequency (omega = 2. * pi * f), with f in Herz 
  REAL   (KIND=JPRB) :: LAM                         ! wavelength (m)
  REAL   (KIND=JPRB) :: K                           ! wavenumber (1/m)
  REAL   (KIND=JPRB) :: LAMCM                       ! wavelength (cm)
  REAL   (KIND=JPRB) :: KCM                         ! wavenumber (1/cm)
  REAL   (KIND=JPRB) :: COSTHETA                    ! cosine of incidence angle theta
  REAL   (KIND=JPRB) :: SINTHETA                    ! sine of incidence angle theta
  REAL   (KIND=JPRB) :: IP_Q                        ! cross polarization parameter
END TYPE CMEM_PARAM_TYPE


TYPE CMEM_FIELD_TYPE
  ! --------------------------------------------
  ! CMEM I/O datafields (with default setting) :
  ! --------------------------------------------
  !------------------
  ! for ascii
  !------------------
  INTEGER(KIND=JPIM)          :: NFCASCMAX       =  2000000  ! max size of ascii input 
  REAL   (KIND=JPRB), POINTER :: doy(:)          => null()   ! day of year (DOY)
  INTEGER(KIND=JPIM), POINTER :: NBPT(:)         => null()   ! pixel id
  INTEGER(KIND=JPIM), POINTER :: ndate(:)        => null()   ! number of date
  INTEGER(KIND=JPIM), POINTER :: ntime(:)        => null()   ! number of time
  !------------------
  ! for all 
  !------------------
  REAL   (KIND=JPRB), POINTER :: ftair(:)        => null()   ! air temperature at screen level (2m) (K)
  REAL   (KIND=JPRB), POINTER :: ftveg(:)        => null()   ! canopy temperature (K)
  REAL   (KIND=JPRB), POINTER :: ftskin(:)       => null()   ! skin temperature (K)
  REAL   (KIND=JPRB), POINTER :: ftlake(:)       => null()   ! mixed-layer lake temperature (K)
  REAL   (KIND=JPRB), POINTER :: ftl_lsm(:,:)    => null()   ! soil temperature on land surface model (lsm) layers (K)
  REAL   (KIND=JPRB), POINTER :: fwc_lsm(:,:)    => null()   ! water content of soil on the lsm layers [m3/m3]
  REAL   (KIND=JPRB), POINTER :: fsand(:)        => null()   ! sand fraction (%)  
  REAL   (KIND=JPRB), POINTER :: fclay(:)        => null()   ! clay fraction (%)
  REAL   (KIND=JPRB), POINTER :: frho_b(:)       => null()   ! bulk density (kg/m3)
  REAL   (KIND=JPRB), POINTER :: fp(:)           => null()   ! porosity (%)
  REAL   (KIND=JPRB), POINTER :: fWP(:)          => null()   ! wilting point (%) 
  REAL   (KIND=JPRB), POINTER :: falpha(:)       => null()   ! alpha for WANG dielectric mode
  REAL   (KIND=JPRB), POINTER :: ftau_atm(:)     => null()   ! optical thickness of atmosphere
  REAL   (KIND=JPRB), POINTER :: ftb_au(:)       => null()   ! upward atmospheric radiation (K)
  REAL   (KIND=JPRB), POINTER :: ftb_ad(:)       => null()   ! downward atmospheric radiation (K)
  REAL   (KIND=JPRB), POINTER :: fsnowd(:)       => null()   ! snow depth, water equivalent (m)
  REAL   (KIND=JPRB), POINTER :: frsnow(:)       => null()   ! snow density (kg/m3)
  INTEGER(KIND=JPIM), POINTER :: fTVL(:)         => null()   ! low  vegetation type (0-7)
  INTEGER(KIND=JPIM), POINTER :: fTVH(:)         => null()   ! high vegetation type (0-7)
  INTEGER(KIND=JPIM), POINTER :: fTVL20(:)       => null()   ! low  vegetation type (0-20)
  INTEGER(KIND=JPIM), POINTER :: fTVH20(:)       => null()   ! high vegetation type (0-20)
  INTEGER(KIND=JPIM), POINTER :: mask(:)         => null()   ! point on which TB is going to be computed (1), or masked (0)  
  REAL   (KIND=JPRB), POINTER :: ftfrac(:,:)     => null()   ! tile flactions
  REAL   (KIND=JPRB), POINTER :: fwater(:)       => null()   ! water fraction (0-1) 
  REAL   (KIND=JPRB), POINTER :: fs_laiL(:)      => null()   ! global LAI for Low vegetation
  REAL   (KIND=JPRB), POINTER :: fs_laiH(:)      => null()   ! global LAI for High vegetation (NOT USED)
  REAL   (KIND=JPRB), POINTER :: fNrh_L(:)       => null()   ! exponent in surface roughness expression (low  vegetation: h-pol)
  REAL   (KIND=JPRB), POINTER :: fNrh_H(:)       => null()   ! exponent in surface roughness expression (high vegetation: h-pol)
  REAL   (KIND=JPRB), POINTER :: fNrv_L(:)       => null()   ! exponent in surface roughness expression (low  vegetation: v-pol)
  REAL   (KIND=JPRB), POINTER :: fNrv_H(:)       => null()   ! exponent in surface roughness expression (high vegetation: v-pol)
  REAL   (KIND=JPRB), POINTER :: ftau_veg(:,:)   => null()   ! effective vegetation opacity
  REAL   (KIND=JPRB), POINTER :: ftth(:,:)       => null()   ! empirical parameter to account for incidence angle in tau at h-pol
  REAL   (KIND=JPRB), POINTER :: fttv(:,:)       => null()   ! empirical parameter to account for incidence angle in tau at v-pol
  REAL   (KIND=JPRB), POINTER :: fw_effL(:,:)    => null()   ! single scattering albedo of low  vegetation
  REAL   (KIND=JPRB), POINTER :: fw_effH(:,:)    => null()   ! single scattering albedo of high vegetation
  REAL   (KIND=JPRB), POINTER :: fhrmodel(:,:)   => null()   ! roughness parameter h
  REAL   (KIND=JPRB), POINTER :: fwc_veg(:,:)    => null()   ! vegetation water content for low (1) and high vegetation (2) (kg/m3)
  REAL   (KIND=JPRB), POINTER :: fh(:)           => null()   ! effective roughness height (cm)
  REAL   (KIND=JPRB), POINTER :: fb(:,:)         => null()   ! b parameter (Jackson)
  REAL   (KIND=JPRB), POINTER :: ftauN(:,:)      => null()   ! vegetation optical thickness at Nadir
  REAL   (KIND=JPRB), POINTER :: fsal_wat(:)     => null()   ! salinity of water (psu=ppt(weight))
  REAL   (KIND=JPRB), POINTER :: ftheta(:)       => null()   ! incidence angle (degrees)
  REAL   (KIND=JPRB), POINTER :: fcostheta(:)    => null()   ! cosine of incidence angle theta
  REAL   (KIND=JPRB), POINTER :: fsintheta(:)    => null()   ! sine of incidence angle theta
  REAL   (KIND=JPRB), POINTER :: fsnow_a(:,:,:)  => null()   ! snow layer values
  !-----------------
  ! output
  !-----------------
  REAL   (KIND=JPRB), POINTER :: ftb_soil(:,:)       => null()  ! surface brightness temperature (K)
  REAL   (KIND=JPRB), POINTER :: ftb_toa(:,:)        => null()  ! TOA brightness temperature (K)
  REAL   (KIND=JPRB), POINTER :: fsurf_emis(:,:)     => null()  ! global surface emissivity (-) 
  REAL   (KIND=JPRB), POINTER :: fsurf_emis_eff(:,:) => null()  ! effective emissivity (-)
  REAL   (KIND=JPRB), POINTER :: fout_teff(:,:)      => null()  ! output effective temperature (K)
  REAL   (KIND=JPRB), POINTER :: fteffC(:,:)         => null()  ! effective soil temperature (K), 
                                                                !   Index 1 for C param, 2 or 3 for H & V teff
  !-----------------
  ! params 
  !-----------------
  INTEGER(KIND=JPIM)          :: N          ! number of data cells in field
  INTEGER(KIND=JPIM)          :: JJ         ! current field cell of computation
  INTEGER(KIND=JPIM)          :: JCMEMTILE  ! current tile
  CHARACTER(LEN=80)           :: clname     ! filename 
END TYPE CMEM_FIELD_TYPE


TYPE CMEM_VAR_TYPE
  ! ----------------------
  !  structure variables :
  ! ----------------------
  TYPE(CMEM_SNOW_TYPE)  :: SNOW    ! snow variables
  TYPE(CMEM_SOILS_TYPE) :: SOILS   ! soil variables
  TYPE(CMEM_VEGET_TYPE) :: VEGET   ! vegetation variables
  TYPE(CMEM_ATMOS_TYPE) :: ATMOS   ! atmosphere variables
  TYPE(CMEM_FIELD_TYPE) :: FIELD   ! CMEM I/O datafields
  TYPE(CMEM_PARAM_TYPE) :: PARAM   ! parameter variables
END TYPE CMEM_VAR_TYPE


END MODULE YOMCMEMTYPES
