MODULE YOMCLRADLID_OP

! Module characterizing parameters for radar/lidar instruments and ZmVar operator
! (operator for cloud radar reflectivity and lidar backscatter)

!   NOVLPZM    : cloud overlap configuration for ZmVar
!                (3 = max    2 = rand   1 = max/rand)
!   NSUBCOL    : number of subcolumns in the case of multi-column approach
!                for cloud/precipitation fraction treatment
!   NINDFRAD   : index of selected radar frequency
!   NINDFLID   : index of selected lidar frequency

!   CMODEVD    : viewing direction of instrument
!   CRTYPERAD  : receiver type specification for radar used by MS
!   CRTYPELID  : receiver type specification for lidar used by MS
!   CTYPE_INST : type of instrument ('RADAR' 'LIDAR' 'COMBI')
!   CTABDIRRAD : directory name for radar table
!   CTABDIRLID : directory name for lidar table

!   RTICEMT    : threshold for ice-only phase (cfr temp of Mietable)
!   RTWATMT    : threshold for water-only phase (cfr temp of Mietable)
!   RHOTR_RAD  : RHO transmitter for radar used by MS 
!                (1/e half width aperture (radians))
!   RHORC_RAD  : RHO receiver for radar used by MS
!   RHOTR_LID  : RHO transmitter for lidar used by MS
!   RHORC_LID  : RHO receiver for lidar used by MS
!   RMU1MS     : two-stream cosine-zenith angle for MS
!   RHO_RAIN   : particle density [g.cm-3] for rain
!   RHO_SNOW   : particle density [g.cm-3] for snow
!   RDELTAR    : rain parameter - delta
!   RSIGMAR    : rain parameter - sigma
!   RDELTAS    : snow parameter - delta [computed from Locatelli & Hobbs (1974)]
!   RSIGMAS    : snow parameter - sigma             - || -
!   RCONVPRFR  : convective precipitation fraction
!   RALPHA     : overlap parameter

!   TEMPWAT    : array of temperature threshold intervals in lookup tables 
!                (water phase)
!   TEMPICE    : array of temperature threshold intervals in lookup tables 
!                (ice phase)
!   TABLWC     : array of liq.water threshold for lwc intervals in lookup tables 
!   FGHZRAD    : array of radar frequencies
!   EXTRAD     : radar extinction from lookup table (array)
!   REFRAD     : radar reflectivity from lookup table (array)
!   SSARAD     : single scattering albedo from lookup table for radar (array)
!   ASMRAD     : asymmetry parameter from lookup table for radar (array)
!   RFACTRAD   : factor for radar 10^12 cm^4 = 10^4 m^4 (array)
!   FGHZLID    : array of lidar frequencies
!   EXTLID     : lidar extinction from lookup table (array)
!   BSCLID     : lidar backscatter from lookup table (array)
!   SSALID     : single scattering albedo from lookup table for lidar (array)
!   ASMLID     : asymmetry parameter from lookup table for lidar (array)
!   RADMEANLID : mean radius for lidar from lookup table (array)

!   H_BCRAD    : array of height bins for radar bias correction lookup table
!   T_BCRAD    : array of temperature bins for radar bias correction lookup table
!   W_BCRAD    : array of mean radar refl. bins for radar bias correction LUT
!   BIAS_BCRAD : array of offline bias correction values for radar reflectivity
!   SS_BCRAD   : array of sample sizes for each bin in BIAS_BCRAD
!   H_BCLID    : array of height bins for lidar bias correction lookup table
!   T_BCLID    : array of temperature bins for lidr bias correction lookup table
!   W_BCLID    : array of mean lidar backscatter. bins for lidar bias correction LUT  
!   BIAS_BCLID : array of offline bias correction values for lidar backscatter
!   SS_BCLID   : array of sample sizes for each bin in BIAS_BCLID

!   T_ICE_MODERR  : array of temperature bins for ice phase hydrometeors  
!   T_WAT_MODERR  : array of temperature bins for liquid phase hydrometeors  
!   W_MODERR      : array of water content for model error LUT 
!   REF_MODERRRAD : array of expected radar operator error (reflectivity)
!   EXT_MODERRRAD : array of expected radar operator error (extinction)
!   REF_MODERRLID : array of expected radar operator error (reflectivity)
!   EXT_MODERRLID : array of expected radar operator error (extinction)
!   H_REPERR      : array of height bins for representativity error LUT
!   LAT_REPERR    : array of latitude bins for representativity error LUT  
!   LON_REPERR    : array of longitude bins for representativity error LUT  
!   FAC_REPERRRAD : representativity error LUT for radar
!   FAC_REPERRLID : representativity error LUT for lidar

!   LFLUX2MASS : .TRUE. when conversion from flux to mass required
!   LPARLUT    : .TRUE. when using parametrization of look up table
!   LTRIP      : .TRUE. when double-column approach used for attenuation
!                       to account for cloud overlap
! -------------------------------------------------------------------------------

USE PARKIND1    ,ONLY : JPIM     ,JPRB
USE PARCLRADLID ,ONLY : JPMATMO  ,JPMTYPE  ,JPMTEMP  ,JPMLWC   ,JPFRRAD  ,&
     & JPFRLID, &
     & JPMHBCR, JPMTBCR, JPMWBCR, JPMHBCL, JPMTBCL, JPMWBCL,  JPMTMER, &
     & JPMWMER, JPMHT,   JPMLAT,  JPMLON

IMPLICIT NONE

SAVE

INTEGER (KIND=JPIM) :: NSUBCOL
INTEGER (KIND=JPIM) :: NINDFRAD
INTEGER (KIND=JPIM) :: NINDFLID
INTEGER (KIND=JPIM) :: NOVLPZM

CHARACTER(LEN=8)    :: CMODEVD
CHARACTER(LEN=8)    :: CRTYPERAD
CHARACTER(LEN=8)    :: CRTYPELID
CHARACTER(LEN=5)    :: CTYPE_INST
CHARACTER(LEN=35)   :: CTABDIRRAD
CHARACTER(LEN=35)   :: CTABFILRAD
CHARACTER(LEN=35)   :: CTABDIRLID
CHARACTER(LEN=35)   :: CTABFILLID

CHARACTER(LEN=35)   :: CBCFILRAD
CHARACTER(LEN=35)   :: CBCFILLID
CHARACTER(LEN=35)   :: CMODERRFILRAD
CHARACTER(LEN=35)   :: CMODERRFILLID
CHARACTER(LEN=35)   :: CREPERRFILRAD
CHARACTER(LEN=35)   :: CREPERRFILLID

REAL(KIND=JPRB) :: RTICEMT   
REAL(KIND=JPRB) :: RTWATMT   
REAL(KIND=JPRB) :: RHOTR_RAD  
REAL(KIND=JPRB) :: RHORC_RAD  
REAL(KIND=JPRB) :: RHOTR_LID  
REAL(KIND=JPRB) :: RHORC_LID  
REAL(KIND=JPRB) :: RMU1MS     
REAL(KIND=JPRB) :: RHO_RAIN
REAL(KIND=JPRB) :: RHO_SNOW
REAL(KIND=JPRB) :: RDELTAR    
REAL(KIND=JPRB) :: RSIGMAR    
REAL(KIND=JPRB) :: RDELTAS   
REAL(KIND=JPRB) :: RSIGMAS    
REAL(KIND=JPRB) :: RCONVPRFR
REAL(KIND=JPRB) :: RALPHA
REAL(KIND=JPRB) :: RFRAC_STD
REAL(KIND=JPRB) :: RDECORR
REAL(KIND=JPRB) :: RNOISER
REAL(KIND=JPRB) :: RNOISEL

REAL(KIND=JPRB), DIMENSION(JPMTEMP) :: TEMPWAT   
REAL(KIND=JPRB), DIMENSION(JPMTEMP) :: TEMPICE   
REAL(KIND=JPRB), DIMENSION(JPMLWC)  :: TABLWC    
REAL(KIND=JPRB), DIMENSION(JPFRRAD) :: FGHZRAD    
REAL(KIND=JPRB), DIMENSION(JPFRRAD,JPMATMO,JPMTYPE,JPMTEMP,JPMLWC) :: EXTRAD, REFRAD
REAL(KIND=JPRB), DIMENSION(JPFRRAD,JPMATMO,JPMTYPE,JPMTEMP,JPMLWC) :: SSARAD, ASMRAD
REAL(KIND=JPRB), DIMENSION(JPFRRAD) :: RFACTRAD
REAL(KIND=JPRB), DIMENSION(JPFRLID) :: FGHZLID
REAL(KIND=JPRB), DIMENSION(JPFRLID,JPMATMO,JPMTYPE,JPMTEMP,JPMLWC) :: EXTLID, BSCLID
REAL(KIND=JPRB), DIMENSION(JPFRLID,JPMATMO,JPMTYPE,JPMTEMP,JPMLWC) :: SSALID, ASMLID 
REAL(KIND=JPRB), DIMENSION(JPMATMO,JPMTYPE,JPMTEMP,JPMLWC) :: RADMEANLID

REAL(KIND=JPRB), DIMENSION(JPMHBCR) :: H_BCRAD   
REAL(KIND=JPRB), DIMENSION(JPMTBCR) :: T_BCRAD   
REAL(KIND=JPRB), DIMENSION(JPMWBCR)  :: W_BCRAD      
REAL(KIND=JPRB), DIMENSION(JPMHBCR,JPMTBCR,JPMWBCR,7) :: BIAS_BCRAD, SS_BCRAD
REAL(KIND=JPRB), DIMENSION(JPMHBCL) :: H_BCLID   
REAL(KIND=JPRB), DIMENSION(JPMTBCL) :: T_BCLID   
REAL(KIND=JPRB), DIMENSION(JPMWBCL)  :: W_BCLID      
REAL(KIND=JPRB), DIMENSION(JPMHBCL,JPMTBCL,JPMWBCL,7) :: BIAS_BCLID, SS_BCLID

REAL(KIND=JPRB), DIMENSION(JPMTMER) :: T_ICE_MODERRRAD, T_ICE_MODERRLID  
REAL(KIND=JPRB), DIMENSION(JPMTMER) :: T_WAT_MODERRRAD, T_WAT_MODERRLID  
REAL(KIND=JPRB), DIMENSION(JPMWMER)  :: W_MODERRRAD, W_MODERRLID
REAL(KIND=JPRB), DIMENSION(7,JPMTMER,JPMWMER) :: REF_MODERRRAD, EXT_MODERRRAD
REAL(KIND=JPRB), DIMENSION(7,JPMTMER,JPMWMER) :: REF_MODERRLID, EXT_MODERRLID

REAL(KIND=JPRB), DIMENSION(JPMHT) :: H_REPERRRAD, H_REPERRLID 
REAL(KIND=JPRB), DIMENSION(JPMLAT) :: LAT_REPERRRAD, LAT_REPERRLID 
REAL(KIND=JPRB), DIMENSION(JPMLON)  :: LON_REPERRRAD, LON_REPERRLID 
REAL(KIND=JPRB), DIMENSION(JPMHT,JPMLAT,JPMLON) :: FAC_REPERRRAD
REAL(KIND=JPRB), DIMENSION(JPMHT,JPMLAT,JPMLON) :: FAC_REPERRLID
 
LOGICAL :: LFLUX2MASS, LPARLUT, LTRIP

! -------------------------------------------------------------------------------

END MODULE YOMCLRADLID_OP
