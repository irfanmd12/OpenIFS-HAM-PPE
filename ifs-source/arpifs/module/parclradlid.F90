MODULE PARCLRADLID

! Module related to cloud radar/lidar observations and observation operators
! (Dimensions of arrays)

!   JPMATMO   : number of latitude bands for which lookup tables are defined
!   JPMTYPE   : number of hydrometeor categories in Mie-tables
!                1 = rain, 2 = snow, 3 = convective rain, 4 = convective snow, 
!                5 = cloud water, 6 = cloud ice
!   JPMTEMP   : number of temperature intervals in lookup tables
!   JPMLWC    : bunber of liquid water content intervals in lookup tables
!   JPFRRAD   : number of radar frequencies
!   JPFRLID   : number of lidar frequencies
!x   JPLEVRAD  : number of vertical levels for cloud radar observations
!x   JPLEVLID  : number of vertical levels for cloud lidar observations

!   JPMHBCR   : number of height bins in radar bias correction
!   JPMTBCR   : number of temperature bins in radar bias correction
!   JPMWBCR   : number of mean radar refl. bins in radar BC
!   JPMHBCL   : number of height bins in lidar bias correction
!   JPMTBCL   : number of temperature bins in lidar bias correction
!   JPMWBCL   : number of mean lidar backscatter bins in lidar BC
!   JPMTMER   : number of temperature bins in model error LUT
!   JPMWMER   : number of LWC bins in model error LUT
!   JPMHT     : number of height bins in rep. error LUT
!   JPMLAT    : number of lat bins in rep. error LUT
!   JPMLON    : number of lon bins in rep. error LUT

!   NLEVRAD   : number of vert.levels for cl.radar obs - set in clradlid_setup
!   NLEVLID   : number of vert.levels for cl.lidar obs - set in clradlid_setup

! -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

INTEGER (KIND=JPIM), PARAMETER :: JPMATMO = 3
INTEGER (KIND=JPIM), PARAMETER :: JPMTYPE = 6
INTEGER (KIND=JPIM), PARAMETER :: JPMTEMP = 70
INTEGER (KIND=JPIM), PARAMETER :: JPMLWC  = 406
INTEGER (KIND=JPIM), PARAMETER :: JPFRRAD = 3
INTEGER (KIND=JPIM), PARAMETER :: JPFRLID = 3
!INTEGER (KIND=JPIM), PARAMETER :: JPLEVRAD = 125 ! CloudSat
!INTEGER (KIND=JPIM), PARAMETER :: JPLEVLID = 337 ! Calipso
! Observations already processed to model levels
!INTEGER (KIND=JPIM), PARAMETER :: NLEVRAD = NFLEVG
!INTEGER (KIND=JPIM), PARAMETER :: NLEVLID = NFLEVG

INTEGER (KIND=JPIM), PARAMETER :: JPMHBCR = 21
INTEGER (KIND=JPIM), PARAMETER :: JPMTBCR = 42
INTEGER (KIND=JPIM), PARAMETER :: JPMWBCR = 29
INTEGER (KIND=JPIM), PARAMETER :: JPMHBCL = 21
INTEGER (KIND=JPIM), PARAMETER :: JPMTBCL = 42
INTEGER (KIND=JPIM), PARAMETER :: JPMWBCL = 2
INTEGER (KIND=JPIM), PARAMETER :: JPMTMER = 70
INTEGER (KIND=JPIM), PARAMETER :: JPMWMER = 406
INTEGER (KIND=JPIM), PARAMETER :: JPMHT = 21
INTEGER (KIND=JPIM), PARAMETER :: JPMLAT = 37
INTEGER (KIND=JPIM), PARAMETER :: JPMLON = 37

! -------------------------------------------------------------------------

END MODULE PARCLRADLID
