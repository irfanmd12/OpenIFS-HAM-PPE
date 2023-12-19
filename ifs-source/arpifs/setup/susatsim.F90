SUBROUTINE SUSATSIM

!**** *SUSATSIM*  - SETUP RTTOV FOR SIMULATED SATELLITE IN POSPROCESSING

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SUSATSIM*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE

!     METHOD.
!     -------
!        So far this is hard coded for Meteosat 10.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      TOMAS WILHELMSSON *ECMWF*  2015-08-26

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1,     ONLY : JPIM, JPRB
USE YOMHOOK,      ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN,       ONLY : NULERR, NULNAM, NULOUT
USE YOMCT0,       ONLY : LFDBOP
USE YOMMP0,       ONLY : NPROC, MYPROC
USE SATS_MIX,     ONLY : NLSAT
USE YOMSATSIM,    ONLY : JPSATSIM, NSATSIM, MSATSIM, NTOPLEVELS, NINST, NCHAN, &
 & MSATID, MSERIES, MINST, MCHAN, MRTCHAN, RCWN
USE ECSORT_MIX,   ONLY : KEYSORT
USE IOSTREAM_MIX, ONLY : INI_IOSTREAM
USE YOMIO_SERV,   ONLY : IO_SERV_C001

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: NRTLEV=54, JPMAXCHAN=20

INTEGER(KIND=JPIM), DIMENSION(JPSATSIM) :: IERR, ISATID, IRTIDX, ISENSOR, INCHAN
INTEGER(KIND=JPIM), DIMENSION(JPSATSIM) :: ISERIESID, ISATNO, ISATCOEF
INTEGER(KIND=JPIM), DIMENSION(JPSATSIM) :: IRTOFFSET
LOGICAL,            DIMENSION(JPSATSIM) :: LAEROSOL, LCLOUD

INTEGER(KIND=JPIM) :: IVALCHANS(JPMAXCHAN,JPSATSIM)
REAL(KIND=JPRB)    :: ZCWNCHANS(JPMAXCHAN,JPSATSIM)

INTEGER(KIND=JPIM) :: J, ID, ICHAN, IDX, IINST, IRET, ILAST

REAL(KIND=JPRB) :: ZWL
REAL(KIND=JPRB) :: ZLEVS(NRTLEV)

LOGICAL :: LTELSEM

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: ISRCHEQ
EXTERNAL ISRCHEQ


!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "getsatid.intfb.h"
#include "posnam.intfb.h"

#include "namsatsim.nam.h"

#include "rttvi.h"

IF (LHOOK) CALL DR_HOOK('SUSATSIM',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------
!                  1. Read namelist
!----------------------------------------------------------------------

MSATSIM(:) = -9

CALL POSNAM(NULNAM,'NAMSATSIM')
READ(NULNAM,NAMSATSIM)

DO J=1, JPSATSIM
  IF (MSATSIM(J) < 0) EXIT
ENDDO
NSATSIM=(J-1)

IF (NSATSIM > 0) THEN

IF (LFDBOP .AND. IO_SERV_C001%NPROC_IO == 0) THEN
  WRITE(NULOUT,*) 'SIMULATED SATELLITE IMAGES TO FDB ONLY WORKS WITH IO SERVER'
  CALL ABOR1(' SUSATSIM: SIMULATED SATELLITE IMAGES TO FDB ONLY WORKS WITH IO SERVER')
ENDIF

!----------------------------------------------------------------------
!                  2. Allocations
!----------------------------------------------------------------------

ALLOCATE(NTOPLEVELS(NSATSIM))
ALLOCATE(NCHAN(NSATSIM))
ALLOCATE(MSATID(NSATSIM))
ALLOCATE(MSERIES(NSATSIM))
ALLOCATE(MINST(NSATSIM))
ALLOCATE(MCHAN(NSATSIM))
ALLOCATE(MRTCHAN(NSATSIM))
ALLOCATE(RCWN(NSATSIM))

!----------------------------------------------------------------------
!                  3. Decode MSATSIM
!----------------------------------------------------------------------

! Format of MSATSIM: SSSCCC, with
! SSS=satellite/buffer id, and CCC=channel number 

CALL KEYSORT(IRET,MSATSIM,NSATSIM)

IINST = 0
ILAST = -9999
NCHAN(:) = 0
DO J = 1, NSATSIM
  ID =  MSATSIM(J)/1000000
  MSATID(J) = ID
  MINST(J)  = (MSATSIM(J) - 1000000*ID)/1000
  MCHAN(J)  = MOD(MSATSIM(J),1000)
  IF (ILAST /= MSATID(J)) THEN
    IINST = IINST + 1
    ISATID(IINST) = ID
    ILAST = ID
  ENDIF
  IRTIDX(J) = IINST
  NCHAN(IINST) = NCHAN(IINST) + 1
ENDDO
NINST = IINST

!----------------------------------------------------------------------
!                  4. RTTOV initialisations
!----------------------------------------------------------------------

! Map from WMO satellite id to RTTOV series and satellite number
CALL GETSATID(NINST,ISATID,ISERIESID,ISATNO)

! Map from WMO satellite id to WMO series, WMO instrument and RTTOV sensor ids
DO J = 1, NSATSIM
  IDX = IRTIDX(J)
  SELECT CASE(MSATID(J))
  CASE(54)              ! METEOSAT-7  
    MSERIES(J)  = 332   !   MTP
    IINST       = 205   !   MVIRI
    IRTOFFSET(IDX) = 0 
    ISENSOR(IDX)   = 20
  CASE(55:56)           ! METEOSAT-8 to 9
    MSERIES(J) = 333    !   MSG 
    IINST      = 207    !   SEVIRI
    IRTOFFSET(IDX) = 3  !   Correction for erroneous numbering in RTTOV coef file
    ISENSOR(IDX)   = 21
  CASE(57)              ! METEOSAT-10  
    MSERIES(J) = 333    !   MSG 
    IINST      = 207    !   SEVIRI
    IRTOFFSET(IDX) = 3 
    ISENSOR(IDX)   = 21
  CASE(70)              ! METEOSAT-11 
    MSERIES(J) = 333    !   MSG 
    IINST      = 207    !   SEVIRI
    IRTOFFSET(IDX) = 3
    ISENSOR(IDX)   = 21
  CASE(252:259)         ! GOES 8 to 15
    MSERIES(J) = 241    !   GOES 
    IINST      = 615    !   IMAGER
    IRTOFFSET(IDX) = 1  !   Correction for erroneous numbering in RTTOV coef file
    ISENSOR(IDX)   = 22
  CASE(171)             ! MTSAT-1R
    MSERIES(J) = 272    !   MTSAT 
    IINST      = 294    !   JAMI
    IRTOFFSET(IDX) = 1  !   *** RTTOV numbering is not contigous! ***
    ISENSOR(IDX)   = 24
  CASE(172)             ! MTSAT-2
    MSERIES(J) = 272    !   MTSAT 
    IINST      = 295    !   IMAGER/MTSAT-2
    IRTOFFSET(IDX) = 1  !   *** RTTOV numbering is not contigous! ***
    ISENSOR(IDX)   = 24
  CASE(173:174)         ! Himawari-8 to 9
    MSERIES(J) = 273    !   Himawari 
    IINST      = 297    !   AHI
    IRTOFFSET(IDX) = 0 
    ISENSOR(IDX)   = 56
  CASE DEFAULT
    WRITE(NULERR,*) 'Unknown satellite id:',MSATID(J)
    CALL ABOR1('SUSATSIM: MSAT PROBLEM')
  END SELECT
  IF (IINST /= MINST(J)) THEN
    WRITE(NULERR,*) 'Wrong instrument ',MINST(J),' for satellite ',MSATID(J), &
     & ' should be ', IINST
    CALL ABOR1('SUSATSIM: MSAT PROBLEM')
  ENDIF
ENDDO

ISATCOEF(1:NINST) = (/ (J,J=1,NINST) /)
LAEROSOL(1:NINST) = .FALSE.
LCLOUD  (1:NINST) = .TRUE.
INCHAN  (1:NINST) = 0

LTELSEM          = .FALSE.

CALL RTTVI(NPROC, MYPROC, IERR, &
 & NINST, NLSAT, JPMAXCHAN, &
 & ISATCOEF, ISERIESID, ISATNO, ISENSOR, &
 & INCHAN, IVALCHANS, ZCWNCHANS, &
 & NTOPLEVELS, &
 & ZLEVS, LAEROSOL, LCLOUD, LTELSEM)

IF (ANY(IERR(1:NINST) /= 0)) THEN
  DO J=1,NINST
    IF (IERR(J) /= 0) THEN
      WRITE(NULERR,*) ' RTTVI error for satid sensor:',ISATID(J), ISENSOR(J)
      WRITE(NULERR,*) ' RTTVI IERR=',IERR(J)
    ENDIF
  ENDDO
  CALL ABOR1('SUSATSIM: RTTVI PROBLEM')
ENDIF

WRITE(NULOUT,*) ' SUSATSIM: Simulated satellite images'
WRITE(NULOUT,*)
WRITE(NULOUT,*) 'Image Satellite Instrument Channel RTTOV channel Central wavelength (micron)'  

DO J = 1, NSATSIM
 IDX = IRTIDX(J)
 ICHAN = ISRCHEQ(JPMAXCHAN,IVALCHANS(1,IDX),1,MCHAN(J)-IRTOFFSET(IDX))
 IF (ICHAN > JPMAXCHAN) THEN
    WRITE(NULERR,*) 'Unknown channel number ',MCHAN(J), ' for satellite ',MSATID(J)
    CALL ABOR1('SUSATSIM: MSAT PROBLEM')
 ENDIF
 MRTCHAN(J) = ICHAN
 RCWN(J)    = ZCWNCHANS(ICHAN,IDX)
 ZWL        = 1.0E4_JPRB/RCWN(J)
 WRITE(NULOUT,'(I4,I10,I11,I8,I14,F20.2)') J,MSATID(J),MINST(J),MCHAN(J),MRTCHAN(J),ZWL
ENDDO

WRITE(NULOUT,*)

CALL INI_IOSTREAM(KSATID=MSATID,KSERIES=MSERIES,KINST=MINST,KCHAN=MCHAN,PCWN=RCWN)


ENDIF

IF (LHOOK) CALL DR_HOOK('SUSATSIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUSATSIM
