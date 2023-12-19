SUBROUTINE SLEXTPOLAD_OBS(YDDIM,YDSL,KFLDSLB,PARSLB,PB1A)  

!****-------------------------------------------------------------------
!**** *SLEXTPOLAD_OBS* - Communication for horizontal interpolations: 
!                  Adjoint of SLEXTPOL.
!                  Special Pole treatment.

!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *SLEXTPOLAD_OBS(...)*

!        Explicit arguments :
!        --------------------
!        - YDSL       : SL_STRUCT definition
!        - KFLDSLB    : number of fields.
!        - PARSLB     : parity for extra-polar calculations.
!        - PB1A       : fields to be computed at the extra-polar latitudes.

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!      None.
!      Is called by SCAN2MAD and CALL_SL_AD.

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about distributed memory.

!     Author.
!     -------
!      Lars ISAKSEN (ECMWF), OCTOBER 1995.

!     Modifications.
!     --------------
!      02-10-01  G.Mozdzynski     support for radiation on-demand comms
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Dec 2008) Cleanings
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G. Mozdzynski (Aug 2011): support higher order interpolation
!      G. Mozdzynski (May 2012): further cleaning
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
! arp/ifs dependencies to be solved later.
USE YOMMP0   , ONLY : LSLDEBUG
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM)        ,INTENT(IN)    :: YDDIM
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PARSLB(KFLDSLB) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(KFLDSLB,YDSL%NASLB1) 


!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IGLGLO, IGLLOC, IGLSGLO, IGLSLOC, ILFB,&
 & ILPT, ILSB, IPT, IPTF, IST, JFLD, JGLLOC, JLP  

LOGICAL :: LLNOR, LLSUD
INTEGER(KIND=JPIM) :: ILEN, JOFF
INTEGER(KIND=JPIM),ALLOCATABLE :: IPTA(:), IPTFA(:), I_LPTA(:)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "check_sl_struct.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLEXTPOLAD_OBS',0,ZHOOK_HANDLE)
ASSOCIATE(NSTENCILWIDE=>YDDIM%NSTENCILWIDE)
!     ------------------------------------------------------------------


ILEN=1

!     ** Search through all latitudes within halo region.

ILSB=MAX(YDSL%NDGSAG,YDSL%MYFRSTACTLAT-YDSL%NSLWIDE)-YDSL%NFRSTLOFF
ILFB=MIN(YDSL%NDGENG,YDSL%MYLSTACTLAT +YDSL%NSLWIDE)-YDSL%NFRSTLOFF

!     ** If complete latitude present we correct for additional points
!        required at start/finish for interpolation star.

CALL GSTATS(1815,0)
!$OMP  PARALLEL DO SCHEDULE(STATIC)&
!$OMP& PRIVATE(JGLLOC,IST,IEND,JFLD)
DO JFLD=1,KFLDSLB
  DO JGLLOC=ILSB,ILFB
    IF (YDSL%NLOENG(JGLLOC+YDSL%NFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-(NSTENCILWIDE-1)
      IEND=YDSL%NSLOFF(JGLLOC)+YDSL%NLOENG(JGLLOC+YDSL%NFRSTLOFF)
      IF(     NSTENCILWIDE==2 )THEN
        PB1A(JFLD,IST+2)=PB1A(JFLD,IST+2)+PB1A(JFLD,IEND+1)
        PB1A(JFLD,IST+3)=PB1A(JFLD,IST+3)+PB1A(JFLD,IEND+2)
        PB1A(JFLD,IEND )=PB1A(JFLD,IEND )+PB1A(JFLD,IST+1)
      ELSEIF( NSTENCILWIDE==3 )THEN
        PB1A(JFLD,IST+3 )=PB1A(JFLD,IST+3 )+PB1A(JFLD,IEND+1)
        PB1A(JFLD,IST+4 )=PB1A(JFLD,IST+4 )+PB1A(JFLD,IEND+2)
        PB1A(JFLD,IST+5 )=PB1A(JFLD,IST+5 )+PB1A(JFLD,IEND+3)
        PB1A(JFLD,IEND-1)=PB1A(JFLD,IEND-1)+PB1A(JFLD,IST+1)
        PB1A(JFLD,IEND  )=PB1A(JFLD,IEND  )+PB1A(JFLD,IST+2)
      ENDIF
    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO

DO JGLLOC=ILSB,ILFB
  IGLGLO=JGLLOC+YDSL%NFRSTLOFF
  LLNOR=(IGLGLO >= YDSL%NDGSAG).AND.(IGLGLO <= 0)
  LLSUD=(IGLGLO >= YDSL%NDGLG+1).AND.(IGLGLO <= YDSL%NDGENG)
  IF (LLNOR.OR.LLSUD) THEN
    IGLLOC=IGLGLO-YDSL%NFRSTLOFF
    ILEN=MAX(ILEN,YDSL%NSLONL(IGLLOC))
  ENDIF
ENDDO

CALL GSTATS(1815,1)

ALLOCATE(IPTA(ILEN))
ALLOCATE(I_LPTA(ILEN))
ALLOCATE(IPTFA(ILEN))

!     ** Fix extra data required that has not been communicated:
!        1) pole mimics from core data.
!        2) end of latitude star copies (extmerb equivalent operations).

CALL GSTATS(1132,0)

DO JGLLOC=ILSB,ILFB

  IGLGLO=JGLLOC+YDSL%NFRSTLOFF
  LLNOR=(IGLGLO >= YDSL%NDGSAG).AND.(IGLGLO <= 0)
  LLSUD=(IGLGLO >= YDSL%NDGLG+1).AND.(IGLGLO <= YDSL%NDGENG)

  IF (LLNOR.OR.LLSUD) THEN

    IF (LLNOR) IGLSGLO=1-IGLGLO
    IF (LLSUD) IGLSGLO=2*YDSL%NDGLG+1-IGLGLO

!         * Local view also required.

    IGLLOC=IGLGLO-YDSL%NFRSTLOFF
    IGLSLOC=IGLSGLO-YDSL%NFRSTLOFF

!         * Determine which mimic points come from this processors core region.
!           The mirrored latitudes close to the poles require correction for
!           symmetric and antisymmetric properties (PARSLB).

    DO JLP=YDSL%NSLSTA(IGLLOC),YDSL%NSLONL(IGLLOC)+YDSL%NSLSTA(IGLLOC)-1

      ILPT=MOD(JLP-1+YDSL%NLOENG(IGLGLO),YDSL%NLOENG(IGLGLO))+1
      IPT =YDSL%NSLOFF(IGLLOC)+&
       & MOD(ILPT-YDSL%NSLSTA(IGLLOC)+YDSL%NLOENG(IGLGLO),YDSL%NLOENG(IGLGLO))  
      IPTF=YDSL%NSLOFF(IGLSLOC)+&
       & MOD(ILPT-YDSL%NSLSTA(IGLSLOC)+YDSL%NLOENG(IGLSGLO),YDSL%NLOENG(IGLSGLO))  
      JOFF=JLP-YDSL%NSLSTA(IGLLOC)+1
      IPTA (JOFF)=IPT
      IPTFA(JOFF)=IPTF
      I_LPTA(JOFF)=0

!           update only if the polar mimic points are required on this processor

      IF ( (YDSL%NSLOFF(IGLSLOC) <= IPTF).AND.&
         & (IPTF <= YDSL%NSLOFF(IGLSLOC)+YDSL%NSLONL(IGLSLOC)-1) ) THEN  
        I_LPTA(JOFF)=1
      ENDIF

    ENDDO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JLP,IPT,IPTF)
    DO JFLD=1,KFLDSLB
      DO JLP=1,YDSL%NSLONL(IGLLOC)
        IPT=IPTA(JLP)
        PB1A(JFLD,IPT+1)=PARSLB(JFLD)*PB1A(JFLD,IPT+1)
      ENDDO
      DO JLP=1,YDSL%NSLONL(IGLLOC)
        IPT =IPTA(JLP)
        IPTF=IPTFA(JLP)
        IF(I_LPTA(JLP) == 1) THEN
          PB1A(JFLD,IPTF+1)=PB1A(JFLD,IPTF+1)+PB1A(JFLD,IPT+1)
!           zero mimic points to avoid adding contribution twice in slcomm
          PB1A(JFLD,IPT+1)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

  ENDIF

ENDDO

CALL GSTATS(1132,1)
DEALLOCATE(IPTA)
DEALLOCATE(I_LPTA)
DEALLOCATE(IPTFA)

IF (LSLDEBUG) CALL CHECK_SL_STRUCT(YDSL,'SLEXTPOLAD_OBS')

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SLEXTPOLAD_OBS',1,ZHOOK_HANDLE)
END SUBROUTINE SLEXTPOLAD_OBS
