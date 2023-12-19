#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE SLEXTPOL_OBS(YDDIM,YDSL,KFLDSLB,PARSLB,PB1A)

!****-------------------------------------------------------------------
!**** *SLEXTPOL_OBS* - Communication for horizontal interpolations: 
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
!        *CALL* *SLEXTPOL_OBS(...)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!        - YDSL       : SL_STRUCT definition
!        - KFLDSLB    : number of fields.
!        - PARSLB     : parity for extra-polar calculations.

!        INPUT/OUTPUT:
!        - PB1A       : fields to be computed at the extra-polar latitudes.


!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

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
!      K.Yessad  (Oct 2008) Unified version
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G. Mozdzynski (Aug 2011): support higher order interpolation
!      G. Mozdzynski (May 2012): further cleaning
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN_IFSAUX, ONLY : NULOUT
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM)        ,INTENT(IN)    :: YDDIM
TYPE(SL_STRUCT)   ,INTENT(IN)    :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PARSLB(KFLDSLB) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(KFLDSLB,YDSL%NASLB1) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IGLGLO, IGLLOC, IGLSGLO, IGLSLOC, ILFB,&
 & ILPT, ILSB, IPT, IPTF, IST, JFLD, JGLLOC, JLP  

LOGICAL :: LLNOR, LLSUD
INTEGER(KIND=JPIM) :: IJPT
INTEGER(KIND=JPIM) :: IPTA(YDSL%NASLB1),IJPTA(YDSL%NASLB1)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLEXTPOL_OBS',0,ZHOOK_HANDLE)
ASSOCIATE(NSTENCILWIDE=>YDDIM%NSTENCILWIDE)
!     ------------------------------------------------------------------



!     ** Search through all latitudes within halo region.

ILSB=MAX(YDSL%NDGSAG,YDSL%MYFRSTACTLAT-YDSL%NSLWIDEN)-YDSL%NFRSTLOFF
ILFB=MIN(YDSL%NDGENG,YDSL%MYLSTACTLAT +YDSL%NSLWIDES)-YDSL%NFRSTLOFF

!     ** Fix extra data required that has not been communicated:
!        1) pole mimics from core data.
!        2) end of latitude star copies.

CALL GSTATS(1133,0)

DO JGLLOC=ILSB,ILFB

  IGLGLO=JGLLOC+YDSL%NFRSTLOFF
  LLNOR=(IGLGLO >= YDSL%NDGSAG).AND.(IGLGLO <= 0)
  LLSUD=(IGLGLO >= YDSL%NDGLG+1).AND.(IGLGLO <= YDSL%NDGENG)

  IF (LLNOR.OR.LLSUD) THEN

    IF (LLNOR) IGLSGLO=1-IGLGLO
    IF (LLSUD) IGLSGLO=2*YDSL%NDGLG+1-IGLGLO

    ! * Local view also required.

    IGLLOC=IGLGLO-YDSL%NFRSTLOFF
    IGLSLOC=IGLSGLO-YDSL%NFRSTLOFF

    ! * Determine which mimic points come from this processors core region.

    DO JLP=YDSL%NSLSTA(IGLLOC),YDSL%NSLONL(IGLLOC)+YDSL%NSLSTA(IGLLOC)-1

      ILPT=MOD(JLP-1+YDSL%NLOENG(IGLGLO),YDSL%NLOENG(IGLGLO))+1
      IPT =YDSL%NSLOFF(IGLLOC)+&
       & MOD(ILPT-YDSL%NSLSTA(IGLLOC)+YDSL%NLOENG(IGLGLO),YDSL%NLOENG(IGLGLO))  
      IPTF=YDSL%NSLOFF(IGLSLOC)+&
       & MOD(ILPT-YDSL%NSLSTA(IGLSLOC)+YDSL%NLOENG(IGLSGLO),YDSL%NLOENG(IGLSGLO))  
      IF(IPT >= YDSL%NASLB1 .OR. IPT < 1 .OR. IPTF >= YDSL%NASLB1 .OR. IPTF < 1 ) THEN
        WRITE(NULOUT,'(A,14I8)') ' ***** SLEXTPOL_OBS ERROR ***** ',&
         & IPT,IPTF,ILPT,JLP,IGLLOC,IGLGLO,IGLSLOC,&
         & YDSL%NASLB1,YDSL%NSLOFF(IGLLOC),YDSL%NSLOFF(IGLSLOC),&
         & YDSL%NSLSTA(IGLLOC),YDSL%NSLSTA(IGLSLOC),&
         & YDSL%NLOENG(IGLGLO),YDSL%NLOENG(IGLSGLO)  
        CALL ABOR1(' SLEXTPOL_OBS ERROR ')
      ENDIF
     
      ! update only if the polar mimic points are required on this processor

      IF ( (YDSL%NSLOFF(IGLSLOC) <= IPTF).AND.&
       & (IPTF <= YDSL%NSLOFF(IGLSLOC)+YDSL%NSLONL(IGLSLOC)-1) ) THEN  
        DO JFLD=1,KFLDSLB
          PB1A(JFLD,IPT+1)=PB1A(JFLD,IPTF+1)
        ENDDO
      ENDIF
      ! The mirrored latitudes close to the poles require correction for
      !  symmetric and antisymmetric properties (PARSLB).
      DO JFLD=1,KFLDSLB
        PB1A(JFLD,IPT+1)=PARSLB(JFLD)*PB1A(JFLD,IPT+1)
      ENDDO
 
    ENDDO

    ! The mirrored latitudes close to the poles require correction for 
    !  symmetric and antisymmetric properties (PARSLB).


  ENDIF

ENDDO
!     ** If complete latitude present we correct for additional points
!        required at start/finish for interpolation star.


!$OMP PARALLEL PRIVATE(JFLD,JGLLOC,IST,IEND)
!$OMP DO SCHEDULE(STATIC)
DO JGLLOC=ILSB,ILFB
  IF (YDSL%NLOENG(JGLLOC+YDSL%NFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
    IST =YDSL%NSLOFF(JGLLOC)-(NSTENCILWIDE-1)
    IEND=YDSL%NSLOFF(JGLLOC)+YDSL%NLOENG(JGLLOC+YDSL%NFRSTLOFF)
    DO JFLD=1,KFLDSLB
      IF(     NSTENCILWIDE==2 )THEN
        PB1A(JFLD,IST +1)=PB1A(JFLD,IEND )
        PB1A(JFLD,IEND+1)=PB1A(JFLD,IST+2)
        PB1A(JFLD,IEND+2)=PB1A(JFLD,IST+3)
      ELSEIF( NSTENCILWIDE==3 )THEN
        PB1A(JFLD,IST +1)=PB1A(JFLD,IEND-1)
        PB1A(JFLD,IST +2)=PB1A(JFLD,IEND  )
        PB1A(JFLD,IEND+1)=PB1A(JFLD,IST+3 )
        PB1A(JFLD,IEND+2)=PB1A(JFLD,IST+4 )
        PB1A(JFLD,IEND+3)=PB1A(JFLD,IST+5 )
      ENDIF
    ENDDO
  ENDIF
ENDDO
!$OMP END DO
!$OMP END PARALLEL

CALL GSTATS(1133,1)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SLEXTPOL_OBS',1,ZHOOK_HANDLE)
END SUBROUTINE SLEXTPOL_OBS
