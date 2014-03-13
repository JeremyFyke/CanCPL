#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
# ifdef coupler_ctem

      SUBROUTINE CTEM_RECV_FLD
#ifdef use_cancpl
      use com_cpl
#endif

# include "top.h"
# include "param.h"
# include "cccma.h"

# include "mpi_ocean.h"
# include "coupling.h"
# include "taginfo.h"

      INTEGER LON
      INTEGER LAT
      PARAMETER(LON=_LON_,LAT=_LAT_)

# include "ctem.h"
# include "cpl_iounit.h"
# include "cpl_ibuf.h"

      INTEGER i,j,k


      R_START_
# include "start.h"  /* This contains executable statements */

         IF(CTEMMOD.EQ.1) THEN
C          GET CTEM RELATED VARIABLES FROM AGCM
C
            CALL Recv_fld (    TAARY,     ibuf_TA,   atmos,     a_ta)
            CALL Recv_fld ( FSNOWARY,  ibuf_FSNOW,   atmos,  a_fsnow)
            CALL Recv_fld ( TCANOARY,  ibuf_TCANO,   atmos,  a_tcano)
            CALL Recv_fld ( TCANSARY,  ibuf_TCANS,   atmos,  a_tcans)
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1,   ibuf_TBAR,   atmos,   a_tbar)
            DO I = 1, LON
             DO J = 1, LAT
              TBARARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1,  ibuf_TBARC,   atmos,  a_tbarc)
            DO I = 1, LON
             DO J = 1, LAT
              TBARCARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1, ibuf_TBARCS,   atmos, a_tbarcs)
            DO I = 1, LON
             DO J = 1, LAT
              TBARCSARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1,  ibuf_TBARG,   atmos,  a_tbarg)
            DO I = 1, LON
             DO J = 1, LAT
              TBARGARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1, ibuf_TBARGS,   atmos, a_tbargs)
            DO I = 1, LON
             DO J = 1, LAT
              TBARGSARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1, ibuf_THLIQC,   atmos, a_thliqc)
            DO I = 1, LON
             DO J = 1, LAT
              THLIQCARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1, ibuf_THLIQG,   atmos, a_thliqg)
            DO I = 1, LON
             DO J = 1, LAT
              THLIQGARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, ICC
            CALL Recv_fld ( CTEMP1,   ibuf_ANCS,   atmos,   a_ancs)
            DO I = 1, LON
             DO J = 1, LAT
              ANCSARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, ICC
            CALL Recv_fld ( CTEMP1,   ibuf_ANCG,   atmos,   a_ancg)
            DO I = 1, LON
             DO J = 1, LAT
              ANCGARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, ICC
            CALL Recv_fld ( CTEMP1,  ibuf_RMLCS,   atmos,  a_rmlcs)
            DO I = 1, LON
             DO J = 1, LAT
              RMLCSARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, ICC
            CALL Recv_fld ( CTEMP1,  ibuf_RMLCG,   atmos,  a_rmlcg)
            DO I = 1, LON
             DO J = 1, LAT
              RMLCGARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
           DO K = 1, IG
            CALL Recv_fld ( CTEMP1, ibuf_THICEC,   atmos, a_thicec)
            DO I = 1, LON
             DO J = 1, LAT
              THICECARY(I,J,K)=CTEMP1(I,J)
             ENDDO
            ENDDO
           ENDDO
C
         ENDIF ! IF CTEMMOD.EQ.1


# include "fini.h"
      R_FINI_

      RETURN
      END

# endif
#endif

