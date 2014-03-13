#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
# ifdef coupler_ctem

      SUBROUTINE CTEM_SEND_FLD(TIMELABEL)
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

      INTEGER i,j,k,m
      INTEGER TIMELABEL      ! Timestamp to use in output file (YYYYMMDD)


      R_START_
# include "start.h"  /* This contains executable statements */

        IF(CTEMMOD.EQ.1) THEN
         CALL SETLAB(ibuf_FCANMXARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("FCAN"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_ZOLNCARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("ZOLN"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_AILCARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8(" AIL"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_CMASVGARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("CMAS"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_ALVISCARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("ALVC"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_ALNIRCARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("ALNC"),0,LON,LAT,0,1)

         CALL SETLAB(ibuf_CURFRAC, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("FRAC"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_AILCGARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("ALIG"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_SLAIARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("SLAI"),0,LON,LAT,0,1)

         CALL SETLAB(ibuf_RMATCARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("RMAT"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_RMATCTMARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("RMTC"),0,LON,LAT,0,1)

         CALL SETLAB(ibuf_PAICARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("PAIC"),0,LON,LAT,0,1)
         CALL SETLAB(ibuf_SLAICARY, nc4to8("GRID"), TIMELABEL,
     &                       nc4to8("SLAC"),0,LON,LAT,0,1)


         DO K = 1, IC+1
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=FCANMXARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1, ibuf_FCANMXARY,  atmos, a_fcanm)
         ENDDO

         DO K = 1, IC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=ZOLNCARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1,  ibuf_ZOLNCARY,   atmos, a_zoln)
         ENDDO

         DO K = 1, IC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=AILCARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1,   ibuf_AILCARY,    atmos, a_ail)
         ENDDO

         DO K = 1, IC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=CMASVGARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1, ibuf_CMASVGARY,  atmos, a_cmasv)
         ENDDO

         DO K = 1, IC+1
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=ALVISCARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1, ibuf_ALVISCARY,  atmos, a_alvis)
         ENDDO

         DO K = 1, IC+1
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=ALNIRCARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1, ibuf_ALNIRCARY,  atmos, a_alnir)
         ENDDO

         DO K = 1, ICC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=CURFRAC(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1,   ibuf_CURFRAC,    atmos, a_curf)
         ENDDO

         DO K = 1, ICC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=AILCGARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1,  ibuf_AILCGARY,   atmos, a_ailc)
         ENDDO

         DO K = 1, ICC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=SLAIARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1,   ibuf_SLAIARY,    atmos, a_slai)
         ENDDO

         DO M = 1, IG
          DO K = 1, IC
           DO I = 1, LON
            DO J = 1, LAT
             CTEMP1(I,J)=RMATCARY(I,J,K,M)
            ENDDO
           ENDDO
           CALL Send_fld(CTEMP1,  ibuf_RMATCARY,   atmos, a_rmat)

          ENDDO
         ENDDO

         DO M = 1, IG
          DO K = 1, ICC
           DO I = 1, LON
            DO J = 1, LAT
             CTEMP1(I,J)=RMATCTMARY(I,J,K,M)
            ENDDO
           ENDDO
           CALL Send_fld(CTEMP1,ibuf_RMATCTMARY, atmos, a_rmatct)
          ENDDO
         ENDDO

         DO K = 1, IC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=PAICARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1,   ibuf_PAICARY,    atmos, a_paic)
         ENDDO

         DO K = 1, IC
          DO I = 1, LON
           DO J = 1, LAT
            CTEMP1(I,J)=SLAICARY(I,J,K)
           ENDDO
          ENDDO
          CALL Send_fld(CTEMP1,   ibuf_SLAICARY,    atmos, a_slaic)
         ENDDO

        ENDIF ! IF CTEMMOD.EQ.1


# include "fini.h"
      R_FINI_

      RETURN
      END

# endif
#endif

