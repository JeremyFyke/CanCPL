#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
# ifdef coupler_ctem

      SUBROUTINE CTEM_INTERPOL_LAND_COVER (MONTH,CYEAR,CDAY,CSEC,GC)

# include "top.h"
# include "param.h"
# include "cccma.h"


      INTEGER LON
      INTEGER LAT
      PARAMETER(LON=_LON_,LAT=_LAT_)

# include "ctem.h"
# include "cpl_iounit.h"

      integer i,j,k,m

      REAL CYEAR             ! Compressed time year    (... -2, -1, 0, 1, 2 ....)
      REAL CDAY              ! Compressed time day     (1, 2, 3 ...   364, 365)
      REAL MONTH             ! Extended time month  (1, 2, 3 ...  12)
      REAL    GC         (LON,LAT)     !  Ground cover (-1=land,0=ocean,1=ice)
      REAL  CSEC
C
      INTEGER START_DAYS_OF_MONTHS(12), DIVDAYS, MID_MONTH_DAYS(12)
      INTEGER MONTHP1, TMESTMP1, TMESTMP2
C
      DATA START_DAYS_OF_MONTHS /1,32,60,91,121,152,182,213,244,274,
     &305,335/
      DATA MID_MONTH_DAYS /15,46,74,105,135,166,196,227,258,288,319,
     +349/
C
      R_START_
# include "start.h"  /* This contains executable statements */

      IF (CTEMMOD.EQ.1)THEN
C
C       FIND THE LAND COVER FOR THE CURRENT DAY USING VALUES WE EXTRACTED IN
C       CTEM_INIT.F
C
        LNDCVRYR1 = LNDCVRYR2*10000 + MONTH * 100 + CDAY - 
     &              START_DAYS_OF_MONTHS(MONTH) + 1 ! FOR USE IN WRITECS
C
C       AT THIS TIME I DO NOT HAVE LAND COVER BEYOND 2100 SO THE TIME STAMP
C       USED IN SAVING LAND COVER IN THE CM FILE IN WRITECS SUBROUTINE CANNOT 
C       BE GREATER THAN THE LAST DAY OF 2100.
C
        IF(LNDCVRYR1.GT.21001231) THEN
          LNDCVRYR1 = 21001231
        ENDIF
C
C       IF ITS 15th OF THE MONTH THEN GET LAND COVER DATA SO THAT WE CAN
C       CONTINUE OUR DAILY INTERPOLATION
C
        IF(CDAY.EQ.START_DAYS_OF_MONTHS(MONTH)+14.AND.
     &     LNDCVRMOD.EQ.12345) THEN

          TMESTMP1 = LNDCVRYR2*100 + MONTH
          C_CLIM_TIME(1,1)=LNDCVRYR2
          C_CLIM_TIME(2,1)=MID_MONTH_DAYS(MONTH)
          C_CLIM_TIME(3,1)=0.0
          MONTHP1 = MONTH + 1
          IF (MONTHP1.NE.13)THEN
            TMESTMP2 = LNDCVRYR2*100 + MONTH + 1
            C_CLIM_TIME(1,2)=LNDCVRYR2
            C_CLIM_TIME(2,2)=MID_MONTH_DAYS(MONTH+1)
            C_CLIM_TIME(3,2)=0.0
          ELSE IF( MONTHP1.EQ.13)THEN
            TMESTMP2 = (LNDCVRYR2+1)*100 + 1 ! JANUARY OF NEXT YEAR
            IF (TMESTMP2.GT.210012) TMESTMP2=210012
            C_CLIM_TIME(1,2)=LNDCVRYR2+1
            C_CLIM_TIME(2,2)=MID_MONTH_DAYS(1)
            C_CLIM_TIME(3,2)=0.0
          ENDIF
C
C         15th OF THIS MONTH VALUES NOW BECOME PREFRAC
C
          PREFRAC(:,:,:)=NEWFRAC(:,:,:)
C
C         AND WE GET VALUES FOR THE 15th OF THE NEXT MONTH
C
          OPEN(NF13,FILE='LNDCVR18502100',FORM='UNFORMATTED')
          DO K = 1, ICC
             CALL GETFLD2(NF13,CTEMP1,-1,TMESTMP2,NC4TO8("FRAC"),K,
     &                    IBUF,MAXX,OK)
             IF (.NOT. OK)      CALL XIT('CTEM_INTERPOL_LAND_COVER',-1)     
             DO I = 1, LON
               DO J = 1, LAT
                 NEWFRAC(I,J,K)=CTEMP1(I,J) ! START OF NEXT MONTH VALUES
               ENDDO
             ENDDO
           ENDDO
           CLOSE(NF13)

        ENDIF
C
C       WE HAVE NEW AND PERVIOUS LAND COVER WE FIND THE LAND
C       COVER FOR THE GIVEN DAY WHICH WE CALL CURFRAC (THIS IS INFACT
C       LAND COVER AT THE START OF THE DAY). PLUS WE ALSO FIND LAND
C       COVER FOR THE END OF THIS DAY/BEGINNING OF NEXT DAY FOR USE
C       THE LAND USE CHANGE SUBROUTINE.
C

        DO K = 1, ICC
             USEFRAC(:,:,1)=PREFRAC(:,:,K)
             USEFRAC(:,:,2)=NEWFRAC(:,:,K)
C
C           TIME STAMPS FOR INTERPOLATION USING WARREN'S SUBROUTINE. THESE
C           ARE FOR THE CURRENT DAY
C
             C_TMP_TIME(1)=LNDCVRYR2
             C_TMP_TIME(2)=CDAY
             C_TMP_TIME(3)=CSEC
C
             CALL CTMINTR(USEFRAC,C_CLIM_TIME,2,CTEMP1,C_TMP_TIME,1,
     +                    LON*LAT,1)
             CURFRAC(:,:,K)=CTEMP1(:,:)
C
C            TIME STAMPS FOR THE NEXT DAY
C
             IF(CDAY.LT.365) THEN
               C_TMP_TIME(2)=CDAY+1
             ELSE IF(CDAY.EQ.365) THEN
               C_TMP_TIME(1)=LNDCVRYR2 + 1
               C_TMP_TIME(2)=1
             ENDIF
C
             CALL CTMINTR(USEFRAC,C_CLIM_TIME,2,CTEMP1,C_TMP_TIME,1,
     +                    LON*LAT,1)
             NXTFRAC(:,:,K)=CTEMP1(:,:)

        ENDDO
C
C       SOME GLACIAL CELLS (TAGGED WITH SAND EQUAL TO -4) MAY HAVE SOME 
C       VEGETATION ACCORDING TO DAVID PRICE'S LAND COVER DATA SETS. FORCE
C       THE FRACTIONAL COVERAGE OF ALL PFTs EQUAL TO ZERO OVER GLACIAL CELLS.
C
        DO I = 1, LON
          DO J = 1, LAT
            IF( NINT(SANDARRY(I,J,1)).EQ.-4 .OR. 
     &      SOILDPTH(I,J).LT.1E-05 )THEN
               CURFRAC(I,J,:)=0.0 
               NEWFRAC(I,J,:)=0.0 
               PREFRAC(I,J,:)=0.0 
            ENDIF 
          ENDDO 
        ENDDO 
C
C       GATHER LAND COVER NUMBERS THAT WILL BE USED BY CTEM
C
        CCOUNT=0
        DO I = 1, LON
          DO J = 1, LAT
            IF(GC(I,J).LT.-0.5)THEN   ! IF LAND
              CCOUNT = CCOUNT + 1

              DO K = 1, ICC
                FCANCMX(CCOUNT,K) =CURFRAC(I,J,K)
                TODFRAC(CCOUNT,K) =NXTFRAC(I,J,K)
              ENDDO

            ENDIF
          ENDDO
        ENDDO
C
C       CONVERT FRACTIONAL COVERAGE OF CTEM 9 PFTs TO FRACTIONAL
C       COVERAGE OF CLASS 4 PFTs
C
        DO J = 1, IC
          DO I = 1, ILG
            FCANMX(I,J)=0.0
          ENDDO
        ENDDO
C
        K1=0
        DO J = 1, IC
          IF(J.EQ.1) THEN
            K1 = K1 + 1
          ELSE
            K1 = K1 + NOL2PFTS(J-1)
          ENDIF
          K2 = K1 + NOL2PFTS(J) - 1
          DO M = K1, K2
            DO I = 1, ILG
              FCANMX(I,J)=FCANMX(I,J)+FCANCMX(I,M)
            ENDDO
          ENDDO
        ENDDO
C
C       PUT LAND COVER THAT NEEDS TO BE PASSED TO THE ATMOSPHERE FOR
C       USE BY CLASS INTO OUR USUAL ARRAY (LON x LAT) FORM, I.E. SCATTER
C
        CCOUNT=0
        DO I = 1, LON
          DO J = 1, LAT
            IF(GC(I,J).LT.-0.5)THEN
C
              CCOUNT=CCOUNT+1
C
              DO K = 1, IC
C               FCANMX - CURRENT FRACTIONAL COVEAGES OF 4 CLASS PFTs
                FCANMXARY(I,J,K)=FCANMX(CCOUNT,K)
              ENDDO
C
            ENDIF
          ENDDO
        ENDDO
C
      ENDIF  ! IF CTEMMOD.EQ.1 


# include "fini.h"
      R_FINI_

      RETURN
      END

# endif
#endif

