#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE SCENARIOS_INIT(NF,SC_MONTH, SC_MONTH_TIME,
     +                          SC_MOD, SC_OFFSET,
     +                          YEAR,LON,LAT)

# include "top.h"
# include "param.h"
# include "cccma.h"
# include "cpl_iounit.h"

      INTEGER LON
      INTEGER LAT

      REAL SC_MONTH(LON,LAT,0:13),SC_MONTH_TIME(3,0:13)
      INTEGER SC_MOD, SC_OFFSET

      REAL INFIELD(LON,LAT),INFIELD1(LON,LAT),INFIELD2(LON,LAT)

      REAL YEAR              ! Extended time year   (... -2, -1, 0, 1, 2 ....)
      INTEGER INYEAR

      INTEGER TMESTMP

      INTEGER MMD(12)
      DATA MMD/16,46,75,106,136,167,197,228,259,289,320,350/

      INTEGER I,J,K

      INTEGER NF

      R_START_
# include "start.h"  /* This contains executable statements */

C =====================================================================
C  Continuously update scenarios from 1850 to 2100 or use specific date
C =====================================================================

      IF ((SC_MOD.EQ.-1).OR.(SC_MOD.GT.0)) THEN

C Calculate the actual calendar year to read from disk
C
        IF (SC_MOD.EQ.-1) THEN
          INYEAR=INT(YEAR)+SC_OFFSET
        ELSE
          INYEAR=(SC_MOD/10000)
        ENDIF
     
C  code is not setup to run for scenario years before 1850 

        IF (INYEAR.LT.1850)                CALL XIT('SCENARIOS_INIT',-1)



c Read December of previous year

        IF (INYEAR.EQ.1850) THEN

C For the first year of a 1850 scenario, we must create a fake Dec 1849 by interpolating
C  from Jan and Feb 1850 values

         TMESTMP = INYEAR*100 + 1
         CALL GETFLD2(NF,INFIELD1,-1,TMESTMP,-1,-1,IBUF,MAXX,OK)
         IF (.NOT. OK)                     CALL XIT('SCENARIOS_INIT',-2)

         TMESTMP = INYEAR*100 + 2
         CALL GETFLD2(NF,INFIELD2,-1,TMESTMP,-1,-1,IBUF,MAXX,OK)
         IF (.NOT. OK)                     CALL XIT('SCENARIOS_INIT',-2)

         REWIND(NF) 

         DO J=1,LAT
           DO I=1,LON
             SC_MONTH(I,J,0) = INFIELD1(I,J) - 
     +        (MMD(1)+365-MMD(12))*
     +            ((INFIELD2(I,J)-INFIELD1(I,J))/(MMD(2)-MMD(1)))
           END DO
         END DO
   

        ELSE

         TMESTMP = (INYEAR-1)*100 + 12
         CALL GETFLD2(NF,INFIELD,-1,TMESTMP,-1,-1,IBUF,MAXX,OK)
         IF (.NOT. OK)                     CALL XIT('SCENARIOS_INIT',-2)

         DO J=1,LAT
           DO I=1,LON
             SC_MONTH(I,J,0) = INFIELD(I,J)
           END DO
         END DO

        ENDIF

c Read 12 monthly fields
        DO K=1,12
         TMESTMP = (INYEAR*100) + K
         CALL GETFLD2(NF,INFIELD,-1,TMESTMP,-1,-1,IBUF,MAXX,OK)
         IF (.NOT. OK)                     CALL XIT('SCENARIOS_INIT',-3)


         DO J=1,LAT
           DO I=1,LON
             SC_MONTH(I,J,K) = INFIELD(I,J)
           END DO
         END DO
        ENDDO


c Read January of next year
        TMESTMP = (INYEAR+1)*100 + 1
        CALL GETFLD2(NF,INFIELD,-1,TMESTMP,-1,-1,IBUF,MAXX,OK)
        IF (.NOT. OK) THEN
C         If we got an IO error at this point, it means we are past
C         the end of the input file. So we'll use the last value we have

         DO J=1,LAT
           DO I=1,LON
             SC_MONTH(I,J,13) = SC_MONTH(I,J,12)
           END DO
         END DO
  
        ELSE
         DO J=1,LAT
           DO I=1,LON
             SC_MONTH(I,J,13) = INFIELD(I,J)
           END DO
         END DO
        ENDIF

C =================================================
C  Repeating yearly cycle
C =================================================

      ELSEIF (SC_MOD.EQ.-12) THEN
C        use the first 12 values in scenarios file to create repeating yearly cycle
C

        DO K=1,12
         CALL GETFLD2(NF,INFIELD,-1,-1,-1,-1,IBUF,MAXX,OK)
         IF (.NOT. OK)                     CALL XIT('SCENARIOS_INIT',-4)

         DO J=1,LAT
           DO I=1,LON
             SC_MONTH(I,J,K) = INFIELD(I,J)
           END DO
         END DO
        ENDDO

        DO J=1,LAT
         DO I=1,LON
           SC_MONTH(I,J,0)  = SC_MONTH(I,J,12)
           SC_MONTH(I,J,13) = SC_MONTH(I,J,1)
         END DO
        END DO

C =================================================
C  Turn scenarios off
C =================================================

      ELSEIF (SC_MOD.EQ.0) THEN

        DO J=1,LAT
         DO I=1,LON
           SC_MONTH(I,J,0) = 0.
           DO K=1,12
             SC_MONTH(I,J,K) = 0.
           END DO
           SC_MONTH(I,J,13) = 0.
          END DO
        END DO


      ELSE
          CALL XIT('SCENARIOS_INIT',-5)
      ENDIF

          IF (SC_MOD.GT.0) THEN
            SC_MONTH_TIME(1,0) = FLOAT(SC_MOD/10000) - 1.0
          ELSE
            SC_MONTH_TIME(1,0) = YEAR - 1.0
          ENDIF
          SC_MONTH_TIME(2,0) = FLOAT(MMD(12))
          SC_MONTH_TIME(3,0) = 0.

          DO K=1,12
           IF (SC_MOD.GT.0) THEN
            SC_MONTH_TIME(1,k) = FLOAT(SC_MOD/10000) 
           ELSE
            SC_MONTH_TIME(1,K) = YEAR
           ENDIF
            SC_MONTH_TIME(2,K) = FLOAT(MMD(K))
            SC_MONTH_TIME(3,K) = 0.
          END DO

          IF (SC_MOD.GT.0) THEN
           SC_MONTH_TIME(1,13) = FLOAT(SC_MOD/10000) + 1.0
          ELSE
           SC_MONTH_TIME(1,13) = YEAR + 1.0
          ENDIF
          SC_MONTH_TIME(2,13) = FLOAT(MMD(1))
          SC_MONTH_TIME(3,13) = 0.


# include "fini.h"
      R_FINI_

      RETURN
      END

#endif


#ifdef coupler_cgcm

      SUBROUTINE SCENARIOS_INTERPOLATION (SC,SC_MONTH,SC_MONTH_TIME,
     +                                   SC_MOD,CYEAR,CDAY,CSEC,LON,LAT)

# include "top.h"

      INTEGER LON
      INTEGER LAT

      REAL SC(LON,LAT),SC_MONTH(LON,LAT,0:13),SC_MONTH_TIME(3,0:13)
      INTEGER SC_MOD 

      REAL CYEAR             ! Compressed time year    (... -2, -1, 0, 1, 2 ....)
      REAL CDAY              ! Compressed time day     (1, 2, 3 ...   364, 365)
      REAL CSEC              ! Compressed time second  (0, 1, 2 ...   86398, 86399)

      REAL TMP_TIME(3)       ! Temporary time array (cyear,cday,csec)
      REAL TMP_YEAR
      REAL TMP_MONTH
      REAL TMP_DAY


      R_START_
# include "start.h"  /* This contains executable statements */

       IF (SC_MOD.GT.0) THEN

        TMP_YEAR=FLOAT(SC_MOD/10000)
        TMP_MONTH=FLOAT((SC_MOD-INT(TMP_YEAR)*10000)/100)
        TMP_DAY=FLOAT(SC_MOD-INT(TMP_YEAR)*10000-INT(TMP_MONTH)*100)

        CALL  ETM2CTM(TMP_YEAR,TMP_MONTH,TMP_DAY,0.,0.,0.,
     1                   TMP_TIME(1),TMP_TIME(2),TMP_TIME(3))

       ELSE
        TMP_TIME(1)=CYEAR
        TMP_TIME(2)=CDAY
        TMP_TIME(3)=CSEC
       ENDIF


        CALL CTMINTR(SC_MONTH,SC_MONTH_TIME,14,SC,TMP_TIME,1,LON*LAT,1)


# include "fini.h"
      R_FINI_

      RETURN
      END

#endif

