#include "CPP_I"
#include "CPP_I_ocean"
#ifdef coupler_cgcm
# ifdef coupler_ctem

      SUBROUTINE CTEM_INIT(MONTH,CYEAR,CDAY,CSEC,GC)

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
      INTEGER START_DAYS_OF_MONTHS(12), TMESTMP1, TMESTMP2, MONTHP1,
     &DIVDAYS, MONTHL1, MID_MONTH_DAYS(12)
C
C     START DAYS OF MONTHS FOR READING IN LAND COVER AT THE START OF EVERY
C     MONTH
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
C       READ SOME TIME-INVARIANT QUANTITIES FROM CTEMs AN FILE, NF 11
C
        OPEN(NF11,FILE='CTEM_AN_FILE',FORM='UNFORMATTED')
C
C       FIRE EXTINGUSHING PROBABILITY
        CALL GETFLD2(NF11,FREXNPRB,-1,-1,NC4TO8("PEXF"),-1,IBUF,MAXX,OK)
        IF (.NOT. OK)                           CALL XIT('CTEMINIT',-1)
C
C       PROBABILITY OF FIRE DUE TO HUMAN CAUSES
        CALL GETFLD2(NF11,PROBFRHC,-1,-1,NC4TO8("PFHC"),-1,IBUF,MAXX,OK)
        IF (.NOT. OK)                           CALL XIT('CTEMMINT',-2)
C
C       SPECIFIED WETLAND FRACTION
        CALL GETFLD2(NF11,WETLFRAC,-1,-1,NC4TO8("WETF"),-1,IBUF,MAXX,OK)
        IF (.NOT. OK)                           CALL XIT('CTEMMINT',-2)
C
C       SLOPE BASED WETLAND FRACTION
        CALL GETFLD2(NF11,WETSFRAC,-1,-1,NC4TO8("WETS"),-1,IBUF,MAXX,OK)
        IF (.NOT. OK)                           CALL XIT('CTEMMINT',-2)
C
C       LIGHTNING FREQUENCY FOR THE CURRENT MONTH
        MM=MONTH
        CALL GETFLD2(NF11,LGHTNING,-1,MM,NC4TO8("LGHT"),-1,IBUF,MAXX,OK)
        IF (.NOT. OK)                           CALL XIT('CTEMINIT',-3)
C
        CLOSE(NF11)
C
C       INITIALIZE CTEM PROGNOSTIC VARIABLES
C
C       TRY TO GET A CTEM RELATED VARIABLE FROM THE COUPLER RESTART
C       FILE, NF1
        CALL GETFLD2(NF1,SOILCARB(:,:,1),-1,-1,NC4TO8("CSOC"),1,IBUF
     +               ,MAXX,CEXIST)
C
        IF ((CEXIST).AND.INITPOOL.NE.0) THEN ! CTEM VARIBLES EXIST IN  ---|
C                                              COUPLER RESTART FILE AND --|
C                                              WE INITIALIZE FROM THEM ---|
C
C         SOIL CARBON
          DO K = 2, ICP
            CALL GETFLD2(NF1,SOILCARB(:,:,K),-1,-1,NC4TO8("CSOC"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                        CALL XIT('CTEMINIT',-4)
          ENDDO

C         LITTER CARBON
          DO K = 1, ICP 
            CALL GETFLD2(NF1,LITRCARB(:,:,K),-1,-1,NC4TO8("CLTR"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                        CALL XIT('CTEMINIT',-5)
          ENDDO

C         ROOT MASS
          DO K = 1, ICC
            CALL GETFLD2(NF1,ROOTCARB(:,:,K),-1,-1,NC4TO8("CRTM"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                        CALL XIT('CTEMINIT',-6)
          ENDDO

C         STEM MASS
          DO K = 1, ICC
            CALL GETFLD2(NF1,STEMCARB(:,:,K),-1,-1,NC4TO8("CSTM"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                        CALL XIT('CTEMINIT',-7)
          ENDDO

C         GREEN LEAF MASS
          DO K = 1, ICC
            CALL GETFLD2(NF1,GLEAFCAR(:,:,K),-1,-1,NC4TO8("CGLF"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                        CALL XIT('CTEMINIT',-8)
          ENDDO


C         BROWN LEAF MASS
          DO K = 1, ICC
            CALL GETFLD2(NF1,BLEAFCAR(:,:,K),-1,-1,NC4TO8("CBLF"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                        CALL XIT('CTEMINIT',-9)
          ENDDO

C         LEAF FALL OR HARVEST LOSS
          DO K = 1, ICC
            CALL GETFLD2(NF1,FALLHARV(:,:,K),-1,-1,NC4TO8("HFHL"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-10)
          ENDDO

C         POSITIVE PHOTOSYNTHESIS DAYS
          DO K = 1, ICC
            CALL GETFLD2(NF1,POSPHOTO(:,:,K),-1,-1,NC4TO8("HPAD"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-11)
          ENDDO

C         LEAF STATUS
          DO K = 1, ICC
            CALL GETFLD2(NF1,LEAFSTAT(:,:,K),-1,-1,NC4TO8("HLST"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-12)
          ENDDO

C         GROWTH EFFICIENCY
          DO K = 1, ICC
            CALL GETFLD2(NF1,GROWTHEF(:,:,K),-1,-1,NC4TO8("HGEF"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-13)
          ENDDO

C         LAST YEAR STEM MASS
          DO K = 1, ICC
            CALL GETFLD2(NF1,LASTSTEM(:,:,K),-1,-1,NC4TO8("HCST"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-14)
          ENDDO

C         LAST YEAR ROOT MASS
          DO K = 1, ICC
            CALL GETFLD2(NF1,LASTROOT(:,:,K),-1,-1,NC4TO8("HCRT"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-15)
          ENDDO

C         THIS YEAR MAX. LAI
          DO K = 1, ICC
            CALL GETFLD2(NF1,THISYLAI(:,:,K),-1,-1,NC4TO8("HLAI"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-16)
          ENDDO

C         STEM HARVEST LOSS. NEED VALUES ONLY FOR CROP PFTs
          STEMHARV = 0.0

          DO K = 6, 7
            CALL GETFLD2(NF1,STEMHARV(:,:,K),-1,-1,NC4TO8("HSHL"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-17)
          ENDDO

C         ROOT HARVEST LOSS. NEED VALUES ONLY FOR CROP PFTs
          ROOTHARV = 0.0

          DO K = 6, 7
            CALL GETFLD2(NF1,ROOTHARV(:,:,K),-1,-1,NC4TO8("HRHL"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-18)
          ENDDO

C         COLD DAYS FOR TWO TEMPERATURES
          DO K = 1, 2
            CALL GETFLD2(NF1,TEMPCOLD(:,:,K),-1,-1,NC4TO8("HTMP"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-19)
          ENDDO

C         THICKNESSES OF SOIL LAYERS
          DO K = 1, IG
            CALL GETFLD2(NF1,DELZARRY(:,:,K),-1,-1,NC4TO8("DELZ"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-20)
          ENDDO

C         SOIL LAYER BOTTOMS
          DO K = 1, IG
            CALL GETFLD2(NF1,ZBOTARRY(:,:,K),-1,-1,NC4TO8("ZBOM"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-21)
          ENDDO


C         SAND 
          DO K = 1, IG
            CALL GETFLD2(NF1,SANDARRY(:,:,K),-1,-1,NC4TO8("SAND"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-22)
          ENDDO

C         CLAY
          DO K = 1, IG
            CALL GETFLD2(NF1,CLAYARRY(:,:,K),-1,-1,NC4TO8("CLAY"),K,IBUF
     +                  ,MAXX,OK)
            IF (.NOT. OK)                       CALL XIT('CTEMINIT',-23)
          ENDDO
          
C         SOIL DEPTH
          CALL GETFLD2(NF1,SOILDPTH(:,:),-1,-1,NC4TO8("DPTH"),0,IBUF
     +                ,MAXX,OK)
          IF (.NOT. OK)                         CALL XIT('CTEMINIT',-24)
C
        ELSE IF((.NOT. CEXIST).OR.INITPOOL.EQ.0) THEN          ! -----------|
          WRITE(6,*)' -- INITIALIZING ALL CTEM POOLS FROM ZERO --'
          WRITE(6,*)'IT APPEARS CTEM INITIALIZATION VARIABLES DO'
          WRITE(6,*)'NOT EXIST IN THE COUPLER RESTART FILE, OR'
          WRITE(6,*)'YOU HAVE EXPLICITLY REQUESTED TO INITIALIZE'
          WRITE(6,*)'POOLS FROM ZERO BY USING INITPOOL = 0.'
          WRITE(6,*)'INITPOOL = ',INITPOOL
          WRITE(6,*)' -- INITIALIZING ALL CTEM POOLS FROM ZERO --'

C         SOIL AND LITTER C POOLS
          DO K = 1, ICP
            DO I = 1, LON
              DO J = 1, LAT
                SOILCARB(I,J,K)=0.0
                LITRCARB(I,J,K)=0.0
              ENDDO
            ENDDO
          ENDDO
C         VEGETATION COMPONENT POOLS
          DO K = 1, ICC
            DO I = 1, LON
              DO J = 1, LAT
                STEMCARB(I,J,K)=0.0
                ROOTCARB(I,J,K)=0.0
                GLEAFCAR(I,J,K)=0.0

C               put some leaves on on land cells
                IF(GC(I,J).LT.-0.5)THEN   
                 IF(K.NE.6.AND.K.NE.7)THEN
                  GLEAFCAR(I,J,K)=0.01 ! put some leaves on
                 ENDIF 
                ENDIF

                BLEAFCAR(I,J,K)=0.0
                FALLHARV(I,J,K)=0.0
                POSPHOTO(I,J,K)=0.0
C
                IF(GC(I,J).LT.-0.5)THEN   
                  LEAFSTAT(I,J,K)=4.0
                  GROWTHEF(I,J,K)=100.0
                ELSE
                  LEAFSTAT(I,J,K)=0.0
                  GROWTHEF(I,J,K)=0.0
                ENDIF
C
                LASTSTEM(I,J,K)=0.0
                LASTROOT(I,J,K)=0.0
                THISYLAI(I,J,K)=0.0
                STEMHARV(I,J,K)=0.0
                ROOTHARV(I,J,K)=0.0
              ENDDO
            ENDDO
          ENDDO
C         COLD DAYS COUNTER
          DO K = 1, 2
            DO I = 1, LON
              DO J = 1, LAT
                TEMPCOLD(I,J,K)=0.0
              ENDDO
            ENDDO
          ENDDO
C
C         SOIL DEPTH, SAND, & CLAY NEED TO BE READ FROM GCMs AN FILE
C
          OPEN(NF14,FILE='AN',FORM='UNFORMATTED')
C
C         SOIL DEPTH
          CALL GETFLD2(NF14,CTEMP1,-1,-1,NC4TO8("DPTH"),-1,IBUF,MAXX,OK)
          IF (.NOT. OK)                         CALL XIT('CTEMINIT',-25)
          DO I = 1, LON
            DO J = 1, LAT
              SOILDPTH(I,J)=CTEMP1(I,J)
            ENDDO
          ENDDO
C         SAND & CLAY
          DO K = 1, 3
           CALL GETFLD2(NF14,CTEMP1,-1,-1,NC4TO8("SAND"),K,IBUF,MAXX,OK)
           IF (.NOT. OK)                        CALL XIT('CTEMINIT',-26)
           CALL GETFLD2(NF14,CTEMP2,-1,-1,NC4TO8("CLAY"),K,IBUF,MAXX,OK)
           IF (.NOT. OK)                        CALL XIT('CTEMINIT',-27)
           DO I = 1, LON
             DO J = 1, LAT
               SANDARRY(I,J,K)=CTEMP1(I,J)
               CLAYARRY(I,J,K)=CTEMP2(I,J)
             ENDDO
           ENDDO
          ENDDO
C
          CLOSE(NF14)
C         GENERATE SOIL DEPTH FOR THE THREE SOIL LAYERS USING TOTAL SOIL
C         DEPTH AND SAND. THIS IS SAME AS WHATS DONE IN INIT7 AND
C         CLASS13.
          DO I = 1, LON
            DO J = 1, LAT
              IF(SANDARRY(I,J,1).EQ.-4.OR.SOILDPTH(I,J).LE.RLIM)THEN
                 SOILDPTH(I,J)=0.0
              ELSE IF(SOILDPTH(I,J).GT.0.10.AND.
     &        (SOILDPTH(I,J)-0.10).LE.RLIM) THEN
                 SOILDPTH(I,J)=0.10
              ELSE IF(SOILDPTH(I,J).GT.0.35.AND.
     &        (SOILDPTH(I,J)-0.35).LE.RLIM) THEN
                 SOILDPTH(I,J)=0.35
              ENDIF
C
              IF(SANDARRY(I,J,1).EQ.-4)THEN
                 DELZARRY(I,J,1)=0.10
                 DELZARRY(I,J,2)=0.25
                 DELZARRY(I,J,3)=3.75
                 ZBOTARRY(I,J,1)=0.10
                 ZBOTARRY(I,J,2)=0.35
                 ZBOTARRY(I,J,3)=4.10
              ELSE IF(SOILDPTH(I,J).GT.0.35) THEN
                 DELZARRY(I,J,1)=0.10
                 DELZARRY(I,J,2)=0.25
                 DELZARRY(I,J,3)=MIN(SOILDPTH(I,J)-0.35,3.75)
                 ZBOTARRY(I,J,1)=0.10
                 ZBOTARRY(I,J,2)=0.35
                 ZBOTARRY(I,J,3)=MIN(SOILDPTH(I,J),4.10)
              ELSE IF(SOILDPTH(I,J).LE.0.35 .AND.
     1              SOILDPTH(I,J).GT.0.10) THEN
                 DELZARRY(I,J,1)=0.10
                 DELZARRY(I,J,2)=SOILDPTH(I,J)-0.10
                 DELZARRY(I,J,3)=0.0
                 ZBOTARRY(I,J,1)=0.10
                 ZBOTARRY(I,J,2)=SOILDPTH(I,J)
                 ZBOTARRY(I,J,3)=0.35
              ELSE IF(SOILDPTH(I,J).LE.0.10 .AND.
     1              SOILDPTH(I,J).GT.0.0) THEN

                 DELZARRY(I,J,1)=SOILDPTH(I,J)
                 DELZARRY(I,J,2)=0.0
                 DELZARRY(I,J,3)=0.0
                 ZBOTARRY(I,J,1)=SOILDPTH(I,J)
                 ZBOTARRY(I,J,2)=0.10
                 ZBOTARRY(I,J,3)=0.35
              ELSE
                 DELZARRY(I,J,1)=0.0
                 DELZARRY(I,J,2)=0.0
                 DELZARRY(I,J,3)=0.0
                 ZBOTARRY(I,J,1)=0.0
                 ZBOTARRY(I,J,2)=0.10
                 ZBOTARRY(I,J,3)=0.35
              ENDIF
            ENDDO
          ENDDO
C
        ELSE IF((.NOT. CEXIST).AND.INITPOOL.NE.0) THEN          ! -----------|

          WRITE(6,*)' -- CAN"T INITIALIZE CTEM POOLS AS REQUESTED --'    
          WRITE(6,*)'IT APPEARS CTEM INITIALIZATION VARIABLES DO'
          WRITE(6,*)'NOT EXIST IN THE COUPLER RESTART FILE, AND'
          WRITE(6,*)'YOU HAVE NOT EXPLICITLY REQUESTED TO INITIALIZE'
          WRITE(6,*)'POOLS FROM ZERO BY USING INITPOOL = 0.'
          WRITE(6,*)'INITPOOL = ',INITPOOL
          WRITE(6,*)' -- CAN"T INITIALIZE CTEM POOLS AS REQUESTED --'    
          CALL XIT('CTEMINIT',-28)
C
        ENDIF  ! IF ONE OF THE CTEM VARIABLES IS AVAILABLE IN RESTART FILE  ---|
C
C
C       NOW THAT CTEM POOLS HAVE BEEN INITIALIZED FROM RESTART FILE OR 
C       FROM ZERO, WE NOW NEED THE LAND COVER. GET LAND COVER AT THE START
C       OF EVERY MONTH. WE GET TWO MONTHLY VALUES DEPENDING ON WHERE WE
C       ARE IN A MONTH - BEFORE OR AFTER THE 15th.
C
#ifndef cpl_allow_mid_month_rs
        IF( CDAY.EQ.START_DAYS_OF_MONTHS(1).OR.    ! IF START OF A MONTH
     &      CDAY.EQ.START_DAYS_OF_MONTHS(2).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(3).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(4).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(5).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(6).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(7).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(8).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(9).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(10).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(11).OR.
     &      CDAY.EQ.START_DAYS_OF_MONTHS(12) ) THEN
#endif

            IF(LNDCVRMOD.EQ.12345)THEN
               LNDCVRYR2 = CYEAR + LNDCVR_OFFSET ! YEAR FOR WHICH WE WANT TO GET THE LAND COVER
C
               MONTHL1 = MONTH - 1
               IF (MONTHL1.NE.0)THEN
                 TMESTMP1 = LNDCVRYR2*100 + MONTH - 1
                 C_CLIM_TIME(1,1)=LNDCVRYR2 
                 C_CLIM_TIME(2,1)=MID_MONTH_DAYS(MONTH-1)
                 C_CLIM_TIME(3,1)=0.0
               ELSE IF( MONTHL1.EQ.0)THEN
                 TMESTMP1 = (LNDCVRYR2-1)*100 + 12 ! DECEMBER OF LAST YEAR
                 C_CLIM_TIME(1,1)=LNDCVRYR2-1 
                 C_CLIM_TIME(2,1)=MID_MONTH_DAYS(12)
                 C_CLIM_TIME(3,1)=0.0
               ENDIF
               TMESTMP2 = LNDCVRYR2*100 + MONTH 
               C_CLIM_TIME(1,2)=LNDCVRYR2
               C_CLIM_TIME(2,2)=MID_MONTH_DAYS(MONTH)
               C_CLIM_TIME(3,2)=0.0
            ELSE
C              GET LAND COVER FOR THE PARTICULAR YEAR, LNDCVRMOD. SINCE LAND
C              COVER DATA ARE AT MONTHLY RESOLUTION WE GET THE VALUES FOR THE
C              1st OF JULY FOR THIS YEAR
C
               LNDCVRYR2 = LNDCVRMOD 
C
C              ALSO BOTH TIME STAMPS ARE SAME BECAUSE WHEN RUNNING CTEM FOR A
C              GIVEN YEAR OVER AND OVER AGAIN WE DON'T WANT ANY LAND USE CHANGE
C              TO BE HAPPENING
C
               TMESTMP1 = LNDCVRYR2*100 + 7   ! 7 FOR JULY
               TMESTMP2 = LNDCVRYR2*100 + 7   
C
C              HOWEVER, FOR INTERPOLATION USING WARREN'S SUBROUTINE I DO NEED 
C              C_CLIM_TIME SO LETS SET THEM AS THE START AND END OF THE GIVEN
C              YEAR
C          
               C_CLIM_TIME(1,1)=LNDCVRYR2
               C_CLIM_TIME(2,1)=1.0
               C_CLIM_TIME(3,1)=0.0
C
               C_CLIM_TIME(1,2)=LNDCVRYR2+1
               C_CLIM_TIME(2,2)=1.0
               C_CLIM_TIME(3,2)=0.0

            ENDIF
C
C           IF ANY TIME STAMP IS GREATER THAN 210012 THAN SET IT TO
C           210012 SO THAT AFTER 1st DECEMBER, 2100 THE LAND COVER
C           DOESN'T CHANGE.
C
            IF(TMESTMP1.GT.210012)THEN
              TMESTMP1 = 210012
            ENDIF
            IF(TMESTMP2.GT.210012)THEN
              TMESTMP2 = 210012
            ENDIF
C
C           IF ANY TIME STAMP IS LESS THAN 185001 THEN SET IT TO
C           185001 SO THAT BEFORE 1st JANUARY, 1850 THE LAND COVER USED
C           IS THAT OF 1850
C
            IF(TMESTMP1.LT.185001)THEN
              TMESTMP1 = 185001
            ENDIF
            IF(TMESTMP2.LT.185001)THEN
              TMESTMP2 = 185001
            ENDIF
C
C           EXTRACT LAND COVER DATA FOR THE 1st DAY OF THIS AND THE 
C           NEXT MONTH 
C
            OPEN(NF13,FILE='LNDCVR18502100',FORM='UNFORMATTED')
            DO K = 1, ICC
               CALL GETFLD2(NF13,CTEMP1,-1,TMESTMP1,NC4TO8("FRAC"),K,
     &                      IBUF,MAXX,OK)
               IF (.NOT. OK)                   CALL XIT('CTEMINIT',-29)
               DO I = 1, LON
                 DO J = 1, LAT
                   PREFRAC(I,J,K)=CTEMP1(I,J) ! START OF THIS MONTH VALUES
                 ENDDO
               ENDDO
            ENDDO

C
            IF(LNDCVRMOD.EQ.12345.AND.TMESTMP1.NE.TMESTMP2)THEN
             DO K = 1, ICC
               CALL GETFLD2(NF13,CTEMP1,-1,TMESTMP2,NC4TO8("FRAC"),K,
     &                      IBUF,MAXX,OK)
               IF (.NOT. OK)                   CALL XIT('CTEMINIT',-30)
               DO I = 1, LON
                 DO J = 1, LAT
                   NEWFRAC(I,J,K)=CTEMP1(I,J) ! START OF NEXT MONTH VALUES
                 ENDDO
               ENDDO
             ENDDO
            ELSE
             NEWFRAC(:,:,:)=PREFRAC(:,:,:)
            ENDIF

            CLOSE(NF13)

C
C          NOW THAT WE HAVE NEW AND PERVIOUS LAND COVER WE FIND THE LAND 
C          COVER FOR THE GIVEN DAY WHICH WE CALL CURFRAC (THIS IS INFACT 
C          LAND COVER AT THE START OF THE DAY). PLUS WE ALSO FIND LAND 
C          COVER FOR THE END OF THIS DAY/BEGINNING OF NEXT DAY FOR USE 
C          THE LAND USE CHANGE SUBROUTINE. 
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

           ENDDO ! K = 1, ICC
C
#ifndef cpl_allow_mid_month_rs
        ENDIF ! IF START OF ANY MONTH
#endif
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
C       NOW THAT CTEM HAS BEEN INITIALIZED (FROM RESTART FILE WITH SOME
C       SPUN-UP POOLS OR ZERO,  CONVERT BIOMASS TO STRUCTURAL
C       ATTRIBUTES FOR USE BY CLASS. BUT ALL CTEM SUBROUTINES ARE
C       WRITTEN IN VECTOR (AND NOT ARRAY) FORM, SO WE NEED TO DO GATHER
C       BEFORE USING ANY OF THE CTEM SUBROUTINES AND THEN DO SCATTER
C       AFTER THAT. THE BASIS OF GATHER/SCATTER OPERATION IS THE LAND
C       MASK, OF COURSE, SINCE CTEM OPERATES ONLY OVER LAND.
C
C       GATHER
C        
        CCOUNT=0
        DO I = 1, LON
          DO J = 1, LAT
            IF(GC(I,J).LT.-0.5)THEN   ! IF LAND
              CCOUNT = CCOUNT + 1
              VGBIOMAS(CCOUNT)=0.0 ! GRID AVERAGED VEGETATION BIOMASS,
              GAVGLTMS(CCOUNT)=0.0 ! LITTER MASS, AND
              GAVGSCMS(CCOUNT)=0.0 ! SOIL C MASS.
            ENDIF
          ENDDO
        ENDDO
C

C       WGL March 19/09 Print land cell count

        WRITE(6,*)'CCOUNT : # LAND POINTS =  ',CCOUNT
C
        CCOUNT=0
        DO I = 1, LON
          DO J = 1, LAT
            IF(GC(I,J).LT.-0.5)THEN   ! IF LAND
              CCOUNT = CCOUNT + 1

              DO K = 1, ICC
                STEMMASS(CCOUNT,K)=STEMCARB(I,J,K)
                ROOTMASS(CCOUNT,K)=ROOTCARB(I,J,K)
                GLEAFMAS(CCOUNT,K)=GLEAFCAR(I,J,K)
                BLEAFMAS(CCOUNT,K)=BLEAFCAR(I,J,K)
                FLHRLOSS(CCOUNT,K)=FALLHARV(I,J,K)
                PANDAYS(CCOUNT,K) =NINT(POSPHOTO(I,J,K))
                LFSTATUS(CCOUNT,K)=NINT(LEAFSTAT(I,J,K))
                GRWTHEFF(CCOUNT,K)=GROWTHEF(I,J,K)
                LYSTMMAS(CCOUNT,K)=LASTSTEM(I,J,K)
                LYROTMAS(CCOUNT,K)=LASTROOT(I,J,K)
                TYMAXLAI(CCOUNT,K)=THISYLAI(I,J,K)
                STMHRLOS(CCOUNT,K)=STEMHARV(I,J,K)
                ROTHRLOS(CCOUNT,K)=ROOTHARV(I,J,K)
                FCANCMX(CCOUNT,K) =CURFRAC(I,J,K)
                TODFRAC(CCOUNT,K) =NXTFRAC(I,J,K)
C
C               PFCANCMX & NFCANCMX ARE NO LONGER BEING USED BECAUSE
C               LAND COVER IS NOW INTERPOLATED IN THE COUPLER AND NOT
C               IN CTEM's LAND USE SUBROUTINE
C
C               PFCANCMX(CCOUNT,K)=PREFRAC(I,J,K)
C               NFCANCMX(CCOUNT,K)=NEWFRAC(I,J,K)
                PFCANCMX(CCOUNT,K)=0.0
                NFCANCMX(CCOUNT,K)=0.0
C
                VGBIOMAS(CCOUNT)=VGBIOMAS(CCOUNT)+
     &                (FCANCMX(CCOUNT,K)*(GLEAFMAS(CCOUNT,K)+
     &                 STEMMASS(CCOUNT,K)+ROOTMASS(CCOUNT,K)+
     &                 BLEAFMAS(CCOUNT,K)))
              ENDDO

              FRACSUM = 0.0
              DO K = 1, ICC
                SOILCMAS(CCOUNT,K)=SOILCARB(I,J,K)
                LITRMASS(CCOUNT,K)=LITRCARB(I,J,K)
                GAVGLTMS(CCOUNT)=GAVGLTMS(CCOUNT)+
     &                           (FCANCMX(CCOUNT,K)*LITRMASS(CCOUNT,K))
                GAVGSCMS(CCOUNT)=GAVGSCMS(CCOUNT)+
     &                           (FCANCMX(CCOUNT,K)*SOILCMAS(CCOUNT,K))
                FRACSUM = FRACSUM + FCANCMX(CCOUNT,K)
              ENDDO
              BAREFRAC = 1.0 - FRACSUM
              SOILCMAS(CCOUNT,ICP)=SOILCARB(I,J,ICP)
              LITRMASS(CCOUNT,ICP)=LITRCARB(I,J,ICP)
              GAVGLTMS(CCOUNT)=GAVGLTMS(CCOUNT)+
     &                           (BAREFRAC*LITRMASS(CCOUNT,ICP)) 
              GAVGSCMS(CCOUNT)=GAVGSCMS(CCOUNT)+
     &                           (BAREFRAC*SOILCMAS(CCOUNT,ICP)) 

              DO K = 1, IG
                ZBOTW(CCOUNT,K)=ZBOTARRY(I,J,K)
                DELZW(CCOUNT,K)=DELZARRY(I,J,K)
                SAND(CCOUNT,K) =SANDARRY(I,J,K)
                ISAND(CCOUNT,K) =NINT(SANDARRY(I,J,K))
                CLAY(CCOUNT,K) =CLAYARRY(I,J,K)
              ENDDO

              DO K = 1, 2
                COLDDAYS(CCOUNT,K)=NINT(TEMPCOLD(I,J,K))
              ENDDO
C
              WETFRAC (CCOUNT)=WETLFRAC(I,J)
              WETFRAC_S (CCOUNT)=WETSFRAC(I,J)
              PRBFRHUC(CCOUNT)=PROBFRHC(I,J)
              EXTNPROB(CCOUNT)=FREXNPRB(I,J)

C             testline ------------------------\
C             SWITCH OFF FIRE FOR NOW
              DOFIRE=.FALSE.
C             SET POPULATION DENSITY TO ZERO BUT EVENTUALLY THIS NEEDS
C             TO BE READ IN
              POPDIN(CCOUNT)=0.0
C             testline ------------------------/
C
              LIGHTNG(CCOUNT) =LGHTNING(I,J)
              DPTHSOIL(CCOUNT)=SOILDPTH(I,J)

            ENDIF
          ENDDO
        ENDDO
C
        ILG=CCOUNT
        IL1=1
        IL2=ILG
        NOL2PFTS(1)=2 ! NUMBER OF LEVEL 2 PFTs
        NOL2PFTS(2)=3
        NOL2PFTS(3)=2
        NOL2PFTS(4)=2
        L2MAX=MAX(NOL2PFTS(1),NOL2PFTS(2),NOL2PFTS(3),NOL2PFTS(4))
        CTMDELTAT=1.0 ! CTEM TIME STEP, 1 DAY
        STDALN=0 ! OPERATION IN GCM MODE 
C
C       CONVERT BIOMASS TO STRUTURAL ATTRIBUTES
C
         CALL       BIO2STR( GLEAFMAS, BLEAFMAS, STEMMASS, ROOTMASS,
     1                            ICC,      ILG,      IL1,      IL2,
     2                             IG,       IC,  FCANCMX,    ZBOTW,
     3                          DELZW, NOL2PFTS,    L2MAX, DPTHSOIL,
C    4--------------- INPUTS ABOVE THIS LINE, OUTPUTS BELOW --------
     5                          AILCG,    AILCB,     AILC,    ZOLNC,
     6                          RMATC, RMATCTEM,     SLAI,  BMASVEG,
     7                       CMASVEGC,  VEGHGHT, ROOTDPTH,   ALVISC,
     8                         ALNIRC,     PAIC,    SLAIC)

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
C       CALCULATE THE GAUSSIAN LATITUDES FOR ALL GRID CELLS FOR USE BY
C       CTEM
C
        K1=LAT/2
        CALL GAUSS(K1,RACP,PG,SIA,RAD,PGSSIN2)
        CCOUNT=0
        DO I = 1, LON
          DO J = 1, LAT
            IF(GC(I,J).LT.-0.5)THEN
              CCOUNT = CCOUNT+1
              IF(J.LE.(LAT/2))THEN
                RADJ(CCOUNT)=-1.0*((PI1/2.0)-RAD(J))
              ELSE
                K2 = LAT+1-J
                RADJ(CCOUNT)=1.0*((PI1/2.0)-RAD(K2))
              ENDIF
            ENDIF
          ENDDO
        ENDDO
C
C       PUT ALL VARIABLES THAT NEED TO BE PASSED TO THE ATMOSPHERE FOR
C       USE BY CLASS INTO OUR USUAL ARRAY (LON x LAT) FORM, I.E. SCATTER
C       AFTER INITIALIZING THEM TO ZERO
C
        FCANMXARY(:,:,:)=0.0
        ZOLNCARY (:,:,:)=0.0
        AILCARY  (:,:,:)=0.0
        CMASVGARY(:,:,:)=0.0
        ALVISCARY(:,:,:)=0.0
        ALNIRCARY(:,:,:)=0.0
        PAICARY(:,:,:)=0.0
        SLAICARY(:,:,:)=0.0
        AILCGARY (:,:,:)=0.0
        SLAIARY  (:,:,:)=0.0
        RMATCARY  (:,:,:,:)=0.0
        RMATCTMARY(:,:,:,:)=0.0

        CCOUNT=0
        DO I = 1, LON
          DO J = 1, LAT
            IF(GC(I,J).LT.-0.5)THEN
C
              CCOUNT=CCOUNT+1

              DO K = 1, IC
C               FCANMX - CURRENT FRACTIONAL COVEAGES OF 4 CLASS PFTs
                FCANMXARY(I,J,K)=FCANMX(CCOUNT,K) 
C               ROUGHNESS LENGTH
                ZOLNCARY(I,J,K)=ZOLNC(CCOUNT,K)
C               LEAF AREA INDEX FOR CLASS 4 PFTs
                AILCARY(I,J,K)=AILC(CCOUNT,K)
C               CANOPY MASS FOR CLASS 4 PFTs
                CMASVGARY(I,J,K)=CMASVEGC(CCOUNT,K)
C               VISIBLE ALBEDO FOR CLASS 4 PFTs
                ALVISCARY(I,J,K)=ALVISC(CCOUNT,K)
C               NIR ALBEDO FOR CLASS 4 PFTs
                ALNIRCARY(I,J,K)=ALNIRC(CCOUNT,K)
C               PLANT AREA INDEX FOR CLASS 4 PFTs
                PAICARY(I,J,K)=PAIC(CCOUNT,K)
C               STORAGE LAI FOR CLASS 4 PFTs
                SLAICARY(I,J,K)=SLAIC(CCOUNT,K)
C               FRACTION OF ROOTS IN EACH SOIL LAYER FOR EACH CLASS PFT                
                DO M = 1, IG
                  RMATCARY(I,J,K,M)=RMATC(CCOUNT,K,M)
                ENDDO
              ENDDO
C 
              DO K = IC+1, IC+1
                FCANMXARY(I,J,K)=0.0
                ALVISCARY(I,J,K)=0.0
                ALNIRCARY(I,J,K)=0.0
              ENDDO 
C
              DO K = 1, ICC
C               GREEN LEAF AREA INDEX FOR CTEM's 9 PFTs
                AILCGARY(I,J,K)=AILCG(CCOUNT,K)
C               STORAGE LAI FOR CTEM's 9 PFTs
                SLAIARY(I,J,K)=SLAI(CCOUNT,K)
C               FRACTION OF ROOTS IN EACH SOIL LAYER FOR EACH CTEM PFT                
                DO M = 1, IG
                  RMATCTMARY(I,J,K,M)=RMATCTEM(CCOUNT,K,M)
                ENDDO
              ENDDO
C
            ENDIF
          ENDDO
        ENDDO


c       ailcmin
c       ailcmax
        PHTSYNON = 1
        DYNVEGON = 1
        LNDUSEON = 1
        SPINFAST = 1  ! DEFAULT VALUE = 1. USE HIGHER VALUES FOR FASTER
C                     ! SPIN UP OF SOIL C POOL 
C
C       INITIALIZE CTEM OUTPUT ARRAYS
C
        CVEGARY(:,:)=0.0
        CDEBARY(:,:)=0.0
        CHUMARY(:,:)=0.0
        CLAIARY(:,:)=0.0
        CFNPARY(:,:)=0.0
        CFNEARY(:,:)=0.0
        CFHRARY(:,:)=0.0
        CFARARY(:,:)=0.0
        CFSRARY(:,:)=0.0
        CFGPARY(:,:)=0.0
        CFNBARY(:,:)=0.0
        CFFVARY(:,:)=0.0
        CFFDARY(:,:)=0.0
        CFLCARY(:,:)=0.0
        CFLLARY(:,:)=0.0
        CFLSARY(:,:)=0.0
        CBRNARY(:,:)=0.0
        CFSCARY(:,:)=0.0
        CFHTARY(:,:)=0.0
        CFLTARY(:,:)=0.0
        CFLRARY(:,:)=0.0
        
        CFRGARY(:,:)=0.0
        CFRMARY(:,:)=0.0
        CVGLARY(:,:)=0.0
        CVGSARY(:,:)=0.0
        CVGRARY(:,:)=0.0
        CFNLARY(:,:)=0.0
        CFNRARY(:,:)=0.0
        CFNSARY(:,:)=0.0

      ELSE   ! IF CTEMMOD.NE.1
        PHTSYNON = 0
        DYNVEGON = 0
        LNDUSEON = 0
      ENDIF  ! IF CTEMMOD.EQ.1 


# include "fini.h"
      R_FINI_

      RETURN
      END

# endif
#endif

