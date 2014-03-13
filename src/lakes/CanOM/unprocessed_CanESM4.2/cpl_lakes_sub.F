#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE LAKES_SUB(RES,RES_LAKES,CDAY,NLAKES,LAKESI,LAKESJ,
     +                     BEG,GC,GT,SIC,ICEMOD,DT)

C=======================================================================
C
C     * LAKES: COMPUTES THERMODYNAMIC ICE FORMATION ON INLAND LAKES 
C     *        POINTS (CHANGES GC AS REQUIRED).
C
C=======================================================================

      IMPLICIT NONE

      INTEGER   LON,LAT
      PARAMETER (LON=_LON_)
      PARAMETER (LAT=_LAT_) 

      REAL BEG  (LON,LAT)
      REAL GT   (LON,LAT)
      REAL SIC  (LON,LAT)

      REAL GC   (LON,LAT)

      REAL RES  (LON,LAT)
      REAL RES_LAKES (LON,LAT)
 
      INTEGER NLAKES
      INTEGER LAKESI(100)
      INTEGER LAKESJ(100)

      REAL CP
      REAL CPW
      REAL DEP
      REAL DT
      REAL GTFSW
      REAL GTMSI
      REAL DM
      REAL AGT

      REAL HF
      REAL DNI
      REAL DNSW
      REAL SICMIN

      INTEGER ICEMOD
      INTEGER I, J, ILAND

      REAL CDAY              ! Compressed time day     (1, 2, 3 ...   364, 365)

C =====================================================================
     
      DATA      CPW,  DEP,   GTFSW,   GTMSI/
     1      4.09E+3,  50.,  271.20,  273.06/

      DATA        HF,   DNI,   DNSW, SICMIN/
     1       3.33E+5,  913.,  1025.,   45.0/


C     * COMPUTE THE TOTAL HEAT CAPACITY OF AN UPPER LAYER CELL

      CP = DNSW*DEP*CPW

 
C     * CLEAR A WORKSPACE ARRAY FOR TEMPORARY STORAGE OF RESIDUALS

      DO J = 1, LAT
         DO I = 1, LON
            RES_LAKES(I,J) = 0.0
         END DO
      END DO

C     * ONLY DO LAKE POINTS

      DO ILAND = 1, NLAKES
         I = LAKESI(ILAND)
         J = LAKESJ(ILAND)

        IF (ABS(GC(I,J)) .LT. 0.5) THEN

           AGT = GT(I,J)                                   ! save temperature
           GT(I,J) = GT(I,J) + (BEG(I,J)+RES(I,J))*DT/CP

C     * IF GT IS LESS THAN GTFSW THEN PRODUCE ICE

           IF (ICEMOD .GT. 0) THEN
              IF (GT(I,J) .LT. GTFSW) THEN
                 SIC(I,J) = SIC(I,J)+CP*(GTFSW-GT(I,J))/HF
                 GT(I,J) = GTFSW

C     * IF THE AMOUNT OF ICE IS GREATER THAN THE MINIMUM THEN THE
C     * GROUND COVER IS CHANGED TO THE SEA ICE VALUE (GC=1).

                 IF (SIC(I,J) .GT. SICMIN) THEN
                    GC(I,J) = 1.0
                    WRITE(6,6030) SIC(I,J),I,J,INT(CDAY)
                    WRITE(6,6040) GT(I,J),AGT,BEG(I,J),RES(I,J)
                 END IF
              END IF

C     * IF THE TEMPERATURE IS GREATER THAN THE MELTING TEMPERATURE
C     * OF PURE ICE THEN ANY ICE PRESENT MUST BE MELTED AND THE
C     * SEA TEMPERATURE IS ADJUSTED ACCORDINGLY.

              IF (GT(I,J) .GT. GTMSI) THEN
                 IF (SIC(I,J) .GT. 0.0) THEN
                    DM = CP*(GT(I,J)-GTMSI)/HF
                    IF (DM .LT. SIC(I,J)) THEN
                       SIC(I,J) = SIC(I,J)-DM
                       GT(I,J) = GTMSI
                    ELSE
                       GT(I,J) = GT(I,J)-HF*SIC(I,J)/CP
                       SIC(I,J) = 0.0
                    END IF
                 END IF
              END IF
           ELSE
              IF (GT(I,J) .LT. GTFSW) GT(I,J) = GTFSW
           END IF

        END IF

        RES_LAKES(I,J) = RES(I,J)

      END DO 

C     * COMPUTE THE WRAPAROUND BEFORE RETURNING VALUES TO THE COUPLER

      DO J = 1, LAT
         RES_LAKES(LON,J) = RES_LAKES(1,J)
         GC(LON,J)  = GC(1,J)
         GT(LON,J)  = GT(1,J)
         SIC(LON,J) = SIC(1,J)
      END DO
         

C---------------------------------------------------------------------

 6030 FORMAT(1H0,F9.4,' KG OF SEA ICE FORMED AT I=',I5,' J=',I5,
     1       ' ON DAY',I5)
 6040 FORMAT(1H0,'GT+,GT,BEG,RES',4F9.3)

      RETURN
      END
#endif

