#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE FLUXMOV(F,DI,DJ,FOUT)

C=======================================================================
C
C     * FLUXMOV: INSTANTANEOUS TRANSPORT OF FRESHWATER FLUX FROM 
C     *          SURFACE RUNOFF TO OCEAN POINTS.
C     *          APPLIES A SERIES OF WEIGHTED FLUX MOVES
C
C     * MODIFICATION HISTORY
C
C       JAN 20/2006   D.Y.ROBITAILLE INCLUDE CODE IN CGCM3.1
C
C       SEP 22,1999   S. TINIS PREPARE THIS VERSION FOR CGCM3 COUPLER.
C                     THIS VERSION IS ONLY DESIGNED TO WORK WITH ONE SET 
C                     OF TARGET INDICES (DI AND DJ); PREVIOUS VERSIONS 
C                     HAD TWO SETS (DI,DJ AND DPLUSI,DPLUSJ), ONE FOR THE
C                     ORIGINAL SET AND ONE FOR ADDITIONS.
C
C       DEC 08,1994   D. RAMSDEN REMOVE A POTENTIAL PROBLEM WITH CYCLIC
C                                  REDUNDANCY
C       MAY 18,1994   D. RAMSDEN
C 
C
C     * NOTES
C
C       INPUT F FLUX IN KGM/M^2/S
C       DI,DJ I,J MAPPING ARRAYS, LAND TO DRAINAGE POINTS
C
C       TAKEN OUT:
C
C       DPLUSI  I INDEX, `LAKES' AND `NEW LAND' TO OCEAN POINTS
C       DPLUSJ  J INDEX, `LAKES' AND `NEW LAND' TO OCEAN POINTS
C
C       LON,LAT   NUMBER OF LONGITUDE AND LATITUDE POINTS IN ARRAYS
C
C       OUTPUT F THE REMAPPED FLUX FIELD
C
C=======================================================================

      IMPLICIT NONE 

      INTEGER, PARAMETER :: LAT=_LAT_,LON=_LON_

      REAL  SL(LON)
      REAL  WL(LON) 
      REAL  CL(LON) 
      REAL  RADL(LON) 
      REAL  WOSSL(LON)         

      REAL  F(LON,LAT),F_IN(LON,LAT)
      REAL  DI(LON,LAT)
      REAL  DJ(LON,LAT)
      REAL  FOUT(LON,LAT)

      INTEGER LATH 

      INTEGER I,J,IA,JA


C     * FIRST GET THE GAUSSIAN WEIGHTS INTO WL (NO NEED TO NORMALIZE)

      LATH = LAT/2
      CALL GAUSSG(LATH,SL,WL,CL,RADL,WOSSL)
      CALL TRIGL(LATH,SL,WL,CL,RADL,WOSSL)

C     * MAKE TEMPORARY COPY OF INITIAL FLUX

      DO J = 1, LAT
       DO I = 1, LON
           F_IN(I,J) = F(I,J)
       END DO
      END DO


C     * INITIALIZE OUTFLOW VARIABLE

      DO J = 1, LAT
       DO I = 1, LON
           FOUT(I,J) = 0.
       END DO
      END DO

C     * NOW APPLY THE MAPPINGS, ONE AT A TIME


C     * DRAINAGE OFF LAND TO OCEAN AND LAKES

      DO J = 1, LAT 
         DO I = 1, LON-1
            IA = NINT(DI(I,J))
            JA = NINT(DJ(I,J))
            IF ((IA.NE.I).OR.(JA.NE.J)) THEN 
              FOUT(IA,JA) = FOUT(IA,JA) + F_IN(I,J)*WL(J)
              F_IN(I,J) = 0.0
            ENDIF
         END DO
      END DO

C     * DO THE AREA WEIGHTING

      DO J = 1, LAT 
         DO I = 1, LON-1
            FOUT(I,J) = FOUT(I,J)/WL(J)
         END DO
         FOUT(LON,J) = FOUT(1,J)
      END DO

      RETURN
      END
#endif
