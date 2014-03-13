#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE NLCAVS
C
C     * OCT 8/1996 G.FLATO. - INITIAL VERSION
C     * MAY 4/1999 G.FLATO. - ADD SICN TO STATE COMMON BLOCK
C
C     * UPDATES PREVIOUS FREE DRIFT SOLUTION TO INCLUDE ICE INTERACTION
C     * ASSUMING A 'CAVITATING FLUID' RHEOLOGY (I.E. RESISTANCE TO 
C     * CONVERGENCE VIA A PRESSURE TERM, BUT NO RESISTANCE TO SHEAR
C     * OR DIVERGENCE). ITERATIVE SOLUTION AS DESCRIBED IN FLATO AND
C     * HIBLER (J.PHYS.OCEANOGR.,22(6):626-651, 1992).
C
C---------------------------------------------------------------------
C
C     * DICTIONARY OF VARIABLES AND PARAMETERS
C
C     *--  ARRAYS
C     PRESS   TWO-DIMENSIONAL INTERNAL ICE PRESSURE (N M-1)
C     RAD     LATITUDE OF GAUSSIAN GRID (TRACER) POINTS (RADIANS)
C     RADP    LATITUDE OF VECTOR GRID POINTS (RADIANS)
C     UMASK   ZONAL VECTOR MASK FOR DYNAMIC CALCULATIONS
C     VMASK   MERIDIONAL VECTOR MASK FOR DYNAMIC CALCULATIONS
C     UICE    ZONAL ICE VELOCITY (M S-1)
C     VICE    MERIDIONAL ICE VELOCITY (M S-1)
C     UP      VALUE OF UICE FROM PREVIOUS ITERATION (M S-1)
C     VP      VALUE OF VICE FROM PREVIOUS ITERATION (M S-1)
C     WT      GAUSSIAN WEIGHT
C
C     *--  PARAMETERS
C     LON     NUMBER OF EAST-WEST GRID POINTS + 1
C     LX      NUMBER OF EAST-WEST GRID POINTS
C     LY      NUMBER OF NORTH-SOUTH GRID POINTS
C
C---------------------------------------------------------------------
C
C     * DIMENSION ARRAYS
C
      PARAMETER(LY=_LAT_,LON=_LON_,LX=LON-1)

      COMMON/MASKS/ GC(LON,LY),HMASK(LON,LY),
     1              UMASK(LON,LY),VMASK(LON,LY)
      COMMON/STATE/ SIC(LON,LY),SNO(LON,LY),UICE(LON,LY),VICE(LON,LY),
     1              PRESS(LON,LY), SICN(LON,LY)
      COMMON/IGFORCE/ TAUX(LON,LY),TAUY(LON,LY),
     1                OCX(LON,LY),OCY(LON,LY)
      COMMON/GRID/ WT(LY),RAD(LY),RADP(LY-1),FCOR(LY),DX(LY),DXP(LY-1),
     1             DY(LY),DYP(LY-1)
      COMMON/CONSTS/ DNI,DNSW,SICMIN,PI,CDWAT,TAWAT,SINTW,COSTW,
     1               PSTAR,CSTRG,KLOOP,NSPD,NDAYS,REARTH
      COMMON/ICEWORK/ PMAX(LON,LY),H(LON,LY),A(LON,LY),UOLD(LON,LY),
     1                VOLD(LON,LY),ALPHAX(LON,LY),ALPHAY(LON,LY),
     2                BETAX(LON,LY),BETAY(LON,LY),XX(LON,LY),YY(LON,LY),
     3                UBAR(LON,LY),VBAR(LON,LY),UATV(LON,LY),
     4                VATU(LON,LY),DWATX(LON,LY),DWATY(LON,LY),
     5                UP(LON,LY),VP(LON,LY)
C
C---------------------------------------------------------------------
C
C     * SPECIFY SOME LOCAL PARAMETERS
C
      NMAX = 500     ! MAXIMUM NUMBER OF ITERATIONS
C     TOL  = 0.0005  ! TOLERANCE TO BE MET IN ITERATION (M S-1)
      TOL  = 0.00005
C
C---------------------------------------------------------------------
C
C     * START LOOP OVER ITERATION
C
      DO KK=1,NMAX
C
C     *-- SAVE PREVIOUS VALUES OF ICE VELOCITY
         DO J=1,LY
            DO I=1,LON
               UP(I,J)=UICE(I,J)*UMASK(I,J)
               VP(I,J)=VICE(I,J)*VMASK(I,J)
            ENDDO
         ENDDO
C
C     *-- LOOP OVER ENTIRE GRID APPLYING ITERATIVE VELOCITY CORRECTIONS
C
         DO J=2,LY
            JJ=J
            IF(JJ.GT.LY-1) JJ=LY-1
C
C     *----  DO EXTRA ITERATIONS NEAR POLE TO SPEED OVERALL CONVERGENCE
            KKPOLE=1
            IF(J.EQ.LY) KKPOLE=24
            IF(J.EQ.LY-1) KKPOLE=12
            IF(J.EQ.LY-2) KKPOLE=6
            IF(J.EQ.LY-3) KKPOLE=3


            DO KKIT=1,KKPOLE
C
               DO I=2,LON
C
C     *----  TEST IF AN ICE-COVERED POINT, IF NOT, GO ON TO NEXT ONE
C
C     *NOTE: THIS WILL SCREW UP VECTORIZATION AND PARALLELIZATION, BUT
C     *      SAVES A LOT OF OTHERWISE WASTED COMPUTATION -- SHOULD 
C     *      EVALUATE WHETHER THIS IS A GOOD IDEA OR NOT.
C
                  IF(SIC(I,J).GE.SICMIN. AND .HMASK(I,J).GT.0.5) THEN
C
C     *----  COMPUTE DIVERGENCE
                     DIV=(UICE(I,J-1)-UICE(I-1,J-1))/DX(J)+
     1                   (VICE(I-1,J)*COS(RADP(JJ))-
     2                   VICE(I-1,J-1)*COS(RADP(J-1)))/DY(J)/
     3                   COS(RAD(J))
C
C     *----  COMPUTE PRESSURE INCREMENT
C
C     *NOTE: SWT DEC 29/1998: ADDED SEPARATE CALCULATION AND CHECK OF
C     *      THE DEMOMINATOR TO ALLOW PROCESSING OF SINGLE CELL LAKES
C
                     DELP=0.

                     DENOM=((UMASK(I-1,J-1)/ALPHAX(I-1,J-1)
     1                     + UMASK(I,J-1)/ALPHAX(I,J-1))/DX(J)**2
     2                     + (VMASK(I-1,J)*COS(RADP(JJ))/ALPHAY(I-1,JJ)/
     3                     DYP(JJ)+ VMASK(I-1,J-1)*COS(RADP(J-1))
     4                   /ALPHAY(I-1,J-1)/DYP(J-1))/DY(J)/COS(RAD(J)))

                     IF (DIV .EQ. 0. .AND. DENOM .EQ. 0.) THEN
                        DELP1 = 0.
                     ELSE IF (DENOM .EQ. 0.) THEN
                        CALL                           XIT ('NLCAVS',-1)
                     ELSE
                        DELP1=-DIV/DENOM
                     ENDIF
C
C
C     *----  APPLY CAVITATING FLUID CONDITIONS TO PRESSURE INCREMENT
                     IF(DIV.LE.0.) DELP=DELP1
                     PDIFF=PMAX(I,J)-(PRESS(I,J)+DELP)
                     IF(PDIFF.LT.0.) THEN
                        DELP=PMAX(I,J)-PRESS(I,J)
                     ENDIF
                     IF(DIV.GT.0. .AND. PRESS(I,J).LE.0.) THEN
                        DELP=0.
                     ENDIF
                     IF(DIV.GT.0. .AND. PRESS(I,J).GT.0.) THEN
                        DELP=MAX(DELP1,-PRESS(I,J))
                     ENDIF
                     PRESS(I,J)=PRESS(I,J)+DELP
C
C     *----  CALCULATE AND APPLY CORRESPONDING VELOCITY INCREMENTS
                     DU1=-DELP/ALPHAX(I-1,J-1)/DX(J)
                     DU2=DELP/ALPHAX(I,J-1)/DX(J)
                     DV1=-DELP/ALPHAY(I-1,J-1)/DYP(J-1)
                     DV2=DELP/ALPHAY(I-1,JJ)/DYP(JJ)
                     UICE(I-1,J-1)=(UICE(I-1,J-1)+DU1)*UMASK(I-1,J-1)
                     UICE(I,J-1)=(UICE(I,J-1)+DU2)*UMASK(I,J-1)
                     VICE(I-1,J-1)=(VICE(I-1,J-1)+DV1)*VMASK(I-1,J-1)
                     VICE(I-1,J)=(VICE(I-1,J)+DV2)*VMASK(I-1,J)
                  ENDIF
               ENDDO
C
C     *----  UPDATE COLUMN 1 ENFORCING PERIODICITY
               UICE(1,J)=UICE(LON,J)*UMASK(1,J)
               VICE(LON,J)=VICE(1,J)*VMASK(1,J)
               PRESS(1,J)=PRESS(LON,J)*HMASK(1,J)
            ENDDO
         ENDDO

C
C     *-- TEST FOR CONVERGENCE AND REITERATE IF NEEDED
C
         ERRU=0.
         ERRV=0.
         DO J=1,LY-1
            DO I=1,LX
               ERRU=MAX(ERRU,ABS(UP(I,J)-UICE(I,J)))
               ERRV=MAX(ERRV,ABS(VP(I,J)-VICE(I,J)))
            ENDDO
         ENDDO
         ERROR=MAX(ERRU,ERRV)
C

         IF(ERROR.LE.TOL) GOTO 999
      ENDDO
      WRITE(6,6001) NMAX
C
  999 CONTINUE
      WRITE(6,6002) KK
C
      RETURN
C
C---------------------------------------------------------------------
C
 6001 FORMAT(' ICE*** MAX. NO.',I4,' OF ITERATIONS EXCEEDED IN NLCAVS')
 6002 FORMAT(' ICE*** NUMBER OF ITERATIONS IN NLCAVS = ',I4)
C
      END
#endif

