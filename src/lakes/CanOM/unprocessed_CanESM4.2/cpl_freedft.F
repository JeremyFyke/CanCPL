#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE FREEDFT
C
C     * OCT 3/1996 G.FLATO. - INITIAL VERSION
C     * MAY 4/1999 G.FLATO. - ADD SICN TO STATE COMMON BLOCK
C
C     * SOLVES MOMENTUM EQUATION FOR 'FREE DRIFT' CASE (I.E. WITH
C     * NO ICE INTERACTION, OR WITH ICE INTERACTION TERM FIXED AS AN
C     * EXTERNAL FORCING TERM). THIS IS THE STARTING POINT FOR THE
C     * SUBSEQUENT CAVITATING FLUID SCHEME. NOTE THAT AN ITERATIVE
C     * SOLUTION IS REQUIRED HERE BECAUSE OF C-GRID.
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
      PARAMETER(LY=_LAT_,LON=_LON_, LX=LON-1)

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
      DIMENSION DPDX(LON,LY),DPDY(LON,LY)
C
C---------------------------------------------------------------------
C
C     * SPECIFY SOME LOCAL PARAMETERS
C
      NMAX = 500     ! MAXIMUM NUMBER OF ITERATIONS
      TOL  = 0.00001 ! TOLERANCE TO BE MET IN ITERATION (M S-1)
      W    = 0.5     ! UNDER-RELAXATION PARAMETER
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
C     *-- COMPUTE MEAN VELOCITIES FOR OFF-DIAGONAL TERMS
         DO J=2,LY-1
            DO I=1,LX
               IM1=I-1
               IF(IM1.LT.1)IM1=LON
C     *----  DON'T USE MEANINGLESS POLE VALUE FOR CALCULATION OF VBAR
               JP1=J+1
               IF(JP1.GE.LY)JP1=LY-1
               UBAR(I,J)=0.25*(UICE(I,J)+UICE(I+1,J)+
     1                   UICE(I,J-1)+UICE(I+1,J-1))
               VBAR(I,J)=0.25*(VICE(I,J)+VICE(IM1,J)+
     1                   VICE(I,JP1)+VICE(IM1,JP1))
            ENDDO
            UBAR(LON,J)=UBAR(1,J)     ! WRAPAROUND
            VBAR(LON,J)=VBAR(1,J)     ! WRAPAROUND
         ENDDO
         DO I=1,LON
C     *----  FILL IN BOTTOM AND TOP ROW EVEN THOUGH THEY WON'T BE USED
            UBAR(I,1)=UBAR(I,2)
            VBAR(I,1)=VBAR(I,2)
            UBAR(I,LY)=UBAR(I,LY-1)
            VBAR(I,LY)=VBAR(I,LY-1)
         ENDDO
C
C     *-- UPDATE VELOCITY
C     *----  FIRST COMPUTE PRESSURE GRADIENT FORCE, IF ANY
C     *----  NOTE: THIS FORCE IS COLOCATED WITH VELOCITY COMPONENTS
         DO J=1,LY-1
            DO I=1,LX
               DPDX(I,J)=UMASK(I,J)*(PRESS(I+1,J+1)-
     1                   PRESS(I,J+1))/DX(J+1)
               DPDY(I,J)=VMASK(I,J)*(PRESS(I+1,J+1)-
     1                   PRESS(I+1,J))/DYP(J)
            ENDDO
            DPDX(LON,J)=UMASK(LON,J)*DPDX(1,J)
            DPDY(LON,J)=VMASK(LON,J)*DPDY(1,J)
         ENDDO
         DO I=1,LON
C     *------  SET TOP ROW (POLAR POINT) TO ZERO, SINCE NOT USED.
            DPDX(I,LY)=0.  
            DPDY(I,LY)=0.
         ENDDO
C
C     *----  NOW COMPUTE UPDATED VELOCITY
         DO J=1,LY-1
            DO I=1,LX
C     *------  FIRST ASSEMBLE RHS TERMS
               BVBAR=VBAR(I,J)*BETAX(I,J)
               BUBAR=UBAR(I,J)*BETAY(I,J)
               R1=DPDX(I,J)-XX(I,J)-BVBAR
               R2=DPDY(I,J)-YY(I,J)+BUBAR
C
C     *------  NOW UPDATE VELOCITIES
               IF(ALPHAX(I,J).GT.1.E-9) THEN
                  UICE(I,J)=(W*(-1./ALPHAX(I,J))*R1
     1                      +(1.-W)*UP(I,J))*UMASK(I,J)
               ELSE
                  UICE(I,J)=UP(I,J)*UMASK(I,J)
               ENDIF
               IF(ALPHAY(I,J).GT.1.E-9) THEN
                  VICE(I,J)=(W*(-1./ALPHAY(I,J))*R2
     1                      +(1.-W)*VP(I,J))*VMASK(I,J)
               ELSE
                  VICE(I,J)=VP(I,J)*VMASK(I,J)
               ENDIF
            ENDDO
            UICE(LON,J)=UICE(1,J)     ! WRAPAROUND
            VICE(LON,J)=VICE(1,J)     ! WRAPAROUND
         ENDDO
C
C     *-- TEST FOR CONVERGENCE AND REITERATE IF NEEDED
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
 6001 FORMAT(' ICE*** MAX. NO.',I4,' OF ITERATIONS EXCEEDED IN FREEDFT')
 6002 FORMAT(' ICE*** NUMBER OF ITERATIONS IN FREEDFT = ',I4)
C
      END
#endif
