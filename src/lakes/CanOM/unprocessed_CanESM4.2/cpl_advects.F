#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE ADVECTS(U,V,S,DT)
C
C     * OCT 8/1996 G.FLATO. - INITIAL VERSION
C
C     * SUBROUTINE TO ADVECT A SCALAR TRACER, S, GIVEN VELOCITY 
C     * FIELD (U,V) AND TIME STEP, DT,  USING UPSTREAM-DIFFERENCING
C
C---------------------------------------------------------------------
C
C     * DICTIONARY OF VARIABLES AND PARAMETERS
C
C     *--  ARRAYS
C     FX1     TRACER FLUX ACROSS LEFT FACE OF GRID CELL
C     FX2     TRACER FLUX ACROSS RIGHT FACE OF GRID CELL
C     FY1     TRACER FLUX ACROSS BOTTOM FACE OF GRID CELL
C     FY2     TRACER FLUX ACROSS TOP FACE OF GRID CELL
C     HMASK   TRACER MASK
C     RAD     LATITUDE OF GAUSSIAN GRID (TRACER) POINTS (RADIANS)
C     RADP    LATITUDE OF VECTOR GRID POINTS (RADIANS)
C     S       TRACER BEING ADVECTED (ANY UNITS SPECIFIED)
C     SOLD    ORIGINAL VALUE OF TRACER (ANY UNITS SPECIFIED)
C     UMASK   ZONAL VECTOR MASK FOR DYNAMIC CALCULATIONS
C     VMASK   MERIDIONAL VECTOR MASK FOR DYNAMIC CALCULATIONS
C     U       ZONAL ICE VELOCITY (M S-1)
C     V       MERIDIONAL ICE VELOCITY (M S-1)
C
C     *--  CONSTANTS
C     DT      TIME STEP (S)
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
      COMMON/GRID/ WT(LY),RAD(LY),RADP(LY-1),FCOR(LY),DX(LY),DXP(LY-1),
     1             DY(LY),DYP(LY-1)
      COMMON/CONSTS/ DNI,DNSW,SICMIN,PI,CDWAT,TAWAT,SINTW,COSTW,
     1               PSTAR,CSTRG,KLOOP,NSPD,NDAYS,REARTH
      DIMENSION U(LON,LY),V(LON,LY),S(LON,LY),SOLD(LON,LY)
C
C---------------------------------------------------------------------
C
C     *-- SAVE PREVIOUS VALUES OF TRACER
      DO J=1,LY
         DO I=1,LON
            SOLD(I,J)=S(I,J)*HMASK(I,J)
         ENDDO
      ENDDO
C
C     *-- CHECK CFL CRITERION
      CFLU=0.
      CFLV=0.
      DO J=1,LY-1
         DO I=1,LX
            CFLU=MAX(CFLU,ABS(U(I,J))*DT/DX(J+1))
            CFLV=MAX(CFLV,ABS(V(I,J))*DT/DY(J+1))
         ENDDO
      ENDDO
      CFLMAX=MAX(CFLU,CFLV)
      IF(CFLMAX.GT.0.5)THEN
         WRITE(6,6001) CFLMAX
      ENDIF
C
C     *-- DO ADVECTION BY UPSTREAM-DIFFERENCING
C
      DO J=1,LY-1
         DO I=1,LX
            I2=I+2
            IF(I2.GT.LON) I2=2
            J1=J+1
            IF(J1.GT.LY-1) J1=LY-1
            J2=J+2
            IF(J2.GT.LY) J2=LY 
C
C     *----  FIRST CALCULATE FLUXES
            FX1=((U(I,J)+ABS(U(I,J)))*SOLD(I,J+1)+(U(I,J)-
     1          ABS(U(I,J)))*SOLD(I+1,J+1))*DT/(2.*DX(J+1))
            FX2=((U(I+1,J)+ABS(U(I+1,J)))*SOLD(I+1,J+1)+(U(I+1,J)-
     1          ABS(U(I+1,J)))*SOLD(I2,J+1))*DT/(2.*DX(J+1))
            FY1=((V(I,J)+ABS(V(I,J)))*SOLD(I+1,J)+(V(I,J)-
     1          ABS(V(I,J)))*SOLD(I+1,J+1))*DXP(J)*DT/
     2          (2.*DY(J+1)*DX(J+1))
            FY2=((V(I,J+1)+ABS(V(I,J+1)))*SOLD(I+1,J+1)+(V(I,J+1)-
     1          ABS(V(I,J+1)))*SOLD(I+1,J2))*DXP(J1)*DT/
     2          (2.*DY(J+1)*DX(J+1))
C
C     *----  NOW UPDATE SCALAR
            S(I+1,J+1)=(SOLD(I+1,J+1)+(FX1-FX2+FY1-FY2))
     1                 *HMASK(I+1,J+1)
C
         ENDDO
C     *----  UPDATE COLUMN 1 TO ENFORCE PERIODICITY
         S(1,J+1)=S(LON,J+1)*HMASK(1,J+1)
      ENDDO
C
      RETURN
C
C---------------------------------------------------------------------
C
 6001 FORMAT(' ICE*** CFL CRITERION ',F4.1,' EXCEEDED IN ADVECTS')
C
      END 
#endif
