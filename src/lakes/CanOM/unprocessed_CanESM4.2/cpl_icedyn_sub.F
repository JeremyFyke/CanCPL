#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE  ICEDYN_SUB(SUB_UOC,SUB_VOC,SUB_GC,SUB_SIC,SUB_SICN,
     +                     SUB_SNO,SUB_UFS,SUB_VFS,SUB_UIGG,SUB_VIGG,DT)

C      PROGRAM ICEDYN2
C      PROGRAM ICEDYN2(IA2, OLDIA, IA3, ICVELS)                                 C2
C     1TAPE1=IA2,TAPE2=OLDIA,TAPE3=IA3,TAPE4=ICVELS, TAPE6=OUTPUT) 
C
C------------------------------------------------------------------------
C
C     * SEPT 30/1996  G.FLATO. - INITIAL VERSION                                C3
C     * OCT  30/1996  G.FLATO. - VELOCITY OUTPUT ON GAUSS. GRID                 C3
C     * OCT  30/1996  G.FLATO. - NORTHERNMOST P NOT EQUAL                       C3
C     * MAY  04/1999  G.FLATO. - MODIFY CODE TO INCLUDE PROGNOSTIC SICN         C3
C     * JUL  26/1999  G.FLATO. - MODIFY CODE TO SET CONCENTRATIONS TO DEFAULT   C3
C                                VALUES WHEN ICE APPEARS/DISAPPEARS             C3
C
C     * SEA-ICE DYNAMICS MODEL, BASED ON CAVITATING FLUID CODE OF               C3
C     * FLATO AND HIBLER (1992).                                                C3
C
CICEDYN1    -  SEA-ICE DYNAMICS MODEL                                   2  2    C1
C
CAUTHOUR    -  G. FLATO                                                         C3
C
CPURPOSE    - FIRST VERSION OF DYNAMIC ICE MODEL
C
C       INPUT FILES.....                                                        C3
C
C       IA2       OUTPUT FROM PROGRAM LAKES                                     C3
C       OLDIA     INTERACTIVE FILE FROM PREVIOUS DAY                            C3
C
C       OUTPUT FILES                                                            C3
C
C       IA3      UPDATED GC, SIC, SICN AND SNO                                  C3
C       ICVELS   ICE VELOCIIES (M/SEC)                                          C3
C------------------------------------------------------------------------
C
C     * DICTIONARY OF VARIABLES.
C
C     *--  ARRAYS
C
C     FCOR    CORIOLIS PARAMETER AT GRID POINT LATITUDE (S-1)
C     GC      GROUND COVER ( 1=PACK ICE, 0=WATER, -1=LAND ) 
C     IBUF    WORK ARRAY FOR I/O OF FIELD LABELS
C     IDAT    WORK ARRAY FOR I/O OF FIELDS
C     SIC     SEA ICE AMOUNT (KG M-2) 
C     SICN    SEA ICE CONCENTRATION (DIMENSIONLESS) 
C     UFS     MINUS ZONAL COMPONENT OF WIND STRESS (PA)
C     VFS     MINUS MERIDIONAL COMPONENT OF WIND STRESS (PA)
C     HMASK   TRACER MASK FOR DYNAMIC CALCULATIONS
C     OCX     ZONAL OCEAN CURRENT ON ICE DYNAMIC GRID (M S-1)
C     OCY     MERIDIONAL OCEAN CURRENT ON ICE DYNAMIC GRID (M S-1)
C     PRESS   TWO-DIMENSIONAL INTERNAL ICE PRESSURE (N M-1)
C     RAD     LATITUDE OF GAUSSIAN GRID (TRACER) POINTS (RADIANS)
C     RADP    LATITUDE OF VECTOR GRID POINTS (RADIANS)
C     SNO     SNOW AMOUNT (KG M-2)
C     TAUX    ZONAL WIND STRESS ON ICE DYNAMIC GRID (PA)
C     TAUY    MERIDIONAL WIND STRESS ON ICE DYNAMIC GRID (PA)
C     UMASK   ZONAL VECTOR MASK FOR DYNAMIC CALCULATIONS
C     VMASK   MERIDIONAL VECTOR MASK FOR DYNAMIC CALCULATIONS
C     UICE    ZONAL ICE VELOCITY (M S-1)
C     VICE    MERIDIONAL ICE VELOCITY (M S-1)
C     UOC     ZONAL OCEAN CURRENT ON GAUSSIAN GRID (M S-1)
C     VOC     MERIDIONAL OCEAN CURRENT ON GAUSSIAN GRID (M S-1)
C     WT      NEW GCM3 WEIGHT
C
C     *--  PARAMETERS
C
C     DNI     DENSITY OF SEA ICE (KG M-3) 
C     DNSW    DENSITY OF SEA WATER (KG M-3)
C     DT      TIMESTEP FOR ICE DYNAMIC MODEL (S) (CURRENTLY ONE DAY)
C     ICEMOD  ICE MODEL SWITCH (ICEMOD GT 0 = ON , LE 0 = OFF)
C     LON     NUMBER OF EAST-WEST GRID POINTS + 1 
C     LX      NUMBER OF EAST-WEST GRID POINTS 
C     LY      NUMBER OF NORTH-SOUTH GRID POINTS 
C     MAX     MAXIMUM NUMBER OF POINTS IN I/O FIELDS
C     NDAYS   NUMBER OF DAYS FOR THIS RUN 
C     NPACK   PACKING DENSITY FOR I/O FIELDS
C     SICMIN  MINIMUM SEA ICE AMOUNT REQUIRED FOR GRID POINT TO 
C             BE CONSIDERED AS SEA ICE
C
C     *--  FILES
C
C     IA      ATMOSPHERE/OCEAN INTERACTIVE FILE 
C     NEWIA   UPDATED ATMOSPHERE/OCEAN INTERCTIVE FILE
C
C---------------------------------------------------------------------
C 
C     * DIMENSION ARRAYS AND DEFINE COMMON BLOCKS
C
      PARAMETER(LY=_LAT_,LON=_LON_,LX=LON-1)

      REAL SUB_UOC(LON,LY)
      REAL SUB_VOC(LON,LY)
      REAL SUB_GC(LON,LY)
      REAL SUB_SIC(LON,LY)
      REAL SUB_SICN(LON,LY)
      REAL SUB_SNO(LON,LY)
      REAL SUB_UFS(LON,LY)
      REAL SUB_VFS(LON,LY)
      REAL SUB_UIGG(LON,LY)
      REAL SUB_VIGG(LON,LY)

      REAL DT

      COMMON/MASKS/ GC(LON,LY),HMASK(LON,LY),
     1              UMASK(LON,LY),VMASK(LON,LY)
      COMMON/STATE/ SIC(LON,LY),SNO(LON,LY),UICE(LON,LY),VICE(LON,LY),
     1              PRESS(LON,LY), SICN(LON,LY)
      COMMON/GGFORCE/ UFS(LON,LY),VFS(LON,LY),UOC(LON,LY),VOC(LON,LY)
      COMMON/IGFORCE/ TAUX(LON,LY),TAUY(LON,LY),
     1                OCX(LON,LY),OCY(LON,LY)
      COMMON/ICOM/ IBUF(8),IDAT(_MAXX_)
      COMMON/GRID/ WT(LY),RAD(LY),RADP(LY-1),FCOR(LY),DX(LY),DXP(LY-1),
     1             DY(LY),DYP(LY-1)
      COMMON/CONSTS/ DNI,DNSW,SICMIN,PI,CDWAT,TAWAT,SINTW,COSTW,
     1               PSTAR,CSTRG,KLOOP,NSPD,NDAYS,REARTH
C
      DIMENSION SNOSAVE(LON,LY),UIGG(LON,LY),VIGG(LON,LY)


C
C---------------------------------------------------------------------
C
C     * SPECIFY SOME ICE MODEL CONSTANTS
C
      PI    = 3.1415926535898d0  ! PI
      CDWAT = 5.5E-3             ! ICE-OCEAN DRAG COEFFICIENT
      TAWAT = 25.*PI/180.        ! ICE-OCEAN TURNING ANGLE (RADIANS)
      SINTW = SIN(TAWAT)         ! SINE OF TURNING ANGLE
      COSTW = COS(TAWAT)         ! COSINE OF TURNING ANGLE
      PSTAR = 27.5E+3            ! ICE STRENGTH PARAMETER (N M-2)
      CSTRG = 20.                ! STRENGTH DECAY CONSTANT
      KLOOP = 3                  ! NUMBER OF LOOPS OVER DYNAMICS (MORE
C                                ! GIVES BETTER APPROX. TO NL TERMS)
      DNI   = 913.               ! ICE DENSITY (KG M-3)
      DNSW  = 1025.              ! SEA WATER DENSITY (KG M-3)
      SICMIN= 45.                ! MIN ICE AMOUNT REQUIRED FOR GC=1 (KG M-3)
      NSPD  = 86400              ! NUMBER OF SECONDS PER DAY
      NDAYS = 1                  ! NUMBER OF DAYS TO RUN MODEL
C     DT    = FLOAT(NSPD)        ! MODEL TIME STEP
      REARTH= 6.37122E+6         ! RADIUS OF EARTH (M)
C
C---------------------------------------------------------------------
C 

       DO J=1,LY
        DO I=1,LON
           UOC(I,J) = SUB_UOC(I,J)
           VOC(I,J) = SUB_VOC(I,J)
           GC(I,J)  = SUB_GC(I,J)
           SIC(I,J) = SUB_SIC(I,J)
           SICN(I,J)= SUB_SICN(I,J)
           SNO(I,J) = SUB_SNO(I,J)
           UFS(I,J) = SUB_UFS(I,J)
           VFS(I,J) = SUB_VFS(I,J)
        ENDDO
      ENDDO


C
C     *--  CONSTRUCT GRID AND MASKS.
C
      CALL ICEGRID
C
C     *--  INTERPOLATE FORCING FIELDS TO ICE MODEL GRID
C
      CALL ICEFLDS
C
C     *--  SAVE INITIAL SNOW AMOUNT TO REPLACE VALUES OVER LAND LATER
C
      DO J=1,LY
         DO I=1,LON
            SNOSAVE(I,J)=SNO(I,J)
         ENDDO
      ENDDO
C
C---------------------------------------------------------------------
C
C     * PERFORM MODEL INTEGRATION FOR NDAYS.
C 
      DO 100 ID=1,NDAYS
C
C     *--  SOLVE MOMENTUM EQUATION TO GET ICE VELOCITY
         CALL CAVICE
C
C     *--  DO ADVECTION IN 1-HOUR STEPS TO AVOID CFL PROBLEMS
C
         DTH=DT/24.
         DO KKADV=1,24

C
C     *----  ADVECT ICE USING UPSTREAM-DIFFERENCING
C 
            CALL ADVECTS(UICE,VICE,SIC,DTH)
C
C     *----  ADVECT CONCENTRATION USING UPSTREAM-DIFFERENCING
C 
            CALL ADVECTS(UICE,VICE,SICN,DTH)
C
C     *----  ADVECT SNOW USING UPSTREAM-DIFFERENCING
C 
            CALL ADVECTS(UICE,VICE,SNO,DTH)
C
         ENDDO
C 
C     *--  MODIFY GC IF REQUIRED DUE TO ADVECTION OF SIC
C 
         DO J=1,LY
            DO I=1,LON
C
C     *----  IF THE AMOUNT OF ICE IS GREATER THAN THE MINIMUM THEN THE 
C     *----  GROUND COVER IS CHANGED TO THE SEA ICE VALUE ( 1.0 ), AND
C     *----  SICN (CONCENTRATION) IS SET TO 0.15

               IF(SIC(I,J).GE.SICMIN.AND.GC(I,J).LT.0.5) THEN
                  GC(I,J)=1.0 
                  SICN(I,J)=0.15
                  WRITE(6,6030) SIC(I,J),I,J,ID 
               ENDIF
C
C     *----  IF THE AMOUNT OF ICE IS LESS THAN THE MINIMUM THEN THE 
C     *----  GROUND COVER IS CHANGED TO THE OCEAN ICE VALUE ( 0.0 ),
C     *----  AND CONCENTRATION IS SET TO 0.0

               IF(SIC(I,J).LT.SICMIN.AND.GC(I,J).GT.0.5) THEN
                  GC(I,J)=0.0 
                  SICN(I,J)=0.0
                  WRITE(6,6031) I,J,ID 
               ENDIF
C
C     *----  REPLACE SNOW OVER LAND WITH ORIGINAL VALUES (THE OLD ONES
C     C----  WERE ZEROED OUT BY LAND MASK)
               IF(GC(I,J).LT.-0.5) THEN
                  SNO(I,J)=SNOSAVE(I,J)
               ENDIF
C
C     *----  SET SICN = 0 AT OPEN OCEAN POINTS
               IF(GC(I,J).LT.0.5) THEN
                  SICN(I,J)=0.0
               ENDIF

               SICN(I,J) = MAX(0.,SICN(I,J))
               SICN(I,J) = MIN(1.,SICN(I,J))

            ENDDO
         ENDDO
C 
  100 CONTINUE

C
C     *-- VECTOR FIELDS (INTERPOLATED TO GAUSSIAN GRID POINTS)
C
      CALL VCTOGG(UICE,VICE,UIGG,VIGG)
C

       DO J=1,LY
        DO I=1,LON
           SUB_GC(I,J)  = GC(I,J)
           SUB_SIC(I,J) = SIC(I,J)
           SUB_SICN(I,J)= SICN(I,J)
           SUB_SNO(I,J) = SNO(I,J)
           SUB_UIGG(I,J) = UIGG(I,J)
           SUB_VIGG(I,J) = VIGG(I,J)
        ENDDO
      ENDDO

  
C---------------------------------------------------------------------
C
C     * FORMATS
C
 5000 FORMAT(10X,2I5,F6.1,3I5)
 6030 FORMAT(1H0,F9.4,' KG OF SEA ICE IMPORTED AT I=',I5,' J=',I5,
     1       ' ON DAY',I5)
 6031 FORMAT(1H0,' SEA ICE DISAPPEARED AT I=',I5,' J=',I5,
     1       ' ON DAY',I5)
C

      RETURN
     
      END
#endif

