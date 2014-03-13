#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE FORCES
C
C     * OCT 3/1996 G.FLATO. - INITIAL VERSION
C     * MAY 4/1999 G.FLATO. - ADD SICN TO STATE COMMON BLOCK
C
C     * COMPUTES CONSTANT TERMS IN MOMENTUM EQUATION AND THEN 
C     * ESTIMATES FREE DRIFT VELOCITY
C
C---------------------------------------------------------------------
C
C     * DICTIONARY OF VARIABLES AND PARAMETERS
C
C     *--  ARRAYS
C     FCOR    CORIOLIS PARAMETER AT GRID POINT LATITUDE (S-1)
C     H       ICE THICKNESS (M)
C     OCX     ZONAL OCEAN CURRENT ON ICE DYNAMIC GRID (M S-1)
C     OCY     MERIDIONAL OCEAN CURRENT ON ICE DYNAMIC GRID (M S-1)
C     TAUX    ZONAL WIND STRESS ON ICE DYNAMIC GRID (PA)
C     TAUY    MERIDIONAL WIND STRESS ON ICE DYNAMIC GRID (PA)
C     UICE    ZONAL ICE VELOCITY (M S-1)
C     VICE    MERIDIONAL ICE VELOCITY (M S-1)
C     UOLD    VALUE OF UICE FROM PREVIOUS ITERATION (M S-1)
C     VOLD    VALUE OF VICE FROM PREVIOUS ITERATION (M S-1)
C
C     *--  PARAMETERS
C     DNI     DENSITY OF ICE (KG M-3)
C     DNSW    DENSITY OF SEA WATER (KG M-3)
C     LON     NUMBER OF EAST-WEST GRID POINTS + 1
C     LX      NUMBER OF EAST-WEST GRID POINTS
C     LY      NUMBER OF NORTH-SOUTH GRID POINTS
C
C---------------------------------------------------------------------
C
C     * DIMENSION ARRAYS
C
      PARAMETER(LY=_LAT_,LON=_LON_, LX=LON-1)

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
C     * AVERAGE U-VELOCITIES TO V-POINTS AND VICE VERSA
C
      DO J=2,LY-1
         DO I=1,LX
            IM1=I-1
            IF(IM1.LT.1)IM1=LON
C     *-- DON'T USE MEANINGLESS POLE VALUE FOR CALCULATION OF VBAR
            JP1=J+1
            IF(JP1.GE.LY)JP1=LY-1
            UBAR(I,J)=0.25*(UICE(I,J)+UICE(I+1,J)+
     1                UICE(I,J-1)+UICE(I+1,J-1))
            UATV(I,J)=0.25*(OCX(I,J)+OCX(I+1,J)+
     1                OCX(I,J-1)+OCX(I+1,J-1))
            VBAR(I,J)=0.25*(VICE(I,J)+VICE(IM1,J)+
     1                VICE(I,JP1)+VICE(IM1,JP1))
            VATU(I,J)=0.25*(OCY(I,J)+OCY(IM1,J)+
     1                OCY(I,JP1)+OCY(IM1,JP1))
         ENDDO
         UBAR(LON,J)=UBAR(1,J)     ! WRAPAROUND
         VBAR(LON,J)=VBAR(1,J)     ! WRAPAROUND
         UATV(LON,J)=UATV(1,J)     ! WRAPAROUND
         VATU(LON,J)=VATU(1,J)     ! WRAPAROUND
      ENDDO
      DO I=1,LON
C     *--  FILL IN BOTTOM AND TOP ROW EVEN THOUGH THEY WON'T BE USED
         UBAR(I,1)=UBAR(I,2)
         VBAR(I,1)=VBAR(I,2)
         UATV(I,1)=UATV(I,2)
         VATU(I,1)=VATU(I,2)
         UBAR(I,LY)=UBAR(I,LY-1)
         VBAR(I,LY)=VBAR(I,LY-1)
         UATV(I,LY)=UATV(I,LY-1)
         VATU(I,LY)=VATU(I,LY-1)
      ENDDO
C
C     * COMPUTE OCEAN DRAG TERM AND OTHER CONSTANT COEFFICIENTS
C
      DO J=1,LY
         DO I=1,LX
            DWATX(I,J)=DNSW*CDWAT*SQRT((UICE(I,J)-OCX(I,J))**2
     1                +(VBAR(I,J)-VATU(I,J))**2)
            DWATY(I,J)=DNSW*CDWAT*SQRT((VICE(I,J)-OCY(I,J))**2
     1                +(UBAR(I,J)-UATV(I,J))**2)
C     *----  DON'T ALLOW DWAT TO GET TOO SMALL AS THIS UNPHYSICAL
            DWATX(I,J)=MAX(DWATX(I,J),0.55)
            DWATY(I,J)=MAX(DWATY(I,J),0.55)
         ENDDO
         DWATX(LON,J)=DWATX(1,J)   ! WRAPAROUND
         DWATY(LON,J)=DWATY(1,J)   ! WRAPAROUND
      ENDDO
C
      DO J=1,LY-1
         DO I=1,LX
            ALPHAX(I,J)=DWATX(I,J)*COSTW
            ALPHAY(I,J)=DWATY(I,J)*COSTW
            BETAX(I,J)=0.5*(( MIN(H(I+1,J+1),6.0)
     1                       +MIN(H(I,J+1)  ,6.0) )
     1                          *DNI*FCOR(J))+
     1                 DWATX(I,J)*SIGN(SINTW,FCOR(J))
            BETAY(I,J)=0.5*(( MIN(H(I+1,J+1),6.0)
     1                       +MIN(H(I+1,J)  ,6.0) )
     1                          *DNI*FCOR(J))+
     1                 DWATY(I,j)*SIGN(SINTW,FCOR(J))
         ENDDO
         ALPHAX(LON,J)=ALPHAX(1,J)
         ALPHAY(LON,J)=ALPHAY(1,J)
         BETAX(LON,J)=BETAX(1,J)
         BETAY(LON,J)=BETAY(1,J)
      ENDDO
C     *--  FILL IN TOP ROW WITH ZEROS (NOT USED)
      DO I=1,LON
         ALPHAX(I,LY)=0.
         ALPHAY(I,LY)=0.
         BETAX(I,LY)=0.
         BETAY(I,LY)=0.
      ENDDO
C
C     * ASSEMBLE CONSTANT TERMS IN MOMENTUM EQUATION
C
      DO J=2,LY-1
         DO I=1,LX
            XX(I,J)=ALPHAX(I,J)*OCX(I,J)-BETAX(I,J)*VATU(I,J)
     1              +TAUX(I,J)
            YY(I,J)=ALPHAY(I,J)*OCY(I,J)+BETAY(I,J)*UATV(I,J)
     1              +TAUY(I,J)
         ENDDO
         XX(LON,J)=XX(1,J)     ! WRAPAROUND
         YY(LON,J)=YY(1,J)     ! WRAPAROUND
      ENDDO
C
C     * APPROXIMATE FREE-DRIFT VELOCITY FOR USE AS A FIRST-GUESS IN
C     * SUBSEQUENT ITERATIVE FREE-DRIFT CALCULATION
C
      DO J=2,LY-1
         DO I=1,LX
            DETAB=ALPHAX(I,J)*ALPHAY(I,J) + 
     1            BETAY(I,J)*BETAX(I,J)
            IF(ABS(DETAB).GT.1.D-06)THEN
               UICE(I,J)=(ALPHAX(I,J)*XX(I,J) + BETAY(I,J)*YY(I,J))
     1                   /DETAB
               VICE(I,J)=(ALPHAY(I,J)*YY(I,J) - BETAX(I,J)*XX(I,J))
     1                   /DETAB
            ELSE
               UICE(I,J)=0.
               VICE(I,J)=0.
            ENDIF
         ENDDO
         UICE(LON,J)=UICE(1,J)
         VICE(LON,J)=VICE(1,J)
      ENDDO
C
      RETURN
      END
#endif

