#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE VCTOGG(UC,VC,UGG,VGG)
C
C     * OCT 30/1996 G.FLATO. - INITIAL VERSION
C
C     * INTERPOLATE C-GRID VECTORS TO GAUSSIAN GRID POINTS
C
C---------------------------------------------------------------------
C
C     * DICTIONARY OF VARIABLES AND PARAMETERS
C
C     *--  ARRAYS
C     UC      ZONAL VECTOR COMPONENT ON C-GRID
C     VC      MERIDIONAL VECTOR COMPONENT ON C-GRID
C     UGG     ZONAL VECTOR COMPONENT ON GAUSSIAN GRID
C     VGG     MERIDIONAL VECTOR COMPONENT ON GAUSSIAN GRID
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
      COMMON/GRID/ WT(LY),RAD(LY),RADP(LY-1),FCOR(LY),DX(LY),DXP(LY-1),
     1             DY(LY),DYP(LY-1)
      DIMENSION UC(LON,LY),VC(LON,LY),UGG(LON,LY),VGG(LON,LY)
C
C
C---------------------------------------------------------------------
C
      DO J=2,LY
         DO I=2,LON
C
C     *----  MASK OUT LAND VALUES
            IF(GC(I,J).GT.-0.5) THEN
               UGG(I,J)=0.5*(UC(I-1,J-1)+UC(I,J-1))
               VGG(I,J)=0.5*(VC(I-1,J-1)+VC(I-1,J))
            ELSE
               UGG(I,J)=0.
               VGG(I,J)=0.
            ENDIF
C
         ENDDO
C     *----  UPDATE COLUMN 1 TO ENFORCE PERIODICITY
         UGG(1,J)=UGG(LON,J)
         VGG(1,J)=VGG(LON,J)
      ENDDO
C
C     *-- SET ROW 1 VALUES TO ZERO
C
      DO I=1,LON
         UGG(I,1)=0.
         VGG(I,1)=0.
      ENDDO
C
C---------------------------------------------------------------------
C
      RETURN
      END
#endif
