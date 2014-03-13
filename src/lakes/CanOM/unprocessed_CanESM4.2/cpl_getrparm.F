#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE GETRPARM(NFL,SLOPE,WIDTH,LENGTH,DIRECTION,
     1                    GW_DELAY,LAT1,LAT2,LAT3,LAT4,LAT5,LAT6,LAT7,
     2                    LON1,LON2,LON3,LON4,LON5,LON6,LON7)

C=======================================================================
C
C     *
C     * GET THE RIVER ROUTING PARAMETERS FROM THE PARAMETER FILE
C     *
C
C=======================================================================

      IMPLICIT none

      INTEGER LON
      INTEGER LAT 
      PARAMETER(LON=_LON_,LAT=_LAT_)


      INTEGER     NFL                            !

      REAL        SLOPE     (LON,LAT)            !
      REAL        WIDTH     (LON,LAT)            !
      REAL        LENGTH    (LON,LAT)            !
      REAL        DIRECTION (LON,LAT)            !
      REAL        GW_DELAY  (LON,LAT)            !

      REAL        LAT1      (LON,LAT)            !
      REAL        LAT2      (LON,LAT)            !
      REAL        LAT3      (LON,LAT)            !
      REAL        LAT4      (LON,LAT)            !
      REAL        LAT5      (LON,LAT)            !
      REAL        LAT6      (LON,LAT)            !
      REAL        LAT7      (LON,LAT)            !
      REAL        LON1      (LON,LAT)            !
      REAL        LON2      (LON,LAT)            !
      REAL        LON3      (LON,LAT)            !
      REAL        LON4      (LON,LAT)            !
      REAL        LON5      (LON,LAT)            !
      REAL        LON6      (LON,LAT)            !
      REAL        LON7      (LON,LAT)            !

      LOGICAL OK

      INTEGER IBUF,IDAT,MAXX

      COMMON/ICOM/IBUF(8),IDAT(_MAXX_)
      DATA MAXX/_MAXX_/

      INTEGER :: nc4to8 

      REWIND NFL      

      CALL GETFLD2(NFL,SLOPE,-1,-1,nc4to8(" SLP"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-1)
      ENDIF

      CALL GETFLD2(NFL,WIDTH,-1,-1,nc4to8("WDTH"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-2)
      ENDIF

      CALL GETFLD2(NFL,LENGTH,-1,-1,nc4to8("DIST"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-3)
      ENDIF

      CALL GETFLD2(NFL,DIRECTION,-1,-1,nc4to8("DIRE"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-4)
      ENDIF

      CALL GETFLD2(NFL,GW_DELAY,-1,-1,nc4to8("  GW"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-5)
      ENDIF

      CALL GETFLD2(NFL,LAT1,-1,-1,nc4to8("LAT1"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-6)
      ENDIF

      CALL GETFLD2(NFL,LON1,-1,-1,nc4to8("LNG1"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-7)
      ENDIF

      CALL GETFLD2(NFL,LAT2,-1,-1,nc4to8("LAT2"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-8)
      ENDIF

      CALL GETFLD2(NFL,LON2,-1,-1,nc4to8("LNG2"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-9)
      ENDIF

      CALL GETFLD2(NFL,LAT3,-1,-1,nc4to8("LAT3"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-10)
      ENDIF

      CALL GETFLD2(NFL,LON3,-1,-1,nc4to8("LNG3"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-11)
      ENDIF

      CALL GETFLD2(NFL,LAT4,-1,-1,nc4to8("LAT4"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-12)
      ENDIF

      CALL GETFLD2(NFL,LON4,-1,-1,nc4to8("LNG4"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-13)
      ENDIF

      CALL GETFLD2(NFL,LAT5,-1,-1,nc4to8("LAT5"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-14)
      ENDIF

      CALL GETFLD2(NFL,LON5,-1,-1,nc4to8("LNG5"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-15)
      ENDIF

      CALL GETFLD2(NFL,LAT6,-1,-1,nc4to8("LAT6"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-16)
      ENDIF

      CALL GETFLD2(NFL,LON6,-1,-1,nc4to8("LNG6"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-17)
      ENDIF

      CALL GETFLD2(NFL,LAT7,-1,-1,nc4to8("LAT7"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-18)
      ENDIF

      CALL GETFLD2(NFL,LON7,-1,-1,nc4to8("LNG7"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETRPARM',-19)
      ENDIF

      RETURN
      END
#endif
