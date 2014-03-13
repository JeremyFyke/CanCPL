#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE GETFLING(NFL,IFLING,JFLING)
 
C=======================================================================
C
C     *
C     * GET THE FLINGING SCHEME PARAMETERS
C     *
C
C=======================================================================
 
      IMPLICIT none

      INTEGER LON
      INTEGER LAT 
      PARAMETER(LON=_LON_,LAT=_LAT_)


      INTEGER     NFL 

      REAL IFLING(LON,LAT)
      REAL JFLING(LON,LAT)

      LOGICAL OK

      INTEGER IBUF,IDAT,MAXX

      COMMON/ICOM/IBUF(8),IDAT(_MAXX_)
      DATA MAXX/_MAXX_/

      INTEGER :: nc4to8 

      
      REWIND NFL      

      CALL GETFLD2(NFL,JFLING,-1,-1,nc4to8(" LAT"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETFLING',-1)
      ENDIF

      CALL GETFLD2(NFL,IFLING,-1,-1,nc4to8("LONG"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK) THEN
        CALL                                 XIT('GETFLING',-2)
      ENDIF

      RETURN
      END
#endif
