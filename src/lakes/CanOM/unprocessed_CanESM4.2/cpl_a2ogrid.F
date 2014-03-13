#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE A2OGRID(FIELDA, LONO, LATO, DAO, BETAO, 
     +                   RMIN, RMAX, GTYPE, AFIELD)
C
C     SEP 27/2005 - DR  - ADAPTED FROM A2OGRID                                  D2

C                                                                               D2
CA2OGRID - INTERPOLATION FROM ATMOSPHERE GRID TO OCEAN GRID                     D1
C                                                                               D3
CINPUT FILES...                                                                 D3
C                                                                               D3
C   FIELDA = ATMOSPHERE INPUT WINDSTRESSES FIELD                                D3
C   LONO   = OCEAN GRID LONGITUDES                                              D3
C   LATO   = OCEAN GRID LATITUDES                                               D3
C   DAO    = AREA OF OCEAN GRID CELL                                            D3
C   BETAO  = BETA OF OCEAN GRID CELL                                            D3
C   RMIN   = MININUM VALUE AFTER INTERPOLATION                                  D3 
C   RMAX   = MAXIMUM VALUE AFTER INTERPOLATION                                  D3
C     IF RMIN EQUAL RMAX THEN NO LIMITS ARE APPLIED AFTER THE INTERPOLATION     D3
C   GTYPE  = TYPE OF OGCM GRID.  0=TRACER GRID  1=VELOCITY GRID (FROM WINDS)    D3     
C                                                                               D3
C                                                                               D3
COUTPUT FILE...                                                                 D3
C                                                                               D3
C   FIELDI = OCEAN INTERPOLATED AND ADJUSTED OUTPUT WINDSTRESSES FIELD          D3
C                                                                               D3
C------------------------------------------------------------------------------
C
C
C
C     * MAXIMUM 2-D GRID SIZE (I+2)*(J+2)=IM*JM --> IJM
C     * FOR MAX GRID SIZE OF I*J PLUS ONE MORE ON EACH SIDE.

      PARAMETER (IM=771,JM=386,IJM=IM*JM)

      INTEGER NLONO,NLATO,NLONA,NLATA 
      PARAMETER (NLONO=_OLON_) 
      PARAMETER (NLATO=_OLAT_) 
      PARAMETER (NLONA=_LON_)  
      PARAMETER (NLATA=_LAT_)  

      REAL FIELDA(IJM),AFIELD(IJM)
      REAL LONO(IJM),LATO(IJM)
      REAL ELONA(IJM),ELATA(IJM)
      REAL FIELDI(IJM)
      REAL DAO(IJM),BETAO(IJM)
      REAL DAA(IJM),BETAA(IJM),BETAUV(IJM)
      REAL EFIELDA(IJM),RMIN,RMAX
      INTEGER INDI(IJM),INDJ(IJM)
      INTEGER INDII(IJM),INDJJ(IJM)
      INTEGER GTYPE
      INTEGER L
C

C
C---------------------------------------------------------------------

         NWRDSA=(NLONA+1)*(NLATA+2)
         NWRDSO=NLONO*NLATO

         IF ((GTYPE.NE.0).AND.(GTYPE.NE.1)) THEN
           CALL                                        XIT('A2OGRID',-1)
         ENDIF

         IF (RMIN.GT.RMAX) THEN
           CALL                                        XIT('A2OGRID',-2)
         ENDIF
C
C        * CALCULATE THE ATMOSPHERE LATITUDE ASSUMING THAT THE GRID
C        * IS A NORMAL GAUSSIAN GRID
C
         CALL ALATLON(NLONA,NLATA,ELONA,ELATA)
C
C        * VERIFY THAT OCEAN LONGITUDES FALL WITHIN THE ATMOSPHERE
C        * LONGITUDES RANGE PLUS ONE POINT TO THE EAST AND ONE TO THE
C        * WEST. ASSUMING UNIFORMLY SPACED LONGITUDES.
C

         IF(LONO(1).LT.ELONA(1).OR.LONO(NWRDSO).GT.ELONA(NWRDSA))THEN
           WRITE(6,6040) 'OCEAN LONGITUDES OUTSIDE ATMOSPHERE RANGE'
           WRITE(6,6010) 'LONO(1): ',LONO(1),
     1          '   LONO(NWRDSO): ',LONO(NWRDSO)
           CALL                                        XIT('A2OGRID',-3)
         ENDIF

         IF (GTYPE.EQ.1) THEN 
C        * FIND BETA FOR WIND STRESS POINTS
C
C        * IT ASSUMES THAT FOR EACH OCEAN POINT THERE ARE 4 WIND STRESS
C        * POINTS LOCATED AT THE TRACERS GRID CELL CORNERS (LONH, LATH).
C        * THIS WILL MAKE SURE THAT WIND STRESS POINTS AT THE LAND/OCEAN
C        * BORDERS ARE GIVEN A BETA OF 1.

          CALL BETAWS(NLONO,NLATO,BETAO,BETAUV)

         ENDIF
C
C        * FIND RELATIVE POSITION OF ATMOSPHERE POINTS AND OCEAN POINTS
C
         CALL INDEXAO(ELONA,ELATA,NLONA,NLATA,LONO,LATO,NLONO,NLATO,
     1                DAO,BETAO,INDI,INDJ,INDII,INDJJ,DAA,BETAA)


C
C
C     * DO THE INTERPOLATION
C
        IF (GTYPE.EQ.0) THEN
         CALL BVINTRP(FIELDA,NLONA,NLATA,ELONA,ELATA,INDI,INDJ,NLONO,
     1           NLATO,LONO,LATO,DAO,BETAO,BETAA,DAA,FIELDI,EFIELDA)

         CALL GRIDCON(EFIELDA,FIELDI,NLONO,NLATO,NLONA,NLATA,DAO,BETAO,
     1                DAA,BETAA,INDII,INDJJ,AFIELD)

C    * ONLY LIMIT RESULTS IF RMIN IS NOT EQUAL TO RMAX
          IF (RMIN.NE.RMAX) THEN

C
C           * CHECK IF INPUT ATMOSPHERE FIELD IS WITHIN MIN/MAX
            DO L=1,NWRDSA
               IF(BETAA(L).NE.0.E0)THEN
                  IF((EFIELDA(L).LT.RMIN).OR.(EFIELDA(L).GT.RMAX)) THEN
                     WRITE(6,6035) ' INPUT FIELD GREATER THAN MIN/MAX'
                     WRITE(6,6045) ' MIN=',RMIN,' MAX=',RMAX,
     1                             '  ATMOS FIELD=',EFIELDA(L)
                     CALL                              XIT('A2OGRID',-4)
                  ENDIF
               ENDIF
            END DO


            CALL LIMITAO(EFIELDA,AFIELD,NLONO,NLATO,NLONA,NLATA,DAO,
     1                   BETAO,DAA,INDII,INDJJ,RMIN,RMAX,3)
          ENDIF

        ELSEIF (GTYPE.EQ.1) THEN
         CALL BVINTRP(FIELDA,NLONA,NLATA,ELONA,ELATA,INDI,INDJ,NLONO,
     1           NLATO,LONO,LATO,DAO,BETAUV,BETAA,DAA,AFIELD,EFIELDA)
        ELSE
         CALL                                          XIT('A2OGRID',-5)
        ENDIF 


C----------------------------------------------------------------------
 6010 FORMAT(A,E12.5,A,E12.5)
 6035 FORMAT(2A)
 6040 FORMAT(A)
 6045 FORMAT(A,I8,A,E12.5)

      RETURN
      END
#endif
