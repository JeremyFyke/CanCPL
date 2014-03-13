#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
      SUBROUTINE O2AGRID(FIELDO,LONO,LATO,DAO,BETAO,FIELDA)
C-DR  PROGRAM O2AGRID
C     PROGRAM O2AGRID(FIELDO,         LONO,         LATO,         DAO,          D2
C    1                               BETAO,       FIELDA,       OUTPUT, )       D2
C    2          TAPE1=FIELDO,   TAPE2=LONO,   TAPE3=LATO,   TAPE4=DAO,
C    3                         TAPE7=BETAO, TAPE8=FIELDA, TAPE6=OUTPUT)
C     -----------------------------------------------------------------         D2
C                                                                               D2
C     APR 29/2002 - DR  - MODIFIED FOR USE IN CGCM3 AS A STANDALONE SUBROUTINE  D2
C     APR 04/2002 - BM  - MODIFIED FOR NEW GRIDINFO FORMAT (2D LAT/LON,...)     D2
C     JUN 06/2001 - BM  - ORIGINAL VERSION
C                                                                               D2
CO2AGRID - INTERPOLATION FROM OCEAN GRID TO ATMOSPHERE GRID             5  1    D1
C                                                                               D3
CAUTHOR  - B. MIVILLE                                                           D3
C                                                                               D3
CPURPOSE - INTERPOLATION FROM OCEAN GRID TO ATMOSPHERE GRID                     D3
C                                                                               D3
CINPUT FILES...                                                                 D3
C                                                                               D3
C   FIELDO = OCEAN INPUT FIELD                                                  D3
C   LONO   = OCEAN GRID LONGITUDES                                              D3
C   LATO   = OCEAN GRID LATITUDES                                               D3
C   DAO    = AREA OF OCEAN GRID CELL                                            D3
C   BETAO  = BETA OF OCEAN GRID CELL                                            D3
C                                                                               D3
COUTPUT FILE...                                                                 D3
C                                                                               D3
C   FIELDA = ATMOSPHERE INTERPOLATED OUTPUT FIELD                               D3
C                                                                               D3
CINPUT PARAMETERS...                                                            D5
C                                                                               D5
C   NLONA = NUMBER OF LONGITUDE GRID POINTS IN THE ATMOSPHERE INCLUDING CYCLIC  D5
C   NLATA = NUMBER OF LATITUDE GRID POINTS IN THE ATMOSPHERE                    D5
C                                                                               D5
CEXAMPLE OF INPUT CARD...                                                       D5
C                                                                               D5
C* O2AGRID        97        48                                                  D5
C-------------------------------------------------------------------------------
C
C     * MAXIMUM 2-D GRID SIZE 388X194 -> 75272
C     * MAXIMUM 2-D GRID SIZE (I+2)*(J+2)=IM*JM --> IJM
C
      PARAMETER (IM=771,JM=386,IJM=IM*JM,IJMV=IJM*2)

      REAL FIELDA(IJM),ELONA(IJM),ELATA(IJM)
      REAL FIELDO(IJM),LONO(IJM),LATO(IJM)
      REAL DAO(IJM),BETAO(IJM)
      INTEGER INDI(IJM),INDJ(IJM)
      INTEGER NLONO,NLATO,NLONA,NLATA
      PARAMETER (NLONO=_OLON_) ! DR
      PARAMETER (NLATO=_OLAT_) ! DR
      PARAMETER (NLONA=_LON_)  ! DR
      PARAMETER (NLATA=_LAT_)  ! DR

C-DR  INTEGER I,J,II,JJ
C-DR  INTEGER NF,NR
C
C-DR  LOGICAL OK
C-DR  INTEGER IBUF,IDAT,MAXX,IBUF3
C-DR  COMMON/ICOM/IBUF(8),IDAT(IJMV)
C-DR  DATA MAXX/IJMV/
C---------------------------------------------------------------------
C
C-DR  NF=8
C-DR  CALL JCLPNT(NF,1,2,3,4,7,8,5,6)
C-DR  REWIND 1
C-DR  REWIND 2
C-DR  REWIND 3
C-DR  REWIND 4
C-DR  REWIND 7
C-DR  REWIND 8
C
C-DR  NR=0
C
C     * READ IN ATMOSPHERE GRID SIZE FROM INPUT CARD
C
C-DR  READ(5,5001,END=900) NLONA,NLATA                                          C4
C
C     * READ OCEAN LONGITUDES AND LATITUDES
C
C-DR  CALL GETFLD2 (2,LONO,4HGRID,-1,-1,-1,IBUF,MAXX,OK)
C-DR  IF (.NOT.OK) CALL                            XIT('O2AGRID',-1)
C
C-DR  NLONO=IBUF(5)
C-DR  NLATO=IBUF(6)
C
C-DR  CALL GETFLD2 (3,LATO,4HGRID,-1,-1,-1,IBUF,MAXX,OK)
C-DR  IF (.NOT.OK) CALL                            XIT('O2AGRID',-2)
C
C-DR  IF((IBUF(5).NE.NLONO).OR.(IBUF(6).NE.NLATO))
C-DR 1   CALL                                      XIT('O2AGRID',-3)
C
C     * READ IN THE OCEAN GRID CELL AREAS
C
C-DR  CALL GETFLD2 (4,DAO,4HGRID,-1,-1,-1,IBUF,MAXX,OK)
C-DR  IF (.NOT.OK) CALL                            XIT('O2AGRID',-4)
C
C     * CHECK IF DIMENSION OF DAO ARE THE SAME AS LATO/LONO
C
C-DR  IF((NLATO.NE.IBUF(6)).OR.(NLONO.NE.IBUF(5)))
C-DR 1 CALL                                        XIT('O2AGRID',-5)
C
C     * READ IN OCEAN BETA, SHOULD BE AT SURFACE OR FIRST LEVEL
C
C-DR  CALL GETFLD2 (7,BETAO,4HGRID,-1,-1,-1,IBUF,MAXX,OK)
C-DR  IF (.NOT.OK) CALL                            XIT('O2AGRID',-6)
C
C     * CHECK IF DIMENSION OF BETAO ARE THE SAME AS LATO/LONO
C
C-DR  IF((NLATO.NE.IBUF(6)).OR.(NLONO.NE.IBUF(5)))
C-DR 1 CALL                                        XIT('O2AGRID',-7)
C
C     * READ IN INPUT OCEAN FIELD
C
C-DR 600  CALL GETFLD2 (1,FIELDO,-1,-1,-1,-1,IBUF,MAXX,OK)
C-DR  IF (.NOT.OK)THEN
C-DR     IF (NR.EQ.0) CALL                         XIT('O2AGRID',-8)
C-DR     CALL                                      XIT('O2AGRID',0)
C-DR  ENDIF
C
C     * VERIFY IF THERE IS ANY SUPERLABEL OR CHAR.
C     * PROGRAM WILL EXIT IF IT ENCOUNTERS A SUPERLABEL OR CHAR..
C
C-DR  IF(IBUF(1).NE.4HGRID)THEN
C-DR     IF((IBUF(1).EQ.4HLABL).OR.(IBUF(1).EQ.4HCHAR))THEN
C-DR        WRITE(6,6030) ' *** SUPERLABELS OR CHAR ARE NOT ALLOWED ***'
C-DR        CALL                                   XIT('O2AGRID',-9)
C-DR     ELSE
C-DR        WRITE(6,6030)' *** FIELD LABEL IS NOT GRID ***'
C-DR        CALL                                   XIT('O2AGRID',-10)
C-DR     ENDIF
C-DR  ENDIF
C
C-DR  IF(NR.EQ.0) THEN
C-DR     IBUF3=IBUF(3)
         NWRDSO=NLONO*NLATO
         NWRDSA=(NLONA+1)*(NLATA+2)
C
C        * CHECK THAT OCEAN FIELD IS SAME DIMENSION AS LONO/LATO
C
C-DR     IF((IBUF(5).NE.NLONO).OR.(IBUF(6).NE.NLATO))THEN
C-DR        WRITE(6,6030)' * NLAT/NLON OF FIELD AND GRID ARE',
C-DR 1           ' DIFFERENT *'
C-DR        WRITE(6,6015)' * RECORD NUMBER: ',NR+1
C-DR        CALL                                   XIT('O2AGRID',-11)
C-DR     ENDIF
C
C        * CALCULATE THE ATMOSPHERE LATITUDE ASSUMING THAT THE GRID IS A
C        * NORMAL GAUSSIAN GRID
C
         CALL ALATLON(NLONA,NLATA,ELONA,ELATA)
C
C        * VERIFY THAT OCEAN LONGITUDES FALL WITHIN THE ATMOSPHERE
C        * LONGITUDES RANGE PLUS ONE POINT TO THE EAST AND ONE TO THE WEST.
C        * ASSUMING UNIFORMLY SPACED LONGITUDES.
C
         IF(LONO(1).LT.ELONA(1).OR.LONO(NWRDSO).GT.ELONA(NWRDSA))THEN
            WRITE(6,6030) 'OCEAN LONGITUDES OUTSIDE ATMOSPHERE RANGE'
            WRITE(6,6020) 'LONO(1): ',LONO(1),
     1           '    LONO(NLONO): ',LONO(NWRDSO)
            CALL                                   XIT('O2AGRID',-12)
         ENDIF
C
C-DR     WRITE(6,6025)'ATMOSPHERE GRID DIMENSION: ',NLONA,NLATA
C-DR     WRITE(6,6025)'     OCEAN GRID DIMENSION: ',NLONO,NLATO
C
C        * SEARCH FOR RELATIVE POSITION OF EACH OCEAN POINT TO ATMOSPHERE POINT
C
         CALL INDEXOA(ELONA,ELATA,NLONA,NLATA,LONO,LATO,NLONO,NLATO,
     1        INDI,INDJ)
C
C-DR  ELSE
C
C        * CHECK THAT OCEAN FIELD DIMENSION DOES NOT CHANGE
C-DR     IF(IBUF(5).NE.NLONO.OR.IBUF(6).NE.NLATO)THEN
C-DR        WRITE(6,6030)'* NLAT/NLON OF FIELD HAS CHANGED * '
C-DR        WRITE(6,6015)'* RECORD NUMBER: ',NR+1
C-DR        CALL                                   XIT('O2AGRID',-13)
C-DR     ENDIF
C
C        * CHECK THAT LABEL HAS NOT CHANGED
C
C-DR     IF(IBUF(3).NE.IBUF3) THEN
C-DR        WRITE(6,6030) 'INPUT FIELD HAS CHANGED LABEL'
C-DR        WRITE(6,6010) IBUF(3)
C-DR        CALL                                   XIT('O2AGRID',-14)
C-DR     ENDIF
C-DR  ENDIF
C
C     * CALCULATE THE ATMOSPHERE POINTS
C
      CALL ATMOS(FIELDO,NLONO,NLATO,NLONA,NLATA,DAO,BETAO,
     1     INDI,INDJ,FIELDA)
C
C     * WRITE RESULTS ATMOSPHERE FIELD TO FILE
C
C-DR  IBUF(5)=NLONA
C-DR  IBUF(6)=NLATA
C
C-DR  CALL PUTFLD2(8,FIELDA,IBUF,MAXX)
C
C-DR  NR=NR+1
C
C-DR  GOTO 600
C
C-DR 900 IF (NR.EQ.0) CALL                            XIT('O2AGRID',-15)
C
C----------------------------------------------------------------------
C-DR 5001 FORMAT(10X,2I10)                                                          C4
C-DR 6010 FORMAT('FIELD: ',A4)
C-DR 6015 FORMAT(A,I8)
 6020 FORMAT(A,I8,A,I8)
C-DR 6025 FORMAT(A,2I8)
 6030 FORMAT(A)

      RETURN  !DR
      END
#endif
