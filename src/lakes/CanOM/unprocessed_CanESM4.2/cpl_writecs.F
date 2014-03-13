#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm

      SUBROUTINE WRITECS( NF, NLEV, CSTEP, CYEAR, CDAY, CSEC
     +                    ,DSOURCE,GTYPE,RADIUS
     +                    ,LATO, LATH, LONO, LONH
     +                    ,DEPO, DEPOH, ZBOT, BASN
     +                    ,RES, GC ,SIC, SICN, SNO
     +                    ,OGT, OGT_O, SLT
     +                    ,UOC, VOC, OUFS_O, OVFS_O
     +                    ,OBEA_O, OBWA_O
     +                    ,YGWO, YGWS, YSWO, YSWS, YSWI, YDEP 
     +                    ,OBEI
     +                    ,XCO2_O, XKW_O, QSOL_O
     +                    ,P_O, SICN_O
     +                    , FCOK
     +                    )


C     ==================================================================
C     * WRITE NEW CS FILE (NEWCS)
C     ==================================================================

      INTEGER   LON,LAT,OLON,OLAT
      PARAMETER (LON=_LON_)
      PARAMETER (LAT=_LAT_) 
      PARAMETER (OLON=_OLON_)
      PARAMETER (OLAT=_OLAT_)

# include "cpl_ibuf.h"
 
# ifdef coupler_ctem
#  include "ctem.h"
# endif     

      INTEGER NF                       ! Unit of the NEWCS file
      INTEGER NLEV                     ! Number of ocean levels
      INTEGER K

      INTEGER CSTEP                    ! Timestamp to use in output file (YYYYMMDD)
      REAL CYEAR,CDAY,CSEC


      REAL    LONO  (OLON,OLAT)        !  Ocean grid longitudes (centre)
      REAL    LONH  (OLON,OLAT)        !  Ocean grid longitudes (edge)
      REAL    LATO  (OLON,OLAT)        !  Ocean grid latitudes (centre)
      REAL    LATH  (OLON,OLAT)        !  Ocean grid latitude (edge)
      CHARACTER*8 DSOURCE              !  Data Source (currently model type OGCM1,2,3)
      CHARACTER*8 GTYPE                !  Grid type (Currently only LL)
      REAL    RADIUS                   !  Radius of the earth (AGCM)
      REAL    DEPO  (NLEV)             !  Ocean grid depths (middle)
      REAL    DEPOH (NLEV)             !  Ocean grid depths (bottom)
      REAL    ZBOT  (OLON,OLAT)        !  Depth of bottom of ocean
      REAL    BASN  (OLON,OLAT)        !  Original basin number

      REAL RES   (LON,LAT)   
      REAL GC    (LON,LAT)    
      REAL SIC   (LON,LAT)    
      REAL SICN  (LON,LAT)    
      REAL SNO   (LON,LAT)    
      REAL OGT   (LON,LAT)
      REAL OGT_O (OLON,OLAT)    
      REAL SLT   (OLON,OLAT)   
      REAL UOC   (LON,LAT)    
      REAL VOC   (LON,LAT)    
      REAL OUFS_O(OLON,OLAT)
      REAL OVFS_O(OLON,OLAT)
      REAL OBEA_O(OLON,OLAT)
      REAL OBWA_O(OLON,OLAT)
      REAL YGWO  (LON,LAT)
      REAL YGWS  (LON,LAT)
      REAL YSWO  (LON,LAT)
      REAL YSWS  (LON,LAT)
      REAL YSWI  (LON,LAT)
      REAL YDEP  (LON,LAT)
      REAL OBEI  (LON,LAT)

      REAL XCO2_O(OLON,OLAT)
      REAL XKW_O (OLON,OLAT)
      REAL QSOL_O(OLON,OLAT)
      REAL P_O   (OLON,OLAT)
      REAL SICN_O(OLON,OLAT)
      REAL FCOK  (LON,LAT)

      INTEGER MAXX
      DATA    MAXX/_MAXX_/

      INTEGER IBUF, IDAT
      COMMON/ICOM/ IBUF(8),IDAT(_MAXX_)

      CHARACTER*80 OUTSTRING

      INTEGER :: nc4to8

      IMPLICIT NONE


      OPEN (NF,FILE='NEWCS',FORM='UNFORMATTED')


      OUTSTRING='    DATA DESCRIPTION                                  '
      CALL SETLAB(ibuf,nc4to8("LABL"),0,nc4to8("LABL"),0,10,1,0,1)
      CALL PUTFLD2(NF, OUTSTRING, ibuf,MAXX)


      CALL SETLAB(ibuf,nc4to8("CHAR"),0,nc4to8("DSRC"),0,1,1,0,1)
      CALL PUTFLD2(NF, DSOURCE,   ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("CHAR"),0,nc4to8("GTYP"),0,1,1,0,1)
      CALL PUTFLD2(NF, GTYPE,     ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8("RADO"),0,1,1,0,1)
      CALL PUTFLD2(NF, RADIUS,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8(" LAT"),0,OLON,OLAT,0,1)
      CALL PUTFLD2(NF, LATO  ,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8("LATH"),0,OLON,OLAT,0,1)
      CALL PUTFLD2(NF, LATH   ,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8(" LON"),0,OLON,OLAT,0,1)
      CALL PUTFLD2(NF, LONO  ,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8("LONH"),0,OLON,OLAT,0,1)
      CALL PUTFLD2(NF, LONH  ,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8("   Z"),0,NLEV,1,0,1)
      CALL PUTFLD2(NF, DEPO  ,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8("  ZH"),0,NLEV,1,0,1)
      CALL PUTFLD2(NF, DEPOH ,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8("ZBOT"),0,OLON,OLAT,0,1)
      CALL PUTFLD2(NF, ZBOT  ,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),0,nc4to8("BASN"),0,OLON,OLAT,0,1)
      CALL PUTFLD2(NF, BASN  ,    ibuf,    MAXX)



      OUTSTRING='    CGCM MODEL TIME                                   '
      CALL SETLAB(ibuf,nc4to8("LABL"),0,nc4to8("LABL"),0,10,1,0,1)
      CALL PUTFLD2(NF, OUTSTRING, ibuf,MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8(" CYR"),0,1,1,0,1)
      CALL PUTFLD2(NF,  CYEAR,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8(" CDY"),0,1,1,0,1)
      CALL PUTFLD2(NF,  CDAY,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8(" CSC"),0,1,1,0,1)
      CALL PUTFLD2(NF,  CSEC,    ibuf,    MAXX)



      OUTSTRING='    CGCM CS                                           '
      CALL SETLAB(ibuf,nc4to8("LABL"),0,nc4to8("LABL"),0,10,1,0,1)
      CALL PUTFLD2(NF, OUTSTRING, ibuf,MAXX)



      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8(" OGT"),ibuf_OGT(4),
     +                  ibuf_OGT(5),ibuf_OGT(6),          0,         1)
      CALL PUTFLD2(NF,  OGT,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("  GC"),ibuf_GC(4),
     +                  ibuf_GC(5),ibuf_GC(6),            0,         1)
      CALL PUTFLD2(NF,  GC,     ibuf,     MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8(" SNO"),ibuf_SNO(4),
     +                  ibuf_SNO(5),ibuf_SNO(6),          0,         1)
      CALL PUTFLD2(NF,  SNO,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8(" SIC"),ibuf_SIC(4),
     +                  ibuf_SIC(5),ibuf_SIC(6),          0,         1)
      CALL PUTFLD2(NF,  SIC,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("SICN"),ibuf_SICN(4),
     +                  ibuf_SICN(5),ibuf_SICN(6),        0,         1)
      CALL PUTFLD2(NF,  SICN,    ibuf,    MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8(" RES"),ibuf_RES(4),
     +                  ibuf_RES(5),ibuf_RES(6),          0,         1)
      CALL PUTFLD2(NF,  RES,    ibuf,     MAXX)

      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("OBEI"),ibuf_OBEI(4),
     +                  ibuf_OBEI(5),ibuf_OBEI(6),        0,         1)
      CALL PUTFLD2(NF,  OBEI,    ibuf,    MAXX)



      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("TEMP"),ibuf_OGT_O(4)
     +                 ,ibuf_OGT_O(5),ibuf_OGT_O(6),      0,         1)
      CALL PUTFLD2(NF,  OGT_O,    ibuf,    MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("SALT"),ibuf_SLT(4),
     +                  ibuf_SLT(5),ibuf_SLT(6),          0,         1)
      CALL PUTFLD2(NF,  SLT,    ibuf,    MAXX)




      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("USFC"),ibuf_UOC(4),
     +                  ibuf_UOC(5),ibuf_UOC(6),          0,          1)
      CALL PUTFLD2(NF,  UOC,    ibuf,    MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("VSFC"),ibuf_VOC(4),
     +                  ibuf_VOC(5),ibuf_VOC(6),          0,          1)
      CALL PUTFLD2(NF,  VOC,    ibuf,    MAXX)




      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("YGWO"),ibuf_YGWO(4),
     +                  ibuf_YGWO(5),ibuf_YGWO(6),        0,          1)
      CALL PUTFLD2(NF,  YGWO,    ibuf,    MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("YGWS"),ibuf_YGWS(4),
     +                  ibuf_YGWS(5),ibuf_YGWS(6),        0,          1)
      CALL PUTFLD2(NF,  YGWS,    ibuf,    MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("YSWO"),ibuf_YSWO(4),
     +                  ibuf_YSWO(5),ibuf_YSWO(6),        0,          1)
      CALL PUTFLD2(NF,  YSWO,    ibuf,    MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("YSWS"),ibuf_YSWS(4),
     +                  ibuf_YSWS(5),ibuf_YSWS(6),        0,          1)
      CALL PUTFLD2(NF,  YSWS,    ibuf,    MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("YSWI"),ibuf_YSWI(4),
     +                  ibuf_YSWI(5),ibuf_YSWI(6),        0,          1)
      CALL PUTFLD2(NF,  YSWI,    ibuf,    MAXX)


      CALL SETLAB(ibuf,nc4to8("GRID"),CSTEP,nc4to8("YDEP"),ibuf_YDEP(4),
     +                  ibuf_YDEP(5),ibuf_YDEP(6),        0,          1)
      CALL PUTFLD2(NF,  YDEP,    ibuf,    MAXX)




      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("OUFS"),
     +                  ibuf_OUFS_O(4),ibuf_OUFS_O(5),ibuf_OUFS_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  OUFS_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("OVFS"),
     +                  ibuf_OVFS_O(4),ibuf_OVFS_O(5),ibuf_OVFS_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  OVFS_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("OBEA"),
     +                  ibuf_OBEA_O(4),ibuf_OBEA_O(5),ibuf_OBEA_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  OBEA_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("OBWA"),
     +                  ibuf_OBWA_O(4),ibuf_OBWA_O(5),ibuf_OBWA_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  OBWA_O,    ibuf,    MAXX)

c# if !defined biotic && defined solar_penetr  
# if !defined biotic 
      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("QSOL"),
     +                  ibuf_QSOL_O(4),ibuf_QSOL_O(5),ibuf_QSOL_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  QSOL_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("SICN"),
     +                  ibuf_SICN_O(4),ibuf_SICN_O(5),ibuf_SICN_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  SICN_O,    ibuf,    MAXX)
# endif

# if defined biotic 

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("XCO2"),
     +                  ibuf_XCO2_O(4),ibuf_XCO2_O(5),ibuf_XCO2_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  XCO2_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8(" XKW"),
     +                  ibuf_XKW_O(4),ibuf_XKW_O(5),ibuf_XKW_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  XKW_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("QSOL"),
     +                  ibuf_QSOL_O(4),ibuf_QSOL_O(5),ibuf_QSOL_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  QSOL_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("   P"),
     +                  ibuf_P_O(4),ibuf_P_O(5),ibuf_P_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  P_O,    ibuf,    MAXX)

      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("SICN"),
     +                  ibuf_SICN_O(4),ibuf_SICN_O(5),ibuf_SICN_O(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  SICN_O,    ibuf,    MAXX)
# endif

# if defined biotic || defined coupler_ctem
      CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP,nc4to8("FCOK"),
     +                  ibuf_FCOK(4),ibuf_FCOK(5),ibuf_FCOK(6),
     +                               0,             1)
      CALL PUTFLD2(NF,  FCOK,    ibuf,    MAXX)
# endif


# ifdef coupler_ctem
      IF(CTEMMOD.EQ.1)THEN
C       WRITE CTEM VARIABLES TO THE COUPLER RESTART FILE
C              variable,  its 4 letter name, size

        DO K=1,ICP
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("CSOC")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, SOILCARB(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICP
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("CLTR")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, LITRCARB(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("CRTM")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, ROOTCARB(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("CSTM")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, STEMCARB(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("CGLF")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, GLEAFCAR(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("CBLF")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, BLEAFCAR(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HFHL")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, FALLHARV(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HPAD")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, POSPHOTO(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HLST")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, LEAFSTAT(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HGEF")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, GROWTHEF(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HCST")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, LASTSTEM(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HCRT")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, LASTROOT(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HLAI")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, THISYLAI(:,:,K),    ibuf,     MAXX)
        ENDDO


        DO K=6,7
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HSHL")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, STEMHARV(:,:,K),    ibuf,     MAXX)
        ENDDO


        DO K=6,7
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HRHL")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, ROOTHARV(:,:,K),    ibuf,     MAXX)
        ENDDO


        DO K=1,2
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("HTMP")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, TEMPCOLD(:,:,K),    ibuf,     MAXX)
        ENDDO


        DO K=1,IG
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("DELZ")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, DELZARRY(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,IG
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("ZBOM")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, ZBOTARRY(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,IG
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("SAND")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, SANDARRY(:,:,K),    ibuf,     MAXX)
        ENDDO

        DO K=1,IG
         CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("CLAY")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, CLAYARRY(:,:,K),    ibuf,     MAXX)
        ENDDO

        CALL SETLAB(ibuf, nc4to8("GRID"), CSTEP, nc4to8("DPTH")
     &                     ,0,LON,LAT,0,1)
        CALL PUTFLD2(NF, SOILDPTH(:,:),    ibuf,     MAXX)

        DO K=1,ICC
         CALL SETLAB(ibuf, nc4to8("GRID"), LNDCVRYR1, nc4to8("FRAC")
     &                      ,K,LON,LAT,0,1)
         CALL PUTFLD2(NF, CURFRAC(:,:,K),    ibuf,     MAXX)
        ENDDO

      ENDIF
# endif

      CLOSE(NF)

      RETURN
      END
#endif

