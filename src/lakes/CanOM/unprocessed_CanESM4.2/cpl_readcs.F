#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm

      SUBROUTINE READCS( NF 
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
C     * READ FIELDS IN CS FILE
C     ==================================================================

      INTEGER   LON,LAT,OLON,OLAT
      PARAMETER (LON=_LON_)
      PARAMETER (LAT=_LAT_) 
      PARAMETER (OLON=_OLON_)
      PARAMETER (OLAT=_OLAT_)

# include "cpl_ibuf.h"
      
      INTEGER NF                       ! Unit of the CS file to read
#ifndef freezecheck
      INTEGER I,J
#endif      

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

      LOGICAL OK

      INTEGER :: nc4to8

      IMPLICIT none 
C ======================================================================

      CALL GETFLD2(NF,OGT,-1,-1,nc4to8(" OGT"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                                CALL XIT('READCS',-1)
      CALL SETLAB(ibuf_OGT,ibuf(1),ibuf(2),ibuf(3),ibuf(4),
     +                     ibuf(5),ibuf(6),ibuf(7),ibuf(8))


      CALL GETFLD2(NF,GC,-1,-1,nc4to8("  GC"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                                CALL XIT('READCS',-2)
      CALL SETLAB(ibuf_GC,ibuf(1),ibuf(2),ibuf(3),ibuf(4),
     +                    ibuf(5),ibuf(6),ibuf(7),ibuf(8))


      CALL GETFLD2(NF,SNO,-1,-1,nc4to8(" SNO"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                                CALL XIT('READCS',-3)
      CALL SETLAB(ibuf_SNO,ibuf(1),ibuf(2),ibuf(3),ibuf(4),
     +                     ibuf(5),ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,SIC,-1,-1,nc4to8(" SIC"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                                CALL XIT('READCS',-4)
      CALL SETLAB(ibuf_SIC,ibuf(1),ibuf(2),ibuf(3),ibuf(4),
     +                     ibuf(5),ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,SICN,-1,-1,nc4to8("SICN"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                                CALL XIT('READCS',-5)
      CALL SETLAB(ibuf_SICN,ibuf(1),ibuf(2),ibuf(3),ibuf(4),
     +                        ibuf(5),ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,RES,-1,-1,nc4to8(" RES"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                                CALL XIT('READCS',-6)
      CALL SETLAB(ibuf_RES,ibuf(1),ibuf(2),ibuf(3),ibuf(4),
     +                     ibuf(5),ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,OBEI,-1,-1,nc4to8("OBEI"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                  CALL XIT('READCS',-7)
      CALL SETLAB(ibuf_OBEI,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                     ,ibuf(6),ibuf(7),ibuf(8))

#ifndef freezecheck
c   set OBEI to zero if not in used in the OGCM
      DO J=1,LAT
        DO I=1,LON
          OBEI(I,J) = 0.0
        ENDDO
      ENDDO 
#endif

      CALL GETFLD2(NF,OGT_O,-1,-1,nc4to8("TEMP"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                  CALL XIT('READCS',-8)
      CALL SETLAB(ibuf_OGT_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))


      CALL GETFLD2(NF,SLT,-1,-1,nc4to8("SALT"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                  CALL XIT('READCS',-9)
      CALL SETLAB(ibuf_SLT,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                    ,ibuf(6),ibuf(7),ibuf(8))



      CALL GETFLD2(NF,UOC,-1,-1,nc4to8("USFC"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-10)
      CALL SETLAB(ibuf_UOC,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                    ,ibuf(6),ibuf(7),ibuf(8))


      CALL GETFLD2(NF,VOC,-1,-1,nc4to8("VSFC"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-11)
      CALL SETLAB(ibuf_VOC,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                    ,ibuf(6),ibuf(7),ibuf(8))

 
      CALL GETFLD2(NF,YGWO,-1,-1,nc4to8("YGWO"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-12)
      CALL SETLAB(ibuf_YGWO,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                     ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,YGWS,-1,-1,nc4to8("YGWS"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-13)
      CALL SETLAB(ibuf_YGWS,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                     ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,YSWO,-1,-1,nc4to8("YSWO"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-14)
      CALL SETLAB(ibuf_YSWO,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                     ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,YSWS,-1,-1,nc4to8("YSWS"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-15)
      CALL SETLAB(ibuf_YSWS,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                      ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,YSWI,-1,-1,nc4to8("YSWI"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-16)
      CALL SETLAB(ibuf_YSWI,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                     ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,YDEP,-1,-1,nc4to8("YDEP"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-17)
      CALL SETLAB(ibuf_YDEP,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                     ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,OUFS_O,-1,-1,nc4to8("OUFS"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-18)
      CALL SETLAB(ibuf_OUFS_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))


      CALL GETFLD2(NF,OVFS_O,-1,-1,nc4to8("OVFS"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-19)
      CALL SETLAB(ibuf_OVFS_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))


      CALL GETFLD2(NF,OBEA_O,-1,-1,nc4to8("OBEA"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-20)
      CALL SETLAB(ibuf_OBEA_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))


      CALL GETFLD2(NF,OBWA_O,-1,-1,nc4to8("OBWA"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-21)
      CALL SETLAB(ibuf_OBWA_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))

# if !defined biotic 
 
      CALL GETFLD2(NF,QSOL_O,-1,-1,nc4to8("QSOL"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-24)
      CALL SETLAB(ibuf_QSOL_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))
 
      CALL GETFLD2(NF,SICN_O,-1,-1,nc4to8("SICN"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-26)
      CALL SETLAB(ibuf_SICN_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))
#endif

#if defined biotic

      CALL GETFLD2(NF,XCO2_O,-1,-1,nc4to8("XCO2"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-22)
      CALL SETLAB(ibuf_XCO2_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,XKW_O,-1,-1,nc4to8(" XKW"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-23)
      CALL SETLAB(ibuf_XKW_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,QSOL_O,-1,-1,nc4to8("QSOL"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-24)
      CALL SETLAB(ibuf_QSOL_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,P_O,-1,-1,nc4to8("   P"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-25)
      CALL SETLAB(ibuf_P_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))

      CALL GETFLD2(NF,SICN_O,-1,-1,nc4to8("SICN"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-26)
      CALL SETLAB(ibuf_SICN_O,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))
#endif

#if defined biotic || defined coupler_ctem
      CALL GETFLD2(NF,FCOK,-1,-1,nc4to8("FCOK"),-1,IBUF,MAXX,OK)
      IF(.NOT.OK)                                 CALL XIT('READCS',-27)
      CALL SETLAB(ibuf_FCOK,ibuf(1),ibuf(2),ibuf(3),ibuf(4),ibuf(5)
     +                       ,ibuf(6),ibuf(7),ibuf(8))
#endif




      RETURN
      END
#endif
