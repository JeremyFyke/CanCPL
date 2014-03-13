#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
# ifdef coupler_ctem

      SUBROUTINE CTEM_CPL(CDAY,TIMELABEL,GC,OUFS,OVFS)

# include "top.h"
# include "param.h"
# include "cccma.h"


      INTEGER LON
      INTEGER LAT
      PARAMETER(LON=_LON_,LAT=_LAT_)

# include "ctem.h"
# include "cpl_iounit.h"


      INTEGER i,j,k,m
      INTEGER TIMELABEL      ! Timestamp to use in output file (YYYYMMDD)

      REAL CDAY              ! Compressed time day     (1, 2, 3 ...   364, 365)
      REAL GC         (LON,LAT)     !  Ground cover (-1=land,0=ocean,1=ice)
      REAL OUFS(LON,LAT), OVFS(LON,LAT)

      R_START_
# include "start.h"  /* This contains executable statements */

         IF(CTEMMOD.EQ.1) THEN
C
C          REARRANGE 2D ARRAYS WE GOT FROM AGCM INTO VECTORS FOR LAND
C          ONLY CELLS
C
           CCOUNT=0
           DO I = 1, LON
             DO J = 1, LAT
               IF(GC(I,J).LT.-0.5)THEN   ! IF LAND
                 CCOUNT = CCOUNT + 1

                 FSNOW(CCOUNT)=FSNOWARY(I,J)
                 TCANO(CCOUNT)=TCANOARY(I,J)
                 TCANS(CCOUNT)=TCANSARY(I,J)
                 TS   (CCOUNT)=TAARY(I,J)
                 UWIND(CCOUNT)=OUFS(I,J)
                 VWIND(CCOUNT)=OVFS(I,J)

                 DO K = 1, IG
                   TBAR  (CCOUNT,K)=TBARARY  (I,J,K)
                   TBARC (CCOUNT,K)=TBARCARY (I,J,K) + 273.16
                   TBARCS(CCOUNT,K)=TBARCSARY(I,J,K) + 273.16
                   TBARG (CCOUNT,K)=TBARGARY (I,J,K) + 273.16
                   TBARGS(CCOUNT,K)=TBARGSARY(I,J,K) + 273.16

C                  testline ----\
C
                   TBARC (CCOUNT,K)=TBARARY(I,J,K)
                   TBARCS(CCOUNT,K)=TBARARY(I,J,K)
                   TBARG (CCOUNT,K)=TBARARY(I,J,K)
                   TBARGS(CCOUNT,K)=TBARARY(I,J,K)
C                  testline ----/
C

                   THLIQC(CCOUNT,K)=THLIQCARY(I,J,K)
                   THLIQG(CCOUNT,K)=THLIQGARY(I,J,K)
                   THICEC(CCOUNT,K)=THICECARY(I,J,K)
                 ENDDO

                 DO K = 1, ICC
                   ANCSVEG (CCOUNT,K)=ANCSARY (I,J,K)
                   ANCGVEG (CCOUNT,K)=ANCGARY (I,J,K)
                   RMLCSVEG(CCOUNT,K)=RMLCSARY(I,J,K)
                   RMLCGVEG(CCOUNT,K)=RMLCGARY(I,J,K)
                 ENDDO

               ENDIF
             ENDDO
           ENDDO


C          RUN CTEM
C
           IDAY=NINT(CDAY)-1.0 ! CDAY IS ALREADY INCREMENTED, BUT
C                              ! CTEM STILL HAS TO BE RUN
           IF(IDAY.EQ.0)IDAY=365
C
C
           CALL    CTEM ( FCANCMX,     FSNOW,      SAND,      CLAY,
     2                         IC,       ILG,         1,       IL2,
     3                         IG,       ICC,      IDAY,      RADJ,
     4                      TCANO,     TCANS,     TBARC,    TBARCS,
     5                      TBARG,    TBARGS,        TS,     DELZW,
     6                    ANCSVEG,   ANCGVEG,  RMLCSVEG,  RMLCGVEG,
     7                      ZBOTW,    THLIQC,    THLIQG, CTMDELTAT,
     8                      UWIND,     VWIND,   LIGHTNG,  PRBFRHUC,
     9                   EXTNPROB,    STDALN,      TBAR,     L2MAX,
     A                   NOL2PFTS,  PFCANCMX,  NFCANCMX,  LNDUSEON,
     B                     THICEC,  DPTHSOIL,  SPINFAST,   TODFRAC,
     C                    WETFRAC, WETFRAC_S,   POPDIN,    DOFIRE,
     D                     ISAND, 
C    -------------- INPUTS USED BY CTEM ARE ABOVE THIS LINE ---------
     C                   STEMMASS,  ROOTMASS,  LITRMASS,  GLEAFMAS,
     D                   BLEAFMAS,  SOILCMAS,     AILCG,      AILC,
     E                      ZOLNC,  RMATCTEM,     RMATC,     AILCB,
     F                   FLHRLOSS,   PANDAYS,  LFSTATUS,  GRWTHEFF,
     G                   LYSTMMAS,  LYROTMAS,  TYMAXLAI,  VGBIOMAS,
     H                   GAVGLTMS,  GAVGSCMS,  STMHRLOS,      SLAI,
     I                    BMASVEG,  CMASVEGC,  COLDDAYS,  ROTHRLOS,
     J                     FCANMX,    ALVISC,    ALNIRC,   GAVGLAI,
     K                   GAVGLFMS,  GAVGRTMS,  GAVGSTMS,
C    -------------- INPUTS UPDATED BY CTEM ARE ABOVE THIS LINE ------
     L                        NPP,       NEP,  HETRORES,   AUTORES,
     M                   SOILRESP,        RM,        RG,       NBP,
     N                     LITRES,    SOCRES,       GPP,  DSTCEMLV,
     O                   LITRFALL,  HUMIFTRS,   VEGHGHT,  ROOTDPTH,
     P                        RML,       RMS,       RMR,  TLTRLEAF,
     Q                   TLTRSTEM,  TLTRROOT,  LEAFLITR,  ROOTTEMP,
     R                   BURNAREA,  PROBFIRE,  LUCEMCOM,  LUCLTRIN,
     S                   LUCSOCIN,  DSTCEMLD,  GAVGNPLF,  GAVGNPST,
     T                   GAVGNPRT,   CH4WET1,   CH4WET2,   WETFDYN,
     U                    CH4DYN1,   CH4DYN2,      PAIC,    SLAIC)

C    ---------------- OUTPUTS ARE LISTED ABOVE THIS LINE ------------
C
C          PUT TOGETHER THE VECTORS BACK INTO ARRAY FORM FOR VARIABLES ...
C
           CCOUNT=0
           DO I = 1, LON
             DO J = 1, LAT
               IF(GC(I,J).LT.-0.5)THEN   ! IF LAND
                 CCOUNT = CCOUNT + 1
C
C                1) THAT NEED TO BE SAVED IN RESTART FILE,
C
                 DO K = 1, ICC+1
                   SOILCARB(I,J,K)=SOILCMAS(CCOUNT,K)
                   LITRCARB(I,J,K)=LITRMASS(CCOUNT,K)
                 ENDDO
C
                 DO K = 1, ICC
                   ROOTCARB(I,J,K)=ROOTMASS(CCOUNT,K)
                   STEMCARB(I,J,K)=STEMMASS(CCOUNT,K)
                   GLEAFCAR(I,J,K)=GLEAFMAS(CCOUNT,K)
                   BLEAFCAR(I,J,K)=BLEAFMAS(CCOUNT,K)
                   FALLHARV(I,J,K)=FLHRLOSS(CCOUNT,K)
                   POSPHOTO(I,J,K)=FLOAT(PANDAYS(CCOUNT,K))
                   LEAFSTAT(I,J,K)=FLOAT(LFSTATUS(CCOUNT,K))
                   GROWTHEF(I,J,K)=GRWTHEFF(CCOUNT,K)
                   LASTSTEM(I,J,K)=LYSTMMAS(CCOUNT,K)
                   LASTROOT(I,J,K)=LYROTMAS(CCOUNT,K)
                   THISYLAI(I,J,K)=TYMAXLAI(CCOUNT,K)
                   STEMHARV(I,J,K)=STMHRLOS(CCOUNT,K)
                   ROOTHARV(I,J,K)=ROTHRLOS(CCOUNT,K)
                 ENDDO

                 DO K = 1, IG
                   ZBOTARRY(I,J,K)=ZBOTW(CCOUNT,K)
                   DELZARRY(I,J,K)=DELZW(CCOUNT,K)
                   SANDARRY(I,J,K)=SAND(CCOUNT,K)
                   CLAYARRY(I,J,K)=CLAY(CCOUNT,K)
                 ENDDO
C
                 DO K = 1, 2
                   TEMPCOLD(I,J,K)=FLOAT(COLDDAYS(CCOUNT,K))
                 ENDDO
C
C               2) NEED TO BE SENT BACK TO AGCM FOR USE BY CLASS,
C
                 DO K = 1, IC
                   FCANMXARY(I,J,K)=FCANMX(CCOUNT,K)
                   AILCARY  (I,J,K)=AILC(CCOUNT,K)
                   PAICARY  (I,J,K)=PAIC(CCOUNT,K)
                   SLAICARY  (I,J,K)=SLAIC(CCOUNT,K)
                   ZOLNCARY (I,J,K)=ZOLNC(CCOUNT,K)
                   ALVISCARY(I,J,K)=ALVISC(CCOUNT,K)
                   ALNIRCARY(I,J,K)=ALNIRC(CCOUNT,K)
                   CMASVGARY(I,J,K)=CMASVEGC(CCOUNT,K)
                   DO M = 1, IG
                     RMATCARY (I,J,K,M)=RMATC(CCOUNT,K,M)
                   ENDDO
                 ENDDO
C
                 DO K = 1, ICC
                   CURFRAC(I,J,K)=FCANCMX(CCOUNT,K)
                   SLAIARY(I,J,K)=SLAI(CCOUNT,K)
                   AILCGARY(I,J,K)=AILCG(CCOUNT,K)
                   DO M = 1, IG
                     RMATCTMARY(I,J,K,M)=RMATCTEM(CCOUNT,K,M)
                   ENDDO
                 ENDDO
C
C               3) SELECETED CTEM VARIABLES THAT NEED TO BE SAVED.
C
                CVEGARY(I,J)=VGBIOMAS(CCOUNT)
                CDEBARY(I,J)=GAVGLTMS(CCOUNT)
                CHUMARY(I,J)=GAVGSCMS(CCOUNT)
                CLAIARY(I,J)=GAVGLAI (CCOUNT)
                CFNPARY(I,J)=NPP     (CCOUNT)
                CFNEARY(I,J)=NEP     (CCOUNT)
                CFHRARY(I,J)=HETRORES(CCOUNT)
                CFARARY(I,J)=AUTORES (CCOUNT)
                CFSRARY(I,J)=SOILRESP(CCOUNT)
                CFGPARY(I,J)=GPP     (CCOUNT)
                CFNBARY(I,J)=NBP     (CCOUNT)
                CFFVARY(I,J)=DSTCEMLV(CCOUNT) ! VEGETATION FIRE LOSSES
                CFFDARY(I,J)=DSTCEMLD(CCOUNT) ! LITTER FIRE LOSSES
                CFLCARY(I,J)=LUCEMCOM(CCOUNT)
                CFLLARY(I,J)=LUCLTRIN(CCOUNT)
                CFLSARY(I,J)=LUCSOCIN(CCOUNT)
                CBRNARY(I,J)=BURNAREA(CCOUNT)
                CFSCARY(I,J)=SOCRES  (CCOUNT)
                CFHTARY(I,J)=HUMIFTRS(CCOUNT)
                CFLTARY(I,J)=LITRFALL(CCOUNT)
                CFLRARY(I,J)=LITRES  (CCOUNT)

                CFRGARY(I,J)=RG      (CCOUNT)
                CFRMARY(I,J)=RM      (CCOUNT)
                CVGLARY(I,J)=GAVGLFMS(CCOUNT)
                CVGSARY(I,J)=GAVGSTMS(CCOUNT)
                CVGRARY(I,J)=GAVGRTMS(CCOUNT)
                CFNLARY(I,J)=GAVGNPLF(CCOUNT)
                CFNRARY(I,J)=GAVGNPRT(CCOUNT)
                CFNSARY(I,J)=GAVGNPST(CCOUNT)

                CH4HARY(I,J)=CH4WET1 (CCOUNT)
                CH4NARY(I,J)=CH4WET2 (CCOUNT)
                WFRAARY(I,J)=WETFDYN (CCOUNT)
                CW1DARY(I,J)=CH4DYN1 (CCOUNT)
                CW2DARY(I,J)=CH4DYN2 (CCOUNT)

               ENDIF
             ENDDO
           ENDDO
C
C          SAVE DAILY CTEM OUTPUT TO NF9 (OUTCM)
C
C          1. VEGETATION BIOMASS
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CVEG")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CVEGARY,    ibuf,     MAXX)

C          2. LITTER MASS
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CDEB")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CDEBARY,    ibuf,     MAXX)

C          3. SOIL C MASS
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CHUM")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CHUMARY,    ibuf,     MAXX)

C          4. LEAF AREA INDEX
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CLAI")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CLAIARY,    ibuf,     MAXX)

C          5. NET PRIMARY PRODUCTIVITY
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFNP")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFNPARY,    ibuf,     MAXX)

C          6. NET ECOSYSTEM PRODUCTIVITY
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFNE")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFNEARY,    ibuf,     MAXX)

C          7. AUTOTROPHIC RESP. (AR) IS NOW NAMED RV. RESPIRATION FROM
C             VEGETATION
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFRV")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFARARY,    ibuf,     MAXX)

C          8. GROSS PRIMARY PRODUCTIVITY
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFGP")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFGPARY,    ibuf,     MAXX)

C          9. NET BIOME PRODUCTIVITY
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFNB")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFNBARY,    ibuf,     MAXX)

C          10. FIRE LOSSES FROM VEGETATION
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFFV")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFFVARY,    ibuf,     MAXX)

C          11. FIRE LOSSES FROM LITTER
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFFD")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFFDARY,    ibuf,     MAXX)

C          12. LAND USE CHANGE COMBUSTION LOSSES FROM VEGETATION, CHANGE CFLC TO CFLV
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFLV")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFLCARY,    ibuf,     MAXX)

C          13. LAND USE CHANGE LITTER INPUTS, CHANGE CFLL TO CFLD
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFLD")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFLLARY,    ibuf,     MAXX)

C          14. LAND USE CHANGE SOIL CARBON INPUTS, CHANGE CFLS TO CFLH
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFLH")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFLSARY,    ibuf,     MAXX)

C          15. AREA BURNED
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CBRN")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CBRNARY,    ibuf,     MAXX)

C          16. RESPIRATION FROM SOIL C POOL, CHANGE CFSC TO CFRH
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFRH")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFSCARY,    ibuf,     MAXX)

C          17. HUMIFICATION TRANSFER FROM LITTER TO SOIL C POOL
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFHT")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFHTARY,    ibuf,     MAXX)

C          18. LITTER FALL, CHANGE CFLT TO CFLF
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFLF")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFLTARY,    ibuf,     MAXX)

C          19. LITTER RESPIRATION, CHANGE CFLR TO CFRD
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFRD")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFLRARY,    ibuf,     MAXX)
C
C          ADDITIONAL CMIP5 OUTPUT
C
C          20. GROWTH RESPIRATION
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFRG")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFRGARY,    ibuf,     MAXX)

C          21. MAINTENANCE RESPIRATION
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFRM")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFRMARY,    ibuf,     MAXX)

C          22. BIOMASS IN LEAVES 
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CVGL")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CVGLARY,    ibuf,     MAXX)

C          23. BIOMASS IN STEM
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CVGS")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CVGSARY,    ibuf,     MAXX)

C          24. BIOMASS IN ROOTS
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CVGR")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CVGRARY,    ibuf,     MAXX)

C          25. NPP OF LEAVES
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFNL")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFNLARY,    ibuf,     MAXX)

C          26. NPP OF STEM
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFNS")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFNSARY,    ibuf,     MAXX)

C          27. NPP OF ROOTS
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CFNR")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CFNRARY,    ibuf,     MAXX)

C          28. CH4 WETLAND EMISSIONS, HETEROTROPHIC RESP. BASED
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CH4H")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CH4HARY,    ibuf,     MAXX)

C          29. CH4 WETLAND EMISSIONS, NPP BASED
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CH4N")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CH4NARY,    ibuf,     MAXX)

C          30. DYNAMIC WETLAND FRACTION
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("WFRA")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, WFRAARY,    ibuf,     MAXX)

C          31. DYNAMIC CH4 WETLAND EMISSIONS, HETEROTROPHIC 
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CW1D")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CW1DARY,    ibuf,     MAXX)

C          32. DYNAMIC CH4 WETLAND EMISSIONS, NPP 
           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("CW2D")
     &                      ,0,LON,LAT,0,1)
           CALL PUTFLD2(NF9, CW2DARY,    ibuf,     MAXX)

         ENDIF ! IF CTEMMOD.EQ.1

# include "fini.h"
      R_FINI_

      RETURN
      END

# endif
#endif

