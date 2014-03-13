c====================== include file "ctem.h" =========================

C =============
C  CTEM
C =============
C     INITIALIZATION VARIABLES & QUANTITIES
C
C
      INTEGER CTEMMOD        ! Canadian Terrestrial Ecosystem Model (CTEM) Switch
C                            ! (0 = CTEM off, 1 = CTEM on)
C
C                             CTEM RELATED VARIABLES
C
      INTEGER LNDCVRMOD ! = 12345 means continuously update land cover
C                           from 1850 to 2100
C                       ! = 1990 or any other year means use land cover
C                       !   for July of that year all the time.
C
      INTEGER LNDCVR_OFFSET ! = offset to add to model year to get calendar
C                           !   year to use for land cover when LNDCVRMOD = 12345
C
      INTEGER INITPOOL  ! = -ve means, initialize pools from coupler restart file
C                       ! = +ve means, initialize pools as below even if there are
C                           values in the restart file.
C                       ! = 0 means, initialize pools from zero
C                       ! = 1850 or any other value means initialize pools from that year.
C                       !   Of course, the relevant file must be present.
C
cxxx #ifdef coupler_ctem
      INTEGER MM, LNDCVRYR1, LNDCVRYR2, USELESS, PHTSYNON, LNDCVRYR3,
     1        DYNVEGON, LNDUSEON, CCOUNT, LL1, STDALN, K1, K2, L2
C

      COMMON /CTEM10/ CTEMMOD,LNDCVRMOD,LNDCVR_OFFSET,INITPOOL
     +               ,LNDCVRYR1, LNDCVRYR2, LNDCVRYR3
     +               ,PHTSYNON,DYNVEGON, LNDUSEON, STDALN, DOFIRE


      CHARACTER*25 STRING, STRING1, FILENAME
C
      INTEGER ICC,IG,IC,ICP
      PARAMETER (ICC=9) ! NUMBER OF CTEM PFTs
      PARAMETER ( IG=3) ! NUMBER OF SOIL LAYERS
      PARAMETER ( IC=4) ! NUMBER OF CLASS PFTs
      PARAMETER (ICP=ICC+1) ! NUMBER OF CTEM PFTs + 1
C
      REAL, PARAMETER :: PI1=3.1415926535898d0
C

      REAL  FREXNPRB(LON,LAT),  PROBFRHC(LON,LAT),    LGHTNING(LON,LAT),
     1        CTEMP1(LON,LAT),                    SOILCARB(LON,LAT,ICP),
     2  LITRCARB(LON,LAT,ICP),                    STEMCARB(LON,LAT,ICC),
     3  ROOTCARB(LON,LAT,ICC),                    GLEAFCAR(LON,LAT,ICC),
     4  BLEAFCAR(LON,LAT,ICC),                    FALLHARV(LON,LAT,ICC),
     5  GROWTHEF(LON,LAT,ICC),                    LASTSTEM(LON,LAT,ICC),
     6  LASTROOT(LON,LAT,ICC),                    THISYLAI(LON,LAT,ICC),
     7  STEMHARV(LON,LAT,ICC),                    ROOTHARV(LON,LAT,ICC),
     8   CURFRAC(LON,LAT,ICC),                     PREFRAC(LON,LAT,ICC),
     9        CTEMP2(LON,LAT),  SOILDPTH(LON,LAT), DELZARRY(LON,LAT,IG),
     A   SANDARRY(LON,LAT,IG),                     CLAYARRY(LON,LAT,IG),
     B   ZBOTARRY(LON,LAT,IG),                     NEWFRAC(LON,LAT,ICC),
     C   NXTFRAC(LON,LAT,ICC),                       USEFRAC(LON,LAT,2),
     D     C_CLIM_TIME(3,1:2),      C_TMP_TIME(3)
C
      REAL
     1 POSPHOTO(LON,LAT,ICC), LEAFSTAT(LON,LAT,ICC), TEMPCOLD(LON,LAT,2)

      REAL  WETLFRAC(LON,LAT),  WETSFRAC(LON,LAT)


      COMMON /CTEM11/  FREXNPRB, PROBFRHC, LGHTNING,
     +                                     SOILCARB,
     +                 LITRCARB,           STEMCARB,
     +                 ROOTCARB,           GLEAFCAR,
     +                 BLEAFCAR,           FALLHARV,
     +                 GROWTHEF,           LASTSTEM,
     +                 LASTROOT,           THISYLAI,
     +                 STEMHARV,           ROOTHARV,
     +                 CURFRAC,            PREFRAC,
     +                 CTEMP2,   SOILDPTH, DELZARRY,
     +                 SANDARRY,           CLAYARRY,
     +                 ZBOTARRY, NEWFRAC,   NXTFRAC,
     +                 POSPHOTO, LEAFSTAT, TEMPCOLD,
     +                 C_CLIM_TIME,      C_TMP_TIME


      REAL, PARAMETER :: RLIM=1.E-8
C
      LOGICAL CEXIST, DOFIRE
C
C     REGULAR VARIABLES & QUANTITIES
C
C     PARAMETER (LL1=LON*LAT)
 
#ifdef model192x96v5
      PARAMETER (LL1=1671)  ! 1671 LAND CELLS IN T47 V5 LAND MASK
#elif  defined model256x192l40v1
      PARAMETER (LL1=2899)  ! 2899 LAND CELLS IN T63 V5 LAND MASK
#elif  defined model256x192l45v1
      PARAMETER (LL1=2899)
#else
       Force a crash here in ctem.h!!!!
#endif

       
C
      REAL   FCANCMX(LL1,ICC),          FSNOW(LL1),        SAND(LL1,IG),
     1           CLAY(LL1,IG),           RADJ(LL1),          TCANO(LL1),
     2             TCANS(LL1),       TBARC(LL1,IG),      TBARCS(LL1,IG),
     3          TBARG(LL1,IG),      TBARGS(LL1,IG),             TA(LL1),
     4          DELZW(LL1,IG),    ANCSVEG(LL1,ICC),    ANCGVEG(LL1,ICC),
     5      RMLCSVEG(LL1,ICC),   RMLCGVEG(LL1,ICC),       ZBOTW(LL1,IG),
     6         THLIQC(LL1,IG),      THLIQG(LL1,IG),           CTMDELTAT,
     7             UWIND(LL1),          VWIND(LL1),        LIGHTNG(LL1),
     8          PRBFRHUC(LL1),       EXTNPROB(LL1),        TBAR(LL1,IG),
     +          ISAND(LL1,IG),
C
     9      PFCANCMX(LL1,ICC),   STEMMASS(LL1,ICC),   ROOTMASS(LL1,ICC),
     A      LITRMASS(LL1,ICP),   SOILCMAS(LL1,ICP),   GLEAFMAS(LL1,ICC),
     B      BLEAFMAS(LL1,ICC),      AILCG(LL1,ICC),        AILC(LL1,IC),
     C          ZOLNC(LL1,IC),RMATCTEM(LL1,ICC,IG),    RMATC(LL1,IC,IG),
     D         AILCB(LL1,ICC),   FLHRLOSS(LL1,ICC),        GAVGLAI(LL1),
     E      GRWTHEFF(LL1,ICC),   LYSTMMAS(LL1,ICC),
     F      LYROTMAS(LL1,ICC),   TYMAXLAI(LL1,ICC),       VGBIOMAS(LL1),
     G          GAVGLTMS(LL1),       GAVGSCMS(LL1),   STMHRLOS(LL1,ICC),
     H          SLAI(LL1,ICC),    BMASVEG(LL1,ICC),    CMASVEGC(LL1,IC),
     I      ROTHRLOS(LL1,ICC),       LUCEMCOM(LL1),   NFCANCMX(LL1,ICC),
     J         FCANMX(LL1,IC),      ALVISC(LL1,IC),      ALNIRC(LL1,IC),
C
     K               NPP(LL1),            NEP(LL1),       HETRORES(LL1),
     L           AUTORES(LL1),       SOILRESP(LL1),             RM(LL1),
     M                RG(LL1),            NBP(LL1),         LITRES(LL1),
     N            SOCRES(LL1),            GPP(LL1),       DSTCEMLV(LL1),
     O          LITRFALL(LL1),       HUMIFTRS(LL1),    VEGHGHT(LL1,ICC),
     P      ROOTDPTH(LL1,ICC),            RML(LL1),            RMS(LL1),
     Q               RMR(LL1),   TLTRLEAF(LL1,ICC),   TLTRSTEM(LL1,ICC),
     R      TLTRROOT(LL1,ICC),   LEAFLITR(LL1,ICC),   ROOTTEMP(LL1,ICC),
     S          BURNAREA(LL1),       PROBFIRE(LL1),       LUCLTRIN(LL1),
     T          LUCSOCIN(LL1),             TS(LL1),              USEDAY,
     U         THICEC(LL1,IG),       DPTHSOIL(LL1),             FRACSUM,
     V               BAREFRAC,       DSTCEMLD(LL1),    TODFRAC(LL1,ICC),
C
     W           GAVGLFMS(LL1),      GAVGRTMS(LL1),       GAVGSTMS(LL1),
     X           GAVGNPLF(LL1),      GAVGNPST(LL1),       GAVGNPRT(LL1),
     Y            WETFRAC(LL1),       CH4WET1(LL1),        CH4WET2(LL1),
     Z          WETFRAC_S(LL1),       WETFDYN(LL1),        CH4DYN1(LL1),
     Z            CH4DYN2(LL1),       PAIC(LL1,IC),       SLAIC(LL1,IC),
     1             POPDIN(LL1)
C
      INTEGER PANDAYS(LL1,ICC),  LFSTATUS(LL1,ICC),     COLDDAYS(LL1,2),
     1                SPINFAST
C

      COMMON /CTEM12/ FCANCMX,FSNOW,SAND,CLAY,RADJ,TCANO
     +              ,TCANS,TBARC,TBARCS,TBARG,TBARGS,TA
     +              ,DELZW,ANCSVEG,ANCGVEG,RMLCSVEG,RMLCGVEG,ZBOTW
     +              ,THLIQC,THLIQG,CTMDELTAT,UWIND,VWIND,LIGHTNG
     +              ,PRBFRHUC,EXTNPROB,TBAR, POPDIN, ISAND
     +              ,PFCANCMX,STEMMASS,ROOTMASS,LITRMASS,SOILCMAS
     +              ,GLEAFMAS
     +              ,BLEAFMAS,AILCG,AILC,ZOLNC,RMATCTEM,RMATC
     +              ,AILCB,FLHRLOSS,GAVGLAI,GRWTHEFF,LYSTMMAS
     +              ,LYROTMAS,TYMAXLAI,VGBIOMAS,GAVGLTMS,GAVGSCMS
     +              ,STMHRLOS
     +              ,SLAI,BMASVEG,CMASVEGC,ROTHRLOS,LUCEMCOM,NFCANCMX
     +              ,FCANMX,ALVISC,ALNIRC
     +              ,NPP,NEP,HETRORES,AUTORES,SOILRESP,RM
     +              ,RG,NBP,LITRES,SOCRES,GPP,DSTCEMLV,DSTCEMLD
     +              ,LITRFALL,HUMIFTRS,VEGHGHT,ROOTDPTH,RML,RMS
     +              ,RMR,TLTRLEAF,TLTRSTEM,TLTRROOT,LEAFLITR,ROOTTEMP
     +              ,BURNAREA,PROBFIRE,LUCLTRIN,LUCSOCIN,TS,USEDAY
     +              ,THICEC,DPTHSOIL,FRACSUM,BAREFRAC,TODFRAC
     +              ,PANDAYS,LFSTATUS,COLDDAYS,SPINFAST
     +              ,GAVGLFMS, GAVGRTMS, GAVGSTMS, GAVGNPLF, GAVGNPST
     +              ,GAVGNPRT, CH4WET1, CH4WET2, WETFRAC, WETFRAC_S
     +              ,WETFDYN, CH4DYN1, CH4DYN2, PAIC, SLAIC


      PARAMETER (L2=LAT/2)
      REAL RACP(L2),PG(L2),SIA(L2),RAD(L2),PGSSIN2(L2)
C
      INTEGER  ILG, IL1, IL2, L2MAX, NOL2PFTS(IC), IDAY, JK

      COMMON /CTEM13/ ILG, IL1, IL2, L2MAX, NOL2PFTS, IDAY, JK
C
      REAL   FSNOWARY(LON,LAT),  TCANOARY(LON,LAT),   TCANSARY(LON,LAT),
     1  TBARCARY(LON,LAT,IG),                 TBARCSARY(LON,LAT,IG),
     2  TBARGARY(LON,LAT,IG),                 TBARGSARY(LON,LAT,IG),
     3 THLIQCARY(LON,LAT,IG),                 THLIQGARY(LON,LAT,IG),
     4    ANCSARY(LON,LAT,ICC),                    ANCGARY(LON,LAT,ICC),
     5   RMLCSARY(LON,LAT,ICC),                   RMLCGARY(LON,LAT,ICC),
     6   TBARARY(LON,LAT,IG),     TAARY(LON,LAT), THICECARY(LON,LAT,IG)
C
      REAL FCANMXARY(LON,LAT,IC+1),      ZOLNCARY(LON,LAT,IC),
     1         AILCARY(LON,LAT,IC),     CMASVGARY(LON,LAT,IC),
     2     ALVISCARY(LON,LAT,IC+1),   ALNIRCARY(LON,LAT,IC+1),
     3     RMATCARY(LON,LAT,IC,IG)
C
      REAL   AILCGARY(LON,LAT,ICC),     SLAIARY(LON,LAT,ICC),
     1  RMATCTMARY(LON,LAT,ICC,IG),     PAICARY(LON,LAT,IC),
     2        SLAICARY(LON,LAT,IC)   
C
      REAL     CVEGARY(LON,LAT),   CDEBARY(LON,LAT),   CHUMARY(LON,LAT),
     1         CLAIARY(LON,LAT),   CFNPARY(LON,LAT),   CFNEARY(LON,LAT),
     2         CFHRARY(LON,LAT),   CFARARY(LON,LAT),   CFSRARY(LON,LAT),
     3         CFGPARY(LON,LAT),   CFNBARY(LON,LAT),   CFFVARY(LON,LAT),
     4         CFLCARY(LON,LAT),   CFLLARY(LON,LAT),   CFLSARY(LON,LAT),
     5         CBRNARY(LON,LAT),   CFSCARY(LON,LAT),   CFHTARY(LON,LAT),
     6         CFLTARY(LON,LAT),   CFLRARY(LON,LAT),   CFFDARY(LON,LAT)
C
      REAL     CFRGARY(LON,LAT),   CFRMARY(LON,LAT),   CVGLARY(LON,LAT),
     1         CVGSARY(LON,LAT),   CVGRARY(LON,LAT),   CFNLARY(LON,LAT),
     2         CFNSARY(LON,LAT),   CFNRARY(LON,LAT),   CH4HARY(LON,LAT),
     3         CH4NARY(LON,LAT),   WFRAARY(LON,LAT),   CW1DARY(LON,LAT),
     4         CW2DARY(LON,LAT)
C

      COMMON /CTEM14/ FSNOWARY,TCANOARY,TCANSARY
     +              ,TBARCARY,TBARCSARY,TBARGARY,TBARGSARY
     +              ,THLIQCARY,THLIQGARY,ANCSARY,ANCGARY
     +              ,RMLCSARY,RMLCGARY,TBARARY,TAARY,THICECARY
     +              ,FCANMXARY,ZOLNCARY,AILCARY,CMASVGARY
     +              ,ALVISCARY,ALNIRCARY,RMATCARY
     +              ,AILCGARY,SLAIARY,RMATCTMARY
     +              ,CVEGARY,CDEBARY,CHUMARY
     +              ,CLAIARY,CFNPARY,CFNEARY
     +              ,CFHRARY,CFARARY,CFSRARY
     +              ,CFGPARY,CFNBARY,CFFVARY,CFFDARY
     +              ,CFLCARY,CFLLARY,CFLSARY,CBRNARY 
     +              ,CFRGARY, CFRMARY, CVGLARY, CVGSARY
     +              ,CVGRARY, CFNLARY, CFNSARY, CFNRARY
     +              ,CH4HARY, CH4NARY, WFRAARY, CW1DARY
     +              ,CW2DARY
     +              ,CFSCARY, CFHTARY, CFLTARY, CFLRARY
     +              ,PAICARY, SLAICARY


cxxx #endif

c =====================================================================

