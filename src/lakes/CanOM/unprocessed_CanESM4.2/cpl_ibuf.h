c====================== include file "cpl_ibuf.h" =========================


      INTEGER ibuf_OCDATA(8)
      INTEGER ibuf_MSG(8)
      INTEGER ibuf_CTRL(8)


      INTEGER ibuf_OGT(8)
      INTEGER ibuf_GC(8)
      INTEGER ibuf_SIC(8),  ibuf_SNO(8), ibuf_SICN(8)
      INTEGER ibuf_OUFS(8), ibuf_OVFS(8)
      INTEGER ibuf_UOC(8),  ibuf_VOC(8)
      INTEGER ibuf_OBEI(8)
      INTEGER ibuf_OBEG(8), ibuf_OBWG(8)
      INTEGER ibuf_ROFO(8)
      INTEGER ibuf_RES(8)


      INTEGER ibuf_YGWO(8)
      INTEGER ibuf_YGWS(8)
      INTEGER ibuf_YSWO(8)
      INTEGER ibuf_YSWS(8)
      INTEGER ibuf_YSWI(8)
      INTEGER ibuf_YDEP(8)


      INTEGER ibuf_OGT_O(8)
      INTEGER ibuf_OUFS_O(8), ibuf_OVFS_O(8)
      INTEGER ibuf_OBEA_O(8), ibuf_OBWA_O(8)
      INTEGER ibuf_SLT(8)
      INTEGER ibuf_SST2(8)
      INTEGER ibuf_HBLM(8)
      INTEGER ibuf_UOC_O(8),  ibuf_VOC_O(8)
      INTEGER ibuf_OBEI_O(8)

      INTEGER ibuf_OFSG(8),ibuf_PMSL(8),ibuf_SWMX(8)
      INTEGER ibuf_XCO2(8),ibuf_FCOK(8)
      INTEGER ibuf_FCO2(8)

      INTEGER ibuf_QSOL_O(8), ibuf_P_O(8), ibuf_XKW_O(8)
      INTEGER ibuf_XCO2_O(8), ibuf_FCOO_O(8), ibuf_SICN_O(8)

#ifdef coupler_aerosols
      INTEGER ibuf_NAOD(8)
#endif
#ifdef coupler_ctem
      INTEGER, DIMENSION(8) :: ibuf_TBAR, ibuf_FSNOW, ibuf_TCANO,
     +      ibuf_TCANS, ibuf_TBARC, ibuf_TBARCS, ibuf_TBARG,
     +      ibuf_TBARGS, ibuf_THLIQC, ibuf_THLIQG, ibuf_ANCS, ibuf_ANCG,
     +      ibuf_RMLCS, ibuf_RMLCG, ibuf_TA, ibuf_THICEC

      INTEGER, DIMENSION(8) :: ibuf_FCANMXARY, ibuf_ZOLNCARY,
     +      ibuf_AILCARY, ibuf_CMASVGARY, ibuf_ALVISCARY,
     +      ibuf_ALNIRCARY, ibuf_CURFRAC, ibuf_AILCGARY,
     +      ibuf_SLAIARY, ibuf_RMATCARY, ibuf_RMATCTMARY,
     +      ibuf_PAICARY, ibuf_SLAICARY
#endif


      COMMON /CIBUF/ ibuf_OCDATA,ibuf_MSG,ibuf_CTRL
     +      ,ibuf_OGT,ibuf_GC,ibuf_SIC,ibuf_SNO,ibuf_SICN
     +      ,ibuf_OUFS,ibuf_OVFS,ibuf_UOC,ibuf_VOC
     +      ,ibuf_OBEI,ibuf_OBEG,ibuf_OBWG
     +      ,ibuf_ROFO,ibuf_RES
     +      ,ibuf_YGWO,ibuf_YGWS,ibuf_YSWO
     +      ,ibuf_YSWS,ibuf_YSWI,ibuf_YDEP
     +      ,ibuf_OGT_O,ibuf_OUFS_O,ibuf_OVFS_O
     +      ,ibuf_OBEA_O,ibuf_OBWA_O,ibuf_SLT,ibuf_SST2,ibuf_HBLM
     +      ,ibuf_UOC_O,ibuf_VOC_O,ibuf_OBEI_O
     +      ,ibuf_OFSG,ibuf_PMSL,ibuf_SWMX
     +      ,ibuf_XCO2,ibuf_FCOK,ibuf_FCO2
     +      ,ibuf_QSOL_O,ibuf_P_O,ibuf_XKW_O
     +      ,ibuf_XCO2_O,ibuf_FCOO_O,ibuf_SICN_O
#ifdef coupler_ctem
     +      ,ibuf_TBAR,ibuf_FSNOW,ibuf_TCANO
     +      ,ibuf_TCANS, ibuf_TBARC, ibuf_TBARCS, ibuf_TBARG
     +      ,ibuf_TBARGS, ibuf_THLIQC, ibuf_THLIQG, ibuf_ANCS, ibuf_ANCG
     +      ,ibuf_RMLCS, ibuf_RMLCG, ibuf_TA, ibuf_THICEC
     +      ,ibuf_FCANMXARY, ibuf_ZOLNCARY
     +      ,ibuf_AILCARY, ibuf_CMASVGARY, ibuf_ALVISCARY
     +      ,ibuf_ALNIRCARY, ibuf_CURFRAC, ibuf_AILCGARY
     +      ,ibuf_SLAIARY, ibuf_RMATCARY, ibuf_RMATCTMARY
     +      ,ibuf_SLAICARY, ibuf_PAICARY
#endif


c =====================================================================

