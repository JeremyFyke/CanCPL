#include "CPP_I"
#include "CPP_I_ocean"

c=================== include file "carbon_daily.h" =======================

c
c arrays for keeping daily-mean values from previous day
c

#ifdef biotic

      common /biodayav/  bkt_pdav(imt,jmt,km)
     $,                  bts_pdav(imt,jmt)
     $,                  bns_pdav(imt,jmt)
     $,                  bkt_cdav(imt,jmt,km)
     $,                  bts_cdav(imt,jmt)
     $,                  bns_cdav(imt,jmt)
     $,                  bkt_pdavo(imt,jmt,km)
     $,                  bkt_cdavo(imt,jmt,km)
# if defined bio_boxatm || defined bio_climate_concentrations \
                        || defined bio_climate_emissions

     $,                  bpco2_pdav, bpco2_cdav
# endif

      real            bkt_pdav
     $,               bts_pdav
     $,               bns_pdav
     $,               bkt_cdav
     $,               bts_cdav
     $,               bns_cdav
     $,               bkt_pdavo
     $,               bkt_cdavo
# if defined bio_boxatm || defined bio_climate_concentrations \
                        || defined bio_climate_emissions

     $,               bpco2_pdav, bpco2_cdav
# endif

#endif

