#include "CPP_I"
#include "CPP_I_ocean"

      subroutine time_average_initialize
#include "top.h"
c====================================================================
c
c                  subroutine time_average_initialize
c
c   Purpose:  Initialize the fields for time-averaging
c   _______   
c
c   History:  Written by Gokhan Danabasoglu
c   _______   April 9, 1996
c
c   Modified: WGL May 11/98 to help avoid memory stride problems           
c====================================================================


#include "param.h"
#include "ccc_time_avg.h"
c
#if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
# include "carbon_bio_diag_2D.h"
#endif
#ifdef biotic
# if defined bio_varChlN || defined bio_diag_limgrowth \
                         || defined bio_diag_exportfluxes \
                         || defined bio_diag_photolight
#  include "biosource.h"
#  include "carbon_bio_diag_3D.h"
# endif
#endif
c
#include "switch.h"


      integer i, j, k, n, nl, lr


      R_START_
#include "start.h" /* This contains executable statements */


      do 20 j=1,jmt
        do 10 i=1,imt
          psi_time_avg(i,j) = c0
#if defined freezecheck
          do 8 nl = 1,nlfrz
             tadjst(i,j,nl) = c0
   8      continue
#endif
#ifdef abiotic
          pco2surf_tavg(i,j) = c0
          dpco2_tavg(i,j) = c0
          co2ex_tavg(i,j) = c0
          c14ex_tavg(i,j) = c0
          co2ep_tavg(i,j) = c0
          c14ep_tavg(i,j) = c0
          phold_tavg(i,j) = c0
#endif  /* abiotic */
c
#ifdef biotic
          pco2surf_tavg(i,j) = c0
          dpco2_tavg(i,j) = c0
          co2ex_tavg(i,j) = c0
          co2ep_tavg(i,j) = c0
          co2tf_tavg(i,j) = c0
          alkep_tavg(i,j) = c0
c   WGL Mar 10/10 put back 5 virutal fluxes!
c   WGL Nov 2/09 comment out 5 virtual fluxes from output
          bniep_tavg(i,j) = c0
          bphep_tavg(i,j) = c0
          bzoep_tavg(i,j) = c0
          bdeep_tavg(i,j) = c0
#ifdef bio_varChlN
          bchep_tavg(i,j) = c0
#endif
          phold_tavg(i,j) = c0
c
          btotp_tavg(i,j) = c0
          bexpp_tavg(i,j) = c0
          bgrzz_tavg(i,j) = c0
          bspon_tavg(i,j) = c0
          bscac_tavg(i,j) = c0
          bexpc_tavg(i,j) = c0
c
          bjnit_tavg(i,j) = c0
          bjphy_tavg(i,j) = c0
          bjzoo_tavg(i,j) = c0
          bjdet_tavg(i,j) = c0
#ifdef bio_varChlN
          bjchl_tavg(i,j) = c0
#endif
          bjdic_tavg(i,j) = c0
          bjalk_tavg(i,j) = c0
          bjcac_tavg(i,j) = c0
c
          bjnp_tavg(i,j)  = c0
          bjpd_tavg(i,j)  = c0
          bjpn_tavg(i,j)  = c0
#ifdef bio_Paggr
          bjpagg_tavg(i,j)= c0
#endif
c
          bjzn_tavg(i,j)  = c0
          bjzd_tavg(i,j)  = c0
#ifdef bio_zoo_mort2
          bjzd2_tavg(i,j) = c0
#endif
c
          bjdn_tavg(i,j)  = c0
          bjpon_tavg(i,j) = c0
c
#ifdef bio_N2fix
          bn2fixs_tavg(i,j) = c0
#endif
#ifdef bio_N2fixpr
          bn2fixs_tavg(i,j) = c0
          bjn2f_tavg(i,j) = c0
#endif
c
#ifdef bio_varChlN
          bjnch_tavg(i,j) = c0
          bjrlx_tavg(i,j) = c0
#endif


#ifdef bio_diag_limgrowth
          bnil_tavg (i,j) = c0
          blil_tavg (i,j) = c0
          bfel_tavg (i,j) = c0
#endif


#ifdef bio_diag_photolight
          a_dayl_tavg (i,j) = c0
#endif


#ifdef bio_diag_efratio
          bfrat_tavg(i,j)   = c0
          berat_tavg(i,j)   = c0
#endif


#endif  /* biotic */
c
#ifdef bioticOCMIP2
          pco2surf_tavg(i,j) = c0
          dpco2_tavg(i,j)  = c0
          co2ex_tavg(i,j)  = c0
          o2ex_tavg(i,j)   = c0
          co2ep_tavg(i,j)  = c0
          o2ep_tavg(i,j)   = c0
          alkep_tavg(i,j)  = c0
          po4ep_tavg(i,j)  = c0
          dopep_tavg(i,j)  = c0
          phold_tavg(i,j)  = c0
#endif  /* bioticOCMIP2 */


#ifdef cfc1112
          cfc11ex_tavg(i,j)  = c0
          cfc12ex_tavg(i,j)  = c0
          cfc11ep_tavg(i,j)  = c0
          cfc12ep_tavg(i,j)  = c0
#endif  /* cfc1112 */


  10    continue
#ifdef freezecheck
        tadtim(j) = c0
#endif
  20  continue


c     do 100 n=1,nt
c       do 90 j = 1,jmt
      do 100 j = 1,jmt
        do 90 n=1,nt     
          do 80 k = 1,km
            do 70 i=1,imt
              tr_time_avg(i,k,n,j) = c0
  70        continue
  80      continue
  90    continue
 100  continue


c
c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection
c----------------add for rh file -----------------------
#ifdef rhs_avg
      do 141 n=1,nt
        do 131 lr=1,nrhs
          do 121 j=1,jmt
            do 111 k=1,km
              do 101 i=1,imt
                rhs_time_avg(i,k,j,lr,n) = c0
 101          continue
 111        continue
 121      continue
 131    continue
 141  continue
#endif
c-------------------------------------------------------


c    WGL Feb 08/07 End of Insert CAIMOD code



c     do 200 k=1,km
c       do 190 j=1,jmt
      do 200 j=1,jmt
        do 182 k=1,km 
          do 180 i=1,imt
            u_time_avg(i,k,j) = c0
            v_time_avg(i,k,j) = c0
#ifdef isopycmix
            ui_time_avg(i,k,j) = c0
            vi_time_avg(i,k,j) = c0
#endif
#ifdef abiotic
            alk_tavg(i,k,j) = c0
            dc14ocn_tavg(i,k,j) = c0
#endif
#ifdef biotic
# ifdef bio_varChlN
            bthbalz_tavg(i,k,j)   = c0
            bthchlnz_tavg(i,k,j)  = c0
            rhochlz_tavg(i,k,j)   = c0
            balphathz_tavg(i,k,j) = c0
# endif
# ifdef bio_diag_exportfluxes
            bcafz_tavg(i,k,j)  = 0.0
            bponfz_tavg(i,k,j) = 0.0
# endif
#endif
 180      continue
 182    continue

#ifdef bio_diag_photolight
        do 192 k=1,km
          do 190 i=1,imt
            bktdz_tavg(i,k,j)   = c0
            basdz_tavg(i,k,j)   = c0
            bimstdz_tavg(i,k,j) = c0
            bimsbdz_tavg(i,k,j) = c0
            simstdz_tavg(i,k,j) = c0
            simsbdz_tavg(i,k,j) = c0
 190      continue
 192    continue
#endif

 200  continue


        do 191 j=1,jmt
          do 181 i=1,imt
            hblt_time_max(i,j) = c0
 181      continue
 191    continue


#ifdef bio_diag_limgrowth
c     do k=1,lev_eu
c       do j=1,jmt
      do j=1,jmt
        do k=1,lev_eu
         do i=1,imt
             bnilz_tavg(i,k,j)   = c0
             blilz_tavg(i,k,j)   = c0
             bfelz_tavg(i,k,j)   = c0
          enddo
       enddo
      enddo
#endif


      time_avg_norm = c0     


#include "fini.h"
      R_FINI_
      return
      end



      subroutine coupler_time_average_initialize
#include "top.h"


#ifdef coupler_cgcm
c====================================================================
c
c                  subroutine coupler_time_average_initialize
c
c   Purpose:  Initialize the fields for time-averaging in coupler mode
c====================================================================


#include "param.h"
#include "ccc_time_avg.h"
#if defined biotic
# include "carbon_bio_diag_2D.h"
#endif



      integer i, j, k, n, nl, lr


      R_START_
#include "start.h" /* This contains executable statements */
# ifdef freezecheck
       do 20 j=1,jmt
         do 10 i=1,imt
           do 8 nl = 1,nlfrz
             tadjst2(i,j,nl) = c0
   8      continue
  10    continue


       tadtim2(j) = c0
  20  continue
# endif


      do 100 j=1,jmt
        do 90 n=1,nt
          do 80 k=1,km
            do 70 i=1,imt
              tr_time2_avg(i,k,n,j) = c0
  70        continue
  80      continue
  90    continue
 100  continue


#ifdef biotic
      do  j=1,jmt
         do  i=1,imt
            co2ex_time2_avg(i,j) = 0.0
         enddo
      enddo
#endif



      do 200 j=1,jmt
        do 190 k=1,km
          do 180 i=1,imt
            u_time2_avg(i,k,j) = c0
            v_time2_avg(i,k,j) = c0
 180      continue
 190    continue
 200  continue

      do 300 j=1,jmt
          do 280 i=1,imt
            sst2_time2_avg(i,j) = c0
            hblt_time2_max(i,j) = c0
 280      continue
 300  continue


#endif 
#include "fini.h"
      R_FINI_
      return
      end


      subroutine time_average_slab (j) 
#include "top.h"


c====================================================================
c
c                  subroutine time_average_slab
c
c   Purpose:  Accumulate the slab fields to be time averaged
c   _______   
c
c   History:  Written by Gokhan Danabasoglu
c   _______   April 9, 1996
c           
c   Modified  May 11/98 WGL ro swap j,k indicies to avoid memory striding
c====================================================================



#include "param.h"
#include "ccc_time_avg.h"
#include "scalar.h"
#ifdef abiotic
# include "abiotic.h"
#endif
#if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
# include "carbon_bio_diag_2D.h"
# include "carbon_ph.h"
# include "cregin.h"
# include "levind.h"
#endif
#ifdef biotic
# if defined bio_varChlN || defined bio_diag_limgrowth \
                         || defined bio_diag_exportfluxes \
                         || defined bio_diag_photolight
#  include "biosource.h"
#  include "carbon_bio_diag_3D.h"
# endif
#endif
#include "cdiag.h"
#include "cvbc.h"
#if defined kmix 
# include "cvmix.h"
# endif 

#include "slabs.h"
#include "switch.h"


      integer i,j, k, n, ntm, lr


      R_START_
#include "start.h" /* This contains executable statements */
c     make sure that the time level always corresponds to "tau".
c     however, "w(i,k)" is based on intermediate level horizontal velocity
c     divergence if mixed time step.


      ntm = nc
      if (mxpas2)  ntm = nm


#ifdef abiotic
c Calculate alk_s_srefm (in msu) for the alkalinity field
c
      alk_s_srefm = alk_sref/(ocn_ref_salinity*r1000)
#endif


#ifdef holefilling_global
      do 50 n=1,2
#else
      do 50 n=1,nt
#endif
        do 40 k=1,km
          do 30 i=2,imtm1
c           tr_time_avg(i,k,n,j) = tr_time_avg(i,k,n,j) 
c    >                            + t(i,k,jc,ntm,n)


            tr_time_avg(i,k,n,j) = tr_time_avg(i,k,n,j)
     >                           + ta(i,k,n)


#ifdef coupler_cgcm
            tr_time2_avg(i,k,n,j) = tr_time2_avg(i,k,n,j)
     >                           + ta(i,k,n)
#endif
  30      continue
  40    continue
  50  continue


c
c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection
c
c --------------------------- add for rh file --------------
#ifdef rhs_avg
      do 61 n=1,nt
        do 51 lr=1,nrhs
          do 41 k=1,km
            do 31 i=2,imtm1
              rhs_time_avg(i,k,j,lr,n)=rhs_time_avg(i,k,j,lr,n)
     $                                +ra(i,k,lr,n)
  31        continue
  41      continue
  51    continue
  61  continue
#endif
c ----------------------------------------------------------
c    WGL Feb 08/07  End of Insert CAIMOD code



      do 95 k=1,km
        do 90 i=2,imtm1
c
c  WGL Oct 15/03  summing u(i,k,jc,ntm) is for total velocity
c                 summing ua(i,k)  is for baroclinic velocity
c
          u_time_avg(i,k,j) = u_time_avg(i,k,j) + u(i,k,jc,ntm)
          v_time_avg(i,k,j) = v_time_avg(i,k,j) + v(i,k,jc,ntm)
c         u_time_avg(i,k,j) = u_time_avg(i,k,j) + ua(i,k)
c         v_time_avg(i,k,j) = v_time_avg(i,k,j) + va(i,k)
#ifdef coupler_cgcm
c         u_time2_avg(i,k,j) = u_time2_avg(i,k,j) + ua(i,k)
c         v_time2_avg(i,k,j) = v_time2_avg(i,k,j) + va(i,k)
          u_time2_avg(i,k,j) = u_time2_avg(i,k,j) + u(i,k,jc,ntm)
          v_time2_avg(i,k,j) = v_time2_avg(i,k,j) + v(i,k,jc,ntm)
#endif
#ifdef isopycmix
          ui_time_avg(i,k,j) = ui_time_avg(i,k,j) + uisop(i,k)
          vi_time_avg(i,k,j) = vi_time_avg(i,k,j) + visopn(i,k)
#endif
#ifdef biotic
# ifdef bio_varChlN
          bthbalz_tavg(i,k,j)   = bthbalz_tavg(i,k,j)
     $                    + (bthbalz(i,k) / bth_m_N )
          bthchlnz_tavg(i,k,j)  = bthchlnz_tavg(i,k,j)
     $                    + (bthchlnz(i,k)/ bth_m_N )
          rhochlz_tavg(i,k,j)   = rhochlz_tavg(i,k,j)
     $                    + (rhochlz(i,k) / bth_m_N )
          balphathz_tavg(i,k,j) = balphathz_tavg(i,k,j) + balphathz(i,k)
# endif
# ifdef bio_diag_exportfluxes
          bcafz_tavg(i,k,j)  =  bcafz_tavg(i,k,j) +  bcafz(i,k)
          bponfz_tavg(i,k,j) = bponfz_tavg(i,k,j) + bponfz(i,k)
# endif
#endif
  90    continue
  95  continue
#ifdef biotic
# ifdef bio_diag_photolight
      do k = 1,lev_eu
        do i = 2,imtm1
          bktdz_tavg(i,k,j)   = bktdz_tavg(i,k,j)   + a_bk_t(i,k)
          basdz_tavg(i,k,j)   = basdz_tavg(i,k,j)   + a_bas(i,k)
          bimstdz_tavg(i,k,j) = bimstdz_tavg(i,k,j) + a_bimst(i,k)
          bimsbdz_tavg(i,k,j) = bimsbdz_tavg(i,k,j) + a_bimsb(i,k)
          simstdz_tavg(i,k,j) = simstdz_tavg(i,k,j) + a_sbimst(i,k)
          simsbdz_tavg(i,k,j) = simsbdz_tavg(i,k,j) + a_sbimsb(i,k)
        enddo
      enddo 
# endif
#endif

#ifdef coupler_cgcm
        do 91 i=1,imt
          sst2_time2_avg(i,j) = sst2_time2_avg(i,j) +
     $     (ta(i,1,1)+273.16)**2
# if defined kmix 
          hblt_time_max(i,j) = max(hblt_time_max(i,j),hblt(i,j))
          hblt_time2_max(i,j) = max(hblt_time2_max(i,j),hblt(i,j))
# endif
 91       continue
#endif


#ifdef gm_2d_thickness
      do i = 2,imc
         gm2d_time_avg(i,j) = gm2d_time_avg(i,j) + gm_2d(i)
      enddo
      gm2d_time_avg(imt,j) = gm2d_time_avg(2,j)
      gm2d_time_avg(1,j)   = gm2d_time_avg(imc,j)
#endif



#ifdef bio_diag_limgrowth
      do k = 1,lev_eu
         do i = 2,imtm1
            bnilz_tavg(i,k,j)  = bnilz_tavg(i,k,j)  + bnilz(i,k)
            blilz_tavg(i,k,j)  = blilz_tavg(i,k,j)  + blilz(i,k)
            bfelz_tavg(i,k,j)  = bfelz_tavg(i,k,j)  + bfelz(i,k)
         enddo
      enddo
#endif


#ifdef abiotic
      do 580 k = 1,km
         do 570 i=2,imtm1
            alk_tavg(i,k,j) = alk_tavg(i,k,j)
     >                        + alk_s_srefm*(t(i,k,jc,ntm,2)+0.035)


 570     continue
 580  continue


      do 600 i=2,imtm1
         do 590 k = 1,kmt(i,j)


            dc14ocn_tavg(i,k,j) = dc14ocn_tavg(i,k,j)
     >            + c1000 * ( (t(i,k,jc,ntm,4)/r14_std) /
     >        (t(i,k,jc,ntm,3)+1.e-20*msklnd(i,j) ) - c1) * mskocn(i,j)


 590     continue
 600  continue


#endif  /* abiotic */



      do 690 i=2,imtm1
#ifdef abiotic
          pco2surf_tavg(i,j) = pco2surf_tavg(i,j) + pco2surf(i,j)
          dpco2_tavg(i,j)    = dpco2_tavg(i,j)    + dpco2(i,j)
          co2ex_tavg(i,j)    = co2ex_tavg(i,j)    + co2ex(i,j)
          c14ex_tavg(i,j)    = c14ex_tavg(i,j)    + c14ex(i,j)
          co2ep_tavg(i,j)    = co2ep_tavg(i,j)    + co2ep(i,j)
          c14ep_tavg(i,j)    = c14ep_tavg(i,j)    + c14ep(i,j)
          phold_tavg(i,j)    = phold_tavg(i,j)  + phold(i,j)*mskocn(i,j)
#endif
c
#ifdef biotic
          pco2surf_tavg(i,j) = pco2surf_tavg(i,j) + pco2surf(i,j)
          dpco2_tavg(i,j)    = dpco2_tavg(i,j)    + dpco2(i,j)


          co2ex_tavg(i,j)    = co2ex_tavg(i,j)    + co2ex(i,j)


# ifdef coupler_cgcm
          co2ex_time2_avg(i,j) = 
     $                    co2ex_time2_avg(i,j)    + co2ex(i,j)
# endif


          co2ep_tavg(i,j)    = co2ep_tavg(i,j)    + co2ep(i,j)
          co2tf_tavg(i,j)    = co2tf_tavg(i,j)    + co2tf(i,j)
          alkep_tavg(i,j)    = alkep_tavg(i,j)    + alkep(i,j)
c     WGL Mar 10/10 ignore comment below, put them back!
c     WGL Nov 2/09 5 virtual fluxes that are not output are
c         commented out 
          bniep_tavg(i,j)    = bniep_tavg(i,j)    + bniep(i,j)
          bphep_tavg(i,j)    = bphep_tavg(i,j)    + bphep(i,j)
          bzoep_tavg(i,j)    = bzoep_tavg(i,j)    + bzoep(i,j)
          bdeep_tavg(i,j)    = bdeep_tavg(i,j)    + bdeep(i,j)
# ifdef bio_varChlN
         bchep_tavg(i,j)    = bchep_tavg(i,j)    + bchep(i,j)
# endif
          phold_tavg(i,j)    = phold_tavg(i,j)  + phold(i,j)*mskocn(i,j)
c
          btotp_tavg(i,j)    = btotp_tavg(i,j)    + btotp(i,j)
          bexpp_tavg(i,j)    = bexpp_tavg(i,j)    + bexpp(i,j)
          bgrzz_tavg(i,j)    = bgrzz_tavg(i,j)    + bgrzz(i,j)
          bspon_tavg(i,j)    = bspon_tavg(i,j)    + bspon(i,j)
          bscac_tavg(i,j)    = bscac_tavg(i,j)    + bscac(i,j)
          bexpc_tavg(i,j)    = bexpc_tavg(i,j)    + bexpc(i,j)
c
          bjnit_tavg(i,j)    = bjnit_tavg(i,j)    + bjnit(i,j)
          bjphy_tavg(i,j)    = bjphy_tavg(i,j)    + bjphy(i,j)
          bjzoo_tavg(i,j)    = bjzoo_tavg(i,j)    + bjzoo(i,j)
          bjdet_tavg(i,j)    = bjdet_tavg(i,j)    + bjdet(i,j)
# ifdef bio_varChlN
          bjchl_tavg(i,j)    = bjchl_tavg(i,j)    + bjchl(i,j)
# endif
          bjdic_tavg(i,j)    = bjdic_tavg(i,j)    + bjdic(i,j)
          bjalk_tavg(i,j)    = bjalk_tavg(i,j)    + bjalk(i,j)
          bjcac_tavg(i,j)    = bjcac_tavg(i,j)    + bjcac(i,j)
c
          bjnp_tavg(i,j)     = bjnp_tavg(i,j)     + bjnp(i,j)
          bjpd_tavg(i,j)     = bjpd_tavg(i,j)     + bjpd(i,j)
          bjpn_tavg(i,j)     = bjpn_tavg(i,j)     + bjpn(i,j)
# ifdef bio_Paggr
          bjpagg_tavg(i,j)   = bjpagg_tavg(i,j)   + bjpagg(i,j)
# endif
c
          bjzn_tavg(i,j)     = bjzn_tavg(i,j)     + bjzn(i,j)
          bjzd_tavg(i,j)     = bjzd_tavg(i,j)     + bjzd(i,j)
# ifdef bio_zoo_mort2
          bjzd2_tavg(i,j)    = bjzd2_tavg(i,j)    + bjzd2(i,j)
# endif
c
          bjdn_tavg(i,j)     = bjdn_tavg(i,j)     + bjdn(i,j)
          bjpon_tavg(i,j)    = bjpon_tavg(i,j)    + bjpon(i,j)
c
# ifdef bio_N2fix
          bn2fixs_tavg(i,j)  = bn2fixs_tavg(i,j)  + bn2fixs(i,j)
# endif
# ifdef bio_N2fixpr
          bn2fixs_tavg(i,j)  = bn2fixs_tavg(i,j)  + bn2fixs(i,j)
          bjn2f_tavg(i,j)    = bjn2f_tavg(i,j)    + bjn2f(i,j)
# endif
# ifdef bio_varChlN
          bjnch_tavg(i,j)     = bjnch_tavg(i,j)   + bjnch(i,j)
          bjrlx_tavg(i,j)     = bjrlx_tavg(i,j)   + bjrlx(i,j)
# endif
# ifdef bio_diag_limgrowth
          bnil_tavg (i,j)     = bnil_tavg (i,j)     + bnil (i,j)
          blil_tavg (i,j)     = blil_tavg (i,j)     + blil (i,j)
          bfel_tavg (i,j)     = bfel_tavg (i,j)     + bfel (i,j)
# endif
# ifdef bio_diag_photolight
          a_dayl_tavg(i,j)  = a_dayl_tavg(i,j)  + a_dayl(i,j)
# endif
#ifdef bio_diag_efratio
          bfrat_tavg(i,j)   = bfrat_tavg(i,j)   + bfrat(i,j)
          berat_tavg(i,j)   = berat_tavg(i,j)   + berat(i,j)
#endif
                                                  
#endif                                           
c         
#ifdef bioticOCMIP2
          pco2surf_tavg(i,j) = pco2surf_tavg(i,j) + pco2surf(i,j)
          dpco2_tavg(i,j)    = dpco2_tavg(i,j)    + dpco2(i,j)
          co2ex_tavg(i,j)    = co2ex_tavg(i,j)    + co2ex(i,j)
          o2ex_tavg(i,j)     = o2ex_tavg(i,j)     + o2ex(i,j)
          co2ep_tavg(i,j)    = co2ep_tavg(i,j)    + co2ep(i,j)
          o2ep_tavg(i,j)     = o2ep_tavg(i,j)     + o2ep(i,j)
          alkep_tavg(i,j)    = alkep_tavg(i,j)    + alkep(i,j)
          po4ep_tavg(i,j)    = po4ep_tavg(i,j)    + po4ep(i,j)
          dopep_tavg(i,j)    = dopep_tavg(i,j)    + dopep(i,j)
          phold_tavg(i,j)    = phold_tavg(i,j)  + phold(i,j)*mskocn(i,j)
#endif
c
#ifdef cfc1112
          cfc11ex_tavg(i,j)    = cfc11ex_tavg(i,j)    + cfc11ex(i,j)
          cfc12ex_tavg(i,j)    = cfc12ex_tavg(i,j)    + cfc12ex(i,j)
          cfc11ep_tavg(i,j)    = cfc11ep_tavg(i,j)    + cfc11ep(i,j)
          cfc12ep_tavg(i,j)    = cfc12ep_tavg(i,j)    + cfc12ep(i,j)
#endif
 690   continue



#include "fini.h"
      R_FINI_
      return
      end



      subroutine time_average_no_mult
#include "top.h"


c====================================================================
c
c                  subroutine time_average_no_mult
c
c   Purpose:  Accumulate those fields which are to be time-averaged 
c   _______   outside of the multitasking region and increment time
c             time-averaging counter, "time_avg_norm"
c
c   History:  This subroutine (time_average_final) was originally
c   _______   written by Gokhan Danabasoglu, on April 9, 1996, then
c             then modified by Nancy Norton, who split off the mass-
c             store writes of the time-averaged files into a 
c             separate subroutine.
c====================================================================


#include "param.h"
#include "ccc_time_avg.h"
#if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
# include "biosource.h"
# include "carbon_bio_diag_2D.h"
# include "carbon_ph.h"
# include "cregin.h"
#endif
#include "cdiag.h"
#include "ctmngr.h"
#include "emode.h"
#include "iounit.h"
#include "scalar.h"
#include "switch.h"
      integer i,j



      R_START_
#include "start.h" /* This contains executable statements */


c----------------------------------------------------
c     accumulate the barotropic stream function field
c----------------------------------------------------


      do 100 j=1,jmt
        do 90 i=1,imt     
          psi_time_avg(i,j) = psi_time_avg(i,j) + p(i,j,1)
  90    continue
 100  continue


c----------------------------------------------------
c     increment the time average normalization counter
c----------------------------------------------------


      time_avg_norm = time_avg_norm + c1


#include "fini.h"
      R_FINI_
      return
      end


      subroutine time_average_dump
#include "top.h"


c====================================================================
c
c                  subroutine time_average_dump
c
c   Purpose:  Compute the time averages of all the requested fields,
c   _______   then write out the time-averaged fields and re-initialize
c             the averaging fields.
c
c   History:  This subroutine was originally written by Gokhan 
c   _______   Danabasoglu, April 09, 1996, then modified by Nancy Norton
c             to split off the mass-store writes of the time-averaged
c             files into a separate subroutine.
c====================================================================
 
#include  "mpi_ocean.h"
#include  "timer.h"
#include  "param.h"
#include  "ccc_time_avg.h"
#if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
# include "carbon_bio_diag_2D.h"
#endif
#include  "cccma.h"
#include  "ctmngr.h"
#include  "emode.h"
#include  "iounit.h"
#include  "levind.h"
#include  "scalar.h"
#include  "switch.h"
#ifdef convectout
# if defined constvmix && !defined pwpmix
#  include "nconh.h"
# endif /* constvmix  AND NOT pwpmix */
# if defined kmix || defined pwpmix
#  include "cvmix.h"      
# endif /* kmix */
#endif  /* convectout */


#ifdef biotic
# if defined bio_varChlN || defined bio_diag_limgrowth \
                         || defined bio_diag_exportfluxes \
                         || defined bio_diag_photolight
#  include "biosource.h"
#  include "carbon_bio_diag_3D.h"
# endif
#endif


c-----------------------------
c     define local arrays here
c-----------------------------


      real ccc3tm(imt,jmt,km)
#ifdef biotic
      real ccc3eu(imt,jmt,lev_eu)
#endif
      real work (imt*km*nt*jmt)  ! must be as large as needed for join_time_data
      real ccc2tm(imt,jmt)


c
c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection


#if defined  rhs_gz || defined rhs_avg


      real ccc3rm(imt,jmt,km)
#endif



      integer i, j, k, n, nl, ktest, lr
      real fitt



      R_START_
#include "start.h" /* This contains executable statements */
c--------------------------------
c     Test for time_avg_norm = 0
c--------------------------------


      if (time_avg_norm .eq. c0) then
        stop ' ====> time_average_final: time_avg_norm is zero '
      endif


#ifdef using_mpi
        if (nnode > 1) then 
          TMR_START(tmrA(iTIME_AVE))
          call join_time_data(imt,         psi_time_avg, work)
          call join_time_data(imt*km*nt,   tr_time_avg,  work)
          call join_time_data(imt*km,      u_time_avg,   work)
          call join_time_data(imt*km,      v_time_avg,   work)
          call join_time_data(imt,      hblt_time_max,   work)
# ifdef abiotic
            call join_time_data(imt*km,    alk_tavg,     work)
            call join_time_data(imt*km,    dc14ocn_tavg, work)
# endif
# ifdef isopycmix
            call join_time_data(imt*km,    ui_time_avg,  work)
            call join_time_data(imt*km,    vi_time_avg,  work)
# endif
# ifdef freezecheck
            do nl = 1, nlfrz
              call join_time_data(imt,     tadjst,       work)
            enddo
# endif
          TMR_END(tmrA(iTIME_AVE))
        endif
#endif
      if (mynode .ne. 0) return


      if (stdout > 0) write (stdout,110) itt, time_avg_norm
 110  format (/,2x,' computing time averages at itt = ',i8,
     >        /,2x,' with time_avg_norm = ',e14.8)


 
c--------------------
c     Time averaging:
c--------------------
 
c----------------------------------------
c     write out the time-averaged fields
c----------------------------------------


        fitt = float(itt)


        if (stdout > 0) write (stdout,400) itt
 400    format (/,2x,' write time-averaged fields at itt = ',i8)


c
         plabel(31:55) = '                         '
         plabel(56:80) = '                         '
         call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
c


c----------------------------------------------------------
c     also, ensure cyclic boundary conditions,  if defined
c----------------------------------------------------------


        do 200 j=1,jmt
          do 190 i=2,imtm1
            psi_time_avg(i,j) = 1.0e-6*psi_time_avg(i,j)/time_avg_norm 
#if defined freezecheck 
            do 187 nl = 1,nlfrz
               tadjst(i,j,nl) = tadjst(i,j,nl) / tadtim(3)
  187       continue
#endif
 190      continue
          psi_time_avg(1,j)     = psi_time_avg(imtm1,j)
          psi_time_avg(imt,j)   = psi_time_avg(2,j)
#if defined freezecheck
          do 197 nl = 1,nlfrz
             tadjst(1,j,nl)     = tadjst(imtm1,j,nl) 
             tadjst(imt,j,nl)   = tadjst(2,j,nl)
  197     continue
#endif

 200    continue


c       copy over Data Description and other file header info from
c       input restart file (and add in ocean model time)


        !!!RTM
        write(stdout,*) "icccri: ",icccri," iunccco: ",iunccco
        call flush(stdout)
        !!!RTM
        call dahead(icccri,iunccco)


c       ----------------------------------------- Streamfunction
         plabel(1:35) = '    OCEAN BAROTROPIC STREAMFUNCTION'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(psi_time_avg,itt,4HPSIB,0,1)


c       ----------------------------------------- Temperature
          do 273 k = 1,km  
            do 272 j = 1,jmt
              do 271 i = 1,imt
                  ccc3tm(i,j,k) = 0.0
 271          continue
 272        continue
 273      continue


          do 278 j = 1,jmt
            do 275 i = 2,imtm1
               do 274 k = 1,kmt(i,j)
                 ccc3tm(i,j,k) = tr_time_avg(i,k,1,j)
     >                       / time_avg_norm + 273.16
 274           continue
 275        continue
#ifdef cyclic
            do 276 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
 276        continue
#endif
 278      continue


         plabel(1:35) = '    OCEAN TEMPERATURE              '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HTEMP,1)


c       ----------------------------------------- Salinity   
c         do 283 k = 1,km
c           do 282 j = 1,jmt
c             do 281 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c281          continue
c282        continue
c283      continue


          do 288 j = 1,jmt
            do 285 i = 2,imtm1
               do 284 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = tr_time_avg(i,k,2,j)
     >                        / time_avg_norm + 0.035
 284           continue
 285        continue
#ifdef cyclic
            do 286 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
#endif
 286        continue
 288      continue


         plabel(1:35) = '    OCEAN SALINITY                 '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HSALT,1)


#ifdef cfc1112
c
c       ----------------------------------------- CFC-11
c       do 1283 k = 1,km
c          do 1282 j = 1,jmt
c             do 1281 i = 1,imt
c                ccc3tm(i,j,k) = 0.0
c1281         continue
c1282      continue
c1283   continue


        do 1288 j = 1,jmt
           do 1285 i = 2,imtm1
              do 1284 k = 1,kmt(i,j)


                 ccc3tm(i,j,k) = tr_time_avg(i,k,3,j)
     >                        / time_avg_norm
 1284         continue
 1285      continue
# ifdef cyclic
           do 1286 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 1286      continue
 1288   continue

c

         plabel(1:35) = '    CFC11                          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HCF11,1)
c
c       ----------------------------------------- CFC-12
c
c       do 1293 k = 1,km
c          do 1292 j = 1,jmt
c             do 1291 i = 1,imt
c                ccc3tm(i,j,k) = 0.0
c1291         continue
c1292      continue
c1293   continue
        
        do 1298 j = 1,jmt
           do 1295 i = 2,imtm1
              do 1294 k = 1,kmt(i,j)


                 ccc3tm(i,j,k) = tr_time_avg(i,k,4,j)
     >                        / time_avg_norm
 1294         continue
 1295      continue
# ifdef cyclic
           do 1296 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 1296      continue
 1298   continue

c
         plabel(1:35) = '    CFC12                          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HCF12,1)

#endif /* cfc1112 */


#if defined abiotic || defined biotic || defined bioticOCMIP2
c
c       ----------------------------------------- Carbon (DIC)
c
c         do 403 k = 1,km
c           do 402 j = 1,jmt
c             do 401 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c401          continue
c402        continue
c403      continue

          do 408 j = 1,jmt
            do 405 i = 2,imtm1
               do 404 k = 1,kmt(i,j)

                ccc3tm(i,j,k) = tr_time_avg(i,k,3,j)
     >                        / time_avg_norm 
 404           continue
 405        continue
# ifdef cyclic
            do 406 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 406        continue
 408      continue

c
         plabel(1:35) = '    OCEAN CARBON ODIC              '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HODIC,1)


#endif  /* abiotic OR biotic OR bioticOCMIP2 */


#if defined abiotic && !defined run_future
c
c       ----------------------------------------- Radiocarbon (dic14)
c
c         do 413 k = 1,km
c           do 412 j = 1,jmt
c             do 411 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c411          continue
c412        continue
c413      continue

          do 418 j = 1,jmt
            do 415 i = 2,imtm1
               do 414 k = 1,kmt(i,j)

                ccc3tm(i,j,k) = tr_time_avg(i,k,4,j)
     >                        / time_avg_norm 
 414           continue
 415        continue
# ifdef cyclic
            do 416 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 416        continue
 418      continue

c

         plabel(1:35) = '    OCEAN RADIOCARBON DIC14        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HRADC,1)


c       ---------------------------------------Delta14C_ocean (dc14ocn)
c
c         do 613 k = 1,km
c           do 612 j = 1,jmt
c             do 611 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c611          continue
c612        continue
c613      continue


          do 618 j = 1,jmt
            do 615 i = 1,imt
               do 614 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = dc14ocn_tavg(i,k,j)
     >                        / time_avg_norm 
 614           continue
 615        continue
# ifdef cyclic
            do 616 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 616        continue
 618      continue

c

         plabel(1:35) = '    OCEAN DELTA_14C DC14OCN        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HDRCO,1)


#endif  /* abiotic AND NOT run_future */


#ifdef abiotic
c
c       ----------------------------------------- Alkalinity (alk)
c
c         do 423 k = 1,km
c           do 422 j = 1,jmt
c             do 421 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c421          continue
c422        continue
c423      continue

          do 428 j = 1,jmt
            do 425 i = 2,imtm1
               do 424 k = 1,kmt(i,j)
                  ccc3tm(i,j,k) = alk_tavg(i,k,j)
     >                        / time_avg_norm 
 424           continue
 425        continue
# ifdef cyclic
            do 426 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 426        continue
 428      continue

c
         plabel(1:35) = '    OCEAN ALKALINITY OALK          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HOALK,1)


#endif  /* abiotic */
c
#if defined biotic || defined bioticOCMIP2
c
c       ----------------------------------------- Alkalinity (ALK)
c
c         do 423 k = 1,km
c           do 422 j = 1,jmt
c             do 421 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c421          continue
c422        continue
c423      continue

          do 428 j = 1,jmt
            do 425 i = 2,imtm1
               do 424 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = tr_time_avg(i,k,4,j)
     >                        / time_avg_norm 
 424           continue
 425        continue
# ifdef cyclic
            do 426 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 426        continue
 428      continue

c

         plabel(1:35) = '    OCEAN ALKALINITY OALK          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HOALK,1)

#endif  /* biotic OR bioticOCMIP2 */

#ifdef biotic
c
c       ----------------------------------------- Nitrogen (N)
c
c         do 433 k = 1,km
c           do 432 j = 1,jmt
c             do 431 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c431          continue
c432        continue
c433      continue

          do 438 j = 1,jmt
            do 435 i = 2,imtm1
               do 434 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = tr_time_avg(i,k,5,j)
     >                        / time_avg_norm 
 434           continue
 435        continue
# ifdef cyclic
            do 436 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 436        continue
 438      continue

c
         plabel(1:35) = '    OCEAN NITROGEN ONIT            '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HONIT,1)

c
c       ----------------------------------------- Phytoplankton (P)
c
c         do 443 k = 1,lev_eu
c           do 442 j = 1,jmt
c             do 441 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c                 ccc3eu(i,j,k) = 0.0
c441          continue
c442        continue
c443      continue

          do 448 k = 1,km
            do 445 j = 1,jmt
               do 444 i=2,imtm1  
                  ccc3tm(i,j,k) = tr_time_avg(i,k,6,j)
     >                          / time_avg_norm 
 444           continue
               ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
               ccc3tm(imt,j,k) = ccc3tm(2,j,k)
 445        continue
 448      continue

c

         plabel(1:35) = '    OCEAN PHYTOPLANKTON OPHY       '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HOPHY,1)

c
c       ----------------------------------------- Zooplankton (Z)
c
c         do 453 k = 1,km
c           do 452 j = 1,jmt
c             do 451 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c451          continue
c452        continue
c453      continue

          do 458 k=1,km     
            do 455 j = 1,jmt
               do 454 i=2,imtm1        
                  ccc3tm(i,j,k) = tr_time_avg(i,k,7,j)
     >                          / time_avg_norm 
 454           continue
               ccc3tm(1,j,k)    = ccc3tm(imtm1,j,k)
               ccc3tm(imt,j,k)  = ccc3tm(2,j,k)
 455        continue
 458      continue

         plabel(1:35) = '    OCEAN ZOOPLANKTON OZOO         '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HOZOO,1)

c       ----------------------------------------- Detritus (D)
c
c         do 463 k = 1,km
c           do 462 j = 1,jmt
c             do 461 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c461          continue
c462        continue
c463      continue

          do 468 j = 1,jmt
            do 465 i = 2,imtm1
               do 464 k = 1,kmt(i,j)
                 ccc3tm(i,j,k) = tr_time_avg(i,k,8,j)
     >                        / time_avg_norm
 464           continue
 465        continue
# ifdef cyclic
            do 466 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 466        continue
 468      continue

         plabel(1:35) = '    OCEAN DETRITUS ODET            '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HODET,1)


#  ifdef bio_varChlN
c
c       ------------------------- Chlorophyll [g Chl/m^3]
c
c       do 473 k = 1,km
c          do 472 j = 1,jmt
c             do 471 i = 1,imt
c                ccc3tm(i,j,k) = 0.0
c471          continue
c472       continue
c473    continue
        
        do 478 k = 1,km     
           do 475 j = 1,jmt
              do 474 i = 2,imtm1    
                 ccc3tm(i,j,k) = tr_time_avg(i,k,9,j)
     >                         / time_avg_norm
 474          continue
              ccc3tm(1,j,k)    = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k)  = ccc3tm(2,j,k)
 475       continue
 476       continue
 478    continue

         plabel(1:35) = '    OCEAN CHLOROPHYLL OCHL         '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HOCHL,1)


#  endif
#endif  /* biotic */



#ifdef bioticOCMIP2
c
c       ----------------------------------------- Phosphate (PO4)
c
c         do 433 k = 1,km
c           do 432 j = 1,jmt
c             do 431 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c431          continue
c432        continue
c433      continue

          do 438 j = 1,jmt
            do 435 i = 2,imtm1
               do 434 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = tr_time_avg(i,k,5,j)
     >                        / time_avg_norm 
 434           continue
 435        continue
# ifdef cyclic
            do 436 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 436        continue
 438      continue

c
         plabel(1:35) = '    OCEAN PHOSPHATE PO4            '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4H PO4,1)

c
c       ----------------------------------------- DOP (DOP)
c
c         do 443 k = 1,km
c           do 442 j = 1,jmt
c             do 441 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c441          continue
c442        continue
c443      continue

          do 448 j = 1,jmt
            do 445 i = 2,imtm1
               do 444 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = tr_time_avg(i,k,6,j)
     >                        / time_avg_norm 
 444           continue
 445        continue
# ifdef cyclic
            do 446 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 446        continue
 448      continue
c
         plabel(1:35) = '    OCEAN DOP                      '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4H DOP,1)
c
c       ----------------------------------------- Oxygen (O2)
c
c         do 453 k = 1,km
c           do 452 j = 1,jmt
c             do 451 i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c451          continue
c452        continue
c453      continue

          do 458 j = 1,jmt
            do 455 i = 2,imtm1
               do 454 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = tr_time_avg(i,k,7,j)
     >                        / time_avg_norm 
 454           continue
 455        continue
# ifdef cyclic
            do 456 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
# endif
 456        continue
 458      continue
c
         plabel(1:35) = '    OCEAN OXYGEN BO2               '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4H BO2,1)

#endif  /* bioticOCMIP2 */


c
c       ----------------------------------------- U velocity 
 
        do 306 k=1,km 
          do 304 j=1,jmt
            do 302 i=2,imtm1
              ccc3tm(i,j,k)  = 0.01*u_time_avg(i,k,j)/time_avg_norm 
 302        continue
            ccc3tm(1,j,k)    = ccc3tm(imtm1,j,k)
            ccc3tm(imt,j,k)  = ccc3tm(2,j,k)
 304      continue
 306    continue

         plabel(1:35) = '    OCEAN ZONAL VELOCITY           '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4H   U,2)
c
c       ----------------------------------------- V velocity

        do 316 k=1,km 
          do 314 j=1,jmt  
            do 312 i=2,imtm1
              ccc3tm(i,j,k)  = 0.01*v_time_avg(i,k,j)/time_avg_norm
 312        continue
            ccc3tm(1,j,k)    = ccc3tm(imtm1,j,k)
            ccc3tm(imt,j,k)  = ccc3tm(2,j,k)
 314      continue
 316    continue

         plabel(1:35) = '    OCEAN MERIDIONAL VELOCITY      '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4H   V,2)

#ifdef isopycmix

c
c       --------------------------------- U isopycnal velocity
c

        do 326 k=1,km 
          do 324 j=1,jmt
            do 322 i=2,imtm1
              ccc3tm(i,j,k)  = 0.01*ui_time_avg(i,k,j)/time_avg_norm
 322        continue
            ccc3tm(1,j,k)    = ccc3tm(imtm1,j,k)
            ccc3tm(imt,j,k)  = ccc3tm(2,j,k)
 324      continue
 326    continue

         plabel(1:35) = '    OCEAN ZONAL ISOPYCNAL VEL      '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HUISO,2)

c
c       --------------------------------- V isopycnal velocity

        do 336 k=1,km 
          do 334 j=1,jmt 
            do 332 i=2,imtm1
              ccc3tm(i,j,k)  = 0.01*vi_time_avg(i,k,j)/time_avg_norm
 332        continue
            ccc3tm(1,j,k)    = ccc3tm(imtm1,j,k)
            ccc3tm(imt,j,k)  = ccc3tm(2,j,k)
 334      continue
 336    continue

         plabel(1:35) = '    OCEAN MERIDIONAL ISOPYCNAL VEL '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HVISO,2)


#endif  /* isopycmix */

c     ------ max mixed layer thickness defined by mixing scheme
c


         do j = 1,jmt
            do i = 1,imt
               ccc2tm(i,j) = hblt_time_max(i,j)*0.01
            enddo
# ifdef cyclic
              ccc2tm(1,j)   = ccc2tm(imtm1,j)
              ccc2tm(imt,j) = ccc2tm(2,j)
# endif
         enddo


c
         plabel(1:35) = '    MAX MIXED LAYER DEPTH          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HHBLM,0,1)


#ifdef gm_2d_thickness
c       ---------------------------- gm 2D thickness diff coeff
c

         do j = 0,jmcm1
            do i = 2,imc
               if (kmt(i,j).gt.0) then
               ccc2tm(i,j) = gm2d_time_avg(i,j)
     >              / time_avg_norm
               else
                  ccc2tm(i,j) = gm_edmin
               endif
            end do

# ifdef cyclic
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
# endif
         enddo

         do i = 1,imt
            ccc2tm(i,1)   = gm_edmin
            ccc2tm(i,jmt) = gm_edmin
         enddo
c
         plabel(1:35) = '    OCEAN GM 2D THICKNESS DIFF COEF'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HGM2D,0,1)
#endif


#ifdef cfc1112
c       ---------------------------- air-sea CFC11 flux
c


         do 535 j = 1,jmt
            do 534 i = 2,imtm1
               ccc2tm(i,j) = cfc11ex_tavg(i,j)
     >              / time_avg_norm 
 534        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 535      continue

         plabel(1:35) = '    air-sea CFC11 flux CF1X        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HCF1X,0,1)


c       ---------------------------- air-sea CFC12 flux
c


         do 545 j = 1,jmt
            do 544 i = 2,imtm1
               ccc2tm(i,j) = cfc12ex_tavg(i,j)
     >              / time_avg_norm 
 544        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 545      continue

         plabel(1:35) = '    air-sea CFC12 flux CF2X        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HCF2X,0,1)

c       ---------------------------- virtual CFC11 flux
c

         do 555 j = 1,jmt
            do 554 i = 2,imtm1
               ccc2tm(i,j) = cfc11ep_tavg(i,j)
     >              / time_avg_norm 
 554        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 555      continue

         plabel(1:35) = '    virtual CFC11 flux CF1P        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HCF1P,0,1)

c       ---------------------------- virtual CFC12 flux
c

         do 565 j = 1,jmt
            do 564 2 = 1,imtm1
               ccc2tm(i,j) = cfc12ep_tavg(i,j)
     >              / time_avg_norm 
 564        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 565      continue

         plabel(1:35) = '    virtual CFC12 flux CF2P        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HCF2P,0,1)


#endif  /* cfc1112 */


#if defined abiotic || defined biotic || defined bioticOCMIP2
c       ---------------------------- pCO2surf 2-D field [ppm]
c


         do 515 j = 1,jmt
            do 514 i = 2,imtm1
               ccc2tm(i,j) = pco2surf_tavg(i,j)
     >              / time_avg_norm 
 514        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 515      continue

         plabel(1:35) = '    ocean surface pCO2 OPCO ppm    '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOPCO,0,1)

c       ---------------------------- dpCO2 2-D field [ppm]
c

         do 525 j = 1,jmt
            do 524 i = 2,imtm1
               ccc2tm(i,j) = dpco2_tavg(i,j)
     >              / time_avg_norm 
 524        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 525      continue

         plabel(1:35) = '    ocn-atm dpCO2 ODPC ppm         '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HODPC,0,1)

c       ---------------------- air-sea CO2 flux [mol C/m2/s]
c

         do 535 j = 1,jmt
            do 534 i = 2,imtm1
               ccc2tm(i,j) = co2ex_tavg(i,j)
     >              / time_avg_norm 
 534        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 535      continue

         plabel(1:35) = '    atm-ocn CO2 flux FCOO molC/m2/s'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HFCOO,0,1)

c       ---------------------- virtual DIC flux [mol C/m2/s]
c

         do 555 j = 1,jmt
            do 554 i = 2,imtm1
               ccc2tm(i,j) = co2ep_tavg(i,j)
     >              / time_avg_norm 
 554        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 555      continue

         plabel(1:35) = '    virtual DIC flux OVIC molC/m2/s'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOVIC,0,1)

c       ------------------------ total DIC flux [mol C/m2/s]
c

         do 557 j = 1,jmt
            do 558 i = 2,imtm1
               ccc2tm(i,j) = co2tf_tavg(i,j)
     >              / time_avg_norm 
 558        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 557     continue

         plabel(1:35) = '    total C flux FCTO molC/m2/s    '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HFCTO,0,1)

c       ------------------------- virtual ALK flux [eq/m2/s]
c

         do 595 j = 1,jmt
            do 594 i = 2,imtm1
               ccc2tm(i,j) = alkep_tavg(i,j)
     >              / time_avg_norm
 594        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 595     continue

         plabel(1:35) = '    virtual ALK flux OVAL eq/m2/s  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOVAL,0,1)


#endif /* abiotic OR biotic OR bioticOCMIP2 */


#ifdef abiotic
c       ---------------------------- air-sea DIC14 flux
c

         do 545 j = 1,jmt
            do 544 i = 2,imtm1
               ccc2tm(i,j) = c14ex_tavg(i,j)
     >         / time_avg_norm 
 544        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 545      continue

         plabel(1:35) = '    air-sea DIC14 flux RCEX        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HRCEX,0,1)

#endif /* abiotic */


#ifdef bioticOCMIP2
c       ---------------------------- air-sea O2 flux
c

         do 545 j = 1,jmt
            do 544 i = 2,imtm1
               ccc2tm(i,j) = o2ex_tavg(i,j)
     >              / time_avg_norm 
 544        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 545      continue

         plabel(1:35) = '    air-sea O2 flux O2EX           '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HO2EX,0,1)

#endif /* bioticOCMIP2 */


c   WGL Mar 10/10 Put them back!
c   WGL Nov 22/09 Virtual flux output is commented out

#ifdef biotic
 
c
c       ---------------------------- virtual ONIT flux
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bniep_tavg(i,j)
     >              / time_avg_norm
            enddo
#    ifdef cyclic
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
#    endif
         enddo
 
c
c
         plabel(1:35) = '    virtual NIT flux OVNI molN/m2/s'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOVNI,0,1)
 
c
c       ---------------------------- virtual BPH flux
c
 
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bphep_tavg(i,j)
     >              / time_avg_norm
            enddo
#    ifdef cyclic
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
#    endif
         enddo
 
c
c
         plabel(1:35) = '    virtual PHY flux OVPH molN/m2/s'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOVPH,0,1)
c
c
c       ---------------------------- virtual BZO flux
c
c
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bzoep_tavg(i,j)
     >              / time_avg_norm
            enddo
#    ifdef cyclic
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
#    endif
         enddo
c
c
c
         plabel(1:35) = '    virtual ZOO flux OVZO molN/m2/s'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOVZO,0,1)
c
c       ---------------------------- virtual BDE flux
c
 
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bdeep_tavg(i,j)
     >              / time_avg_norm
            enddo
#    ifdef cyclic
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
#    endif
         enddo
c
c
c
         plabel(1:35) = '    virtual DET flux OVDE molN/m2/s'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOVDE,0,1)
c
c
#ifdef bio_varChlN
c       ---------------------------- virtual BCH flux
c
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bchep_tavg(i,j)
     >              / time_avg_norm
            enddo
#    ifdef cyclic
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
#    endif
         enddo
c         
c     
         plabel(1:35) = '    virtual CHL flux OVCH gChl/m2/s'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOVCH,0,1)
#endif
  
c
#endif /* biotic */

#ifdef abiotic
c       ---------------------------- virtual DIC14 flux
c

         do 565 j = 1,jmt
            do 564 i = 2,imtm1
               ccc2tm(i,j) = c14ep_tavg(i,j)
     >              / time_avg_norm 
 564        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 565      continue

         plabel(1:35) = '    virtual DIC14 flux RCEP        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HRCEP,0,1)

#endif  /* abiotic */

#ifdef bioticOCMIP2
c       ---------------------------- virtual O2 flux
c

         do 565 j = 1,jmt
            do 564 i = 2,imtm1
               ccc2tm(i,j) = o2ep_tavg(i,j)
     >              / time_avg_norm 
 564        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 565      continue

         plabel(1:35) = '    virtual O2 flux O2EP           '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HO2EP,0,1)

#endif  /* bioticOCMIP2 */


#ifdef bioticOCMIP2

c       ---------------------------- virtual PO4 flux
c
         do 585 j = 1,jmt
            do 584 i = 2,imtm1
               ccc2tm(i,j) = po4ep_tavg(i,j)
     >              / time_avg_norm
 584        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 585     continue

         plabel(1:35) = '    virtual PO4 flux PO4V          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HPO4V,0,1)

c       ---------------------------- virtual DOP flux
c
         do 575 j = 1,jmt
            do 574 i = 2,imtm1
               ccc2tm(i,j) = dopep_tavg(i,j)
     >              / time_avg_norm
 574        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 575     continue

         plabel(1:35) = '    virtual DOP flux DOPV          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HDOPV,0,1)


#endif /* bioticOCMIP2 */


#if defined abiotic || defined biotic || defined bioticOCMIP2
c       ----------------------------- surface pH field
c

         do 592 j = 1,jmt
            do 591 i = 2,imtm1
               ccc2tm(i,j) = phold_tavg(i,j)
     >              / time_avg_norm 
 591        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 592      continue

         plabel(1:35) = '    ocean surface pH OPH           '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4H OPH,0,1)
#endif /* abiotic OR biotic OR bioticOCMIP2 */


#ifdef biotic

c       ---------------------------- total PP (f_np) [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * btotp_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    primary prod. OPPO molN/m2/yr  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOPPO,0,1)


c       ---------------------------- export P (flux) [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bexpp_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    export org flux OFXO molN/m2/yr'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFXO,0,1)

c       ----------------------- total grazing (f_pz) [mol N /m2/yr]
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bgrzz_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    grazing OFPZ mol N/m2/yr       '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFPZ,0,1)

c       -------------------- sediment org flux [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bspon_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j) 
         enddo

         plabel(1:35) = '    sedim. org flux OFSO molN/m2/yr'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFSO,0,1)

c       -------------------- sediment inorg flux [mol C /m2/yr]
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bscac_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    sed. inorg flux OFSI molC/m2/yr'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFSI,0,1)

c       ------------------- export inorg (flux) [mol C /m2/yr]
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bexpc_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    exp. inorg flux OFXI molC/m2/yr'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFXI,0,1)

c       -------------------- eu zone F_nit [mol N /m2/yr]
c


         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjnit_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_nit OFNI molN/m2/yr  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFNI,0,2)

c       -------------------- eu zone F_phy [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjphy_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_phy OFPH molN/m2/yr  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFPH,0,2)

c       -------------------- eu zone F_zoo [mol N /m2/yr]
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjzoo_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_zoo OFZO molN/m2/yr  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFZO,0,2)

c       -------------------- eu zone F_det [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjdet_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_det OFDE molN/m2/yr  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFDE,0,2)

#ifdef bio_varChlN
c       -------------------- eu zone F_chl [g Chl /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjchl_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo
     
         plabel(1:35) = '    eu zone F_chl OFCH gChl/m2/yr  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFCH,0,2)
#endif

c       -------------------- eu zone F_dic [mol C /m2/yr]
c
         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjdic_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_dic OFIC molC/m2/yr  '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFIC,0,2)

c       -------------------- eu zone F_alk [eq /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjalk_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_alk OFAL eq/m2/yr    '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFAL,0,2)

c       -------------------- eu zone F_cd [mol C /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjcac_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_ic OFCD molC/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFCD,0,2)


c       -------------------- eu zone F_np [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjnp_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_np OFNP molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFNP,0,1)

c       -------------------- eu zone F_pl [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjpd_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_pl OFPL molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFPL,0,2)


c       -------------------- eu zone J_pn [mol N /m2/yr]
c
c
c        do j = 1,jmt
c           do i = 1,imt
c              ccc2tm(i,j) = 3.1536e5 * bjpn_tavg(i,j)
c    >              / time_avg_norm
c           enddo
#    ifdef cyclic
c           ccc2tm(1,j)   = ccc2tm(imtm1,j)
c           ccc2tm(imt,j) = ccc2tm(2,j)
#    endif
c        enddo
c
c
c        plabel(1:35) = '    eu zone F_pn JPNs molN/m2/yr   '
c        call fbufout(iunccco,lbuf,10*machine+8,ktest)
c        call cccprn(ccc2tm,itt,4HOFPN,0,1)


#ifdef bio_Paggr
c       -------------------- eu zone F_pq [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjpagg_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_pq OFPQ molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFPQ,0,2)
#endif

c       -------------------- eu zone F_zn [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjzn_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_zn OFZN molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFZN,0,2)


c       -------------------- eu zone J_zl [mol N /m2/yr]

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjzd_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_zl OFZL molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFZL,0,2)

# ifdef bio_zoo_mort2
c       -------------------- eu zone J_zq [mol N /m2/yr]

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjzd2_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_zq OFZQ molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFZQ,0,2)
# endif

c       -------------------- eu zone J_dn [mol N /m2/yr]

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjdn_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_dn OFDN molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFDN,0,2)

c       -------------------- eu zone J_pon [micromol N /m3/yr]
c
c
c        do j = 1,jmt
c           do i = 1,imt
c              ccc2tm(i,j) = 3.1536e13 * bjpon_tavg(i,j)
c    >              / time_avg_norm
c           enddo
#    ifdef cyclic
c            ccc2tm(1,j)   = ccc2tm(imtm1,j)
c            ccc2tm(imt,j) = ccc2tm(2,j)
#    endif
c        enddo
c
c
c        plabel(1:35) = '    eu zone Jb_pon JPON umolN/m3/yr'
c        call fbufout(iunccco,lbuf,10*machine+8,ktest)
c        call cccprn(ccc2tm,itt,4HJPON,0,1)


#ifdef bio_N2fix
c       -------------------- surf 50m N2fix flux [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bn2fixs_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    surf50m F_nf OFNF molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFNF,0,1)

#endif
#ifdef bio_N2fixpr
c       -------------------- surf 50m N2fix flux [mol N /m2/yr]
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bn2fixs_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    surf50m F_nf OFNF molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFNF,0,1)

c       -------------------- eu zone F_ng [mol N /m2/yr]

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjn2f_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone F_ng OFNG molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFNG,0,2)
#endif

#ifdef bio_varChlN

c       -------------------- eu zone F_pc [g Chl /m2/yr]

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjnch_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo
         
         plabel(1:35) = '    eu zone F_pc OFPC gChl/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFPC,0,2)

c       -------------------- eu zone F_rl [g Chl /m2/yr]

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = 3.1536e5 * bjrlx_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo
         
         plabel(1:35) = '    eu zone F_rl OFRL gChl/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HOFRL,0,2)

#endif


#ifdef bio_diag_limgrowth
c       -------------------- eu zone NI_limit term (nondim)

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bnil_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone NIlim BNLZ             '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HBNLZ,0,2)

c       -------------------- eu zone LI_limit term (nondim)

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = blil_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone LIlim BLLZ             '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HBLLZ,0,2)

c       -------------------- eu zone FE_limit term (nondim)

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bfel_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    eu zone FElim BFLZ             '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HBFLZ,0,2)

#endif

#ifdef bio_diag_photolight
c       -------------------- daylength dayl [h]

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = a_dayl_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    daylength DAYL in hours        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HDAYL,0,2)
#endif


#ifdef bio_diag_efratio
c       -------------------- f-ratio (nondim)

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = bfrat_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    f-ratio FRAT (nondim)          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HFRAT,0,1)

c       -------------------- e-ratio (nondim)

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = berat_tavg(i,j)
     >              / time_avg_norm
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    e-ratio ERAT (nondim)          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HERAT,0,1)

#endif


c deal with 3D diagnostics


#ifdef bio_varChlN

c       -------------------- eu lev normalized bth_bal 
c
c        do k = 1,lev_eu
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3eu(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do k = 1,lev_eu
               do i = 2,imtm1
                  ccc3eu(i,j,k) = bthbalz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    eu lev thbal BTHB normalized   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HBTHB,2)


c       -------------------- eu lev normalized bth_chln
c
c        do k = 1,lev_eu
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3eu(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do k = 1,lev_eu
               do i = 2,imtm1  
                  ccc3eu(i,j,k) = bthchlnz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
              ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
              ccc3eu(imt,j,k) = ccc3eu(2,j,k)
           enddo
        enddo

         plabel(1:35) = '    eu lev thchl BTHC normalized   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HBTHC,2)

c       -------------------- eu lev normalized rho_chl
c
c        do k = 1,lev_eu
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3eu(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do k = 1,lev_eu
               do i = 2,imtm1
                  ccc3eu(i,j,k) = rhochlz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    eu lev rhochlRCHL normalized   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HRCHL,2)


c       -------------------- eu lev balphath  [1/Wm2/day]
c
c        do k = 1,lev_eu
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3eu(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do k = 1,lev_eu
               do i = 2,imtm1   
                  ccc3eu(i,j,k) = balphathz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    eu lev balphath in 1/Wm2/d     '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HALTH,2)
#endif



#ifdef   bio_diag_limgrowth
c       -------------------- eu lev NI_limit term (nondim)
c
c        do k = 1,lev_eu
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3eu(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do k = 1,lev_eu
               do i = 2,imtm1
                  ccc3eu(i,j,k) = bnilz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    eu level NIlim BNLL            '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HBNLL,2)

c       -------------------- eu lev LI_limit term (nondim)
c
c        do k = 1,lev_eu
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3eu(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do k = 1,lev_eu
               do i = 2,imtm1
                  ccc3eu(i,j,k) = blilz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    eu level LIlim BLLL            '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HBLLL,2)


c       -------------------- eu lev FE_limit term (nondim)
c
c        do k = 1,lev_eu
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3eu(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do k = 1,lev_eu
               do i = 2,imtm1
                  ccc3eu(i,j,k) = bfelz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    eu level FElim BFLL            '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HBFLL,2)


#endif  /* bio_diag_limgrowth */


#ifdef   bio_diag_photolight
c       --------------------  z level k_t [1/m]
c
c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do k = 1,lev_eu
            do j = 1,jmt
               do i = 2,imtm1
                  ccc3eu(i,j,k) = bktdz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo
c
         plabel(1:35) = '    z level k_t BKTD in 1/m        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HBKTD,2)


c       --------------------  z level A_star [nondim]
c
c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do k = 1,lev_eu
            do j = 1,jmt
               do i = 2,imtm1
                  ccc3eu(i,j,k) = basdz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo
c     
         plabel(1:35) = '    z level Astar BASD             '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HBASD,2)


c       --------------------  z level Im_star_top [nondim]
c
c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do k = 1,lev_eu
            do j = 1,jmt
               do i = 2,imtm1
                  ccc3eu(i,j,k) = bimstdz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
              ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
              ccc3eu(imt,j,k) = ccc3eu(2,j,k)
           enddo
        enddo
c
         plabel(1:35) = '    z level Imstar_top IMST        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HIMST,2)


c       --------------------  z level Im_star_bot [nondim]
c
c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do k = 1,lev_eu
            do j = 1,jmt
               do i = 2,imtm1
                  ccc3eu(i,j,k) = bimsbdz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo
c
         plabel(1:35) = '    z level Imstar_bot IMSB        '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HIMSB,2)


c       --------------------  z level fIm_star_top [nondim]
c
c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do k = 1,lev_eu
            do j = 1,jmt
               do i = 2,imtm1 
                  ccc3eu(i,j,k) = simstdz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
         enddo
c
         plabel(1:35) = '    z level fImstar_top SMST       '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HSMST,2)


c       --------------------  z level fIm_star_bot [nondim]
c
c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do k = 1,lev_eu
            do j = 1,jmt
               do i = 2,imtm1 
                  ccc3eu(i,j,k) = simsbdz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
               ccc3eu(1,j,k)   = ccc3eu(imtm1,j,k)
               ccc3eu(imt,j,k) = ccc3eu(2,j,k)
            enddo
        enddo
c
         plabel(1:35) = '    z level fImstar_bot SMSB       '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn_eu(ccc3eu,itt,4HSMSB,2)


#endif  /* bio_diag_photolight */


#  ifdef bio_diag_exportfluxes
c
c       ------------------------- caco3 and pon fluxes with depth
c


c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do i = 2,imtm1
               do k = 1,kmt(i,j)
                  ccc3tm(i,j,k) = 3.1536e5 * bcafz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
            enddo
            do k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    OCEAN CACO3 FLUX in molC/m2/yr '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4H CAF,1)


c        do k = 1,km
c           do j = 1,jmt
c              do i = 1,imt
c                 ccc3tm(i,j,k) = 0.0
c              enddo
c           enddo
c        enddo
      
         do j = 1,jmt
            do i = 2,imtm1
               do k = 1,kmt(i,j)
                  ccc3tm(i,j,k) = 3.1536e5 * bponfz_tavg(i,k,j)
     >              / time_avg_norm
               enddo
            enddo
            do k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
            enddo
         enddo

         plabel(1:35) = '    OCEAN PON FLUX in molN/m2/yr   '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HPONF,1)


#  endif  /* bio_diag_exportfluxes */


#  ifdef bio_phlohi_diag
c       -------------------- max ph difference from previous timestep

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = phdg(i,j,1)
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    max PH diff from prev timestep '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HPHDF,0,1)

c       -------------------- timestep for max ph difference
c

         do j = 1,jmt
            do i = 2,imtm1
               ccc2tm(i,j) = phdg(i,j,2)
            enddo
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
         enddo

         plabel(1:35) = '    timestep for max PH diff       '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HTPHD,0,1)

#  endif  /* bio_phlohi_diag */



#endif /* biotic */


#ifdef freezecheck
         plabel(1:35) = '    TEMPERATURE ADJUSTMENT RATE    '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3pr2(tadjst,itt,4HDTDT,nlfrz,1)
#endif
c


#ifdef convectout
# if defined constvmix && !defined pwpmix
c
c       --------------------------------- Convection fraction 
c


          do 343 k = 1,km
            do 342 j = 1,jmt
              do 341 i = 1,imt
                  ccc3tm(i,j,k) = -1.0
 341          continue
 342        continue
 343      continue


          do 348 j = 1,jmt
            do 345 i = 2,imtm1
               do 344 k = 1,kmt(i,j)
                ccc3tm(i,j,k) = float(nconxy(i,j,k))
     >                        / time_avg_norm 
 344           continue
 345        continue
            do 346 k = 1,km
              ccc3tm(1,j,k)   = ccc3tm(imtm1,j,k)
              ccc3tm(imt,j,k) = ccc3tm(2,j,k)
 346        continue
 348      continue


c
         plabel(1:35) = '    OCEAN CONVECTION FRACTION      '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cc3prn(ccc3tm,itt,4HOCNV,1)


#  ifdef fullconvect
c KZ 1999/06/17
c
c       ----------------------------Convection level depth
c


         do 385 j = 1,jmt
            do 384 i = 2,imtm1
               ccc2tm(i,j) = float(lcven(i,j))
     >              / time_avg_norm 
 384        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 385      continue


c
         plabel(1:35) = '    CONVECTION LEVEL DEPTH         '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HLCVN,0,1)
#  endif /* fullconvect */
# endif  /* constvmix AND NOT pwpmix */


# ifdef kmix
c KZ 1999/06/21
c
c       ----------------------------KPP mixed layer depth
c


         do 385 j = 1,jmt
            do 384 i = 2,imtm1
               ccc2tm(i,j) = float(hmxlacc(i,j))
     >              / time_avg_norm 
 384        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 385     continue

         plabel(1:35) = '    KPP MIXED LAYER DEPTH          '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HHMXL,0,1)
# endif /* kmix */
c
# ifdef pwpmix
c KZ 1999/07/03
c
c       ----------------------------PWP mixed layer depth level


         do 385 j = 1,jmt
            do 384 i = 2,imtm1
               ccc2tm(i,j) = float(khmlacc(i,j))
     >              / time_avg_norm 
 384        continue
            ccc2tm(1,j)   = ccc2tm(imtm1,j)
            ccc2tm(imt,j) = ccc2tm(2,j)
 385     continue

         plabel(1:35) = '    PWP MIXED LAYER LEVEL DEPTH    '
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
         call cccprn(ccc2tm,itt,4HKHML,0,1)
# endif /* pwpmix */
c
#endif   /* convectout */


c       -----------------------------------------------------

#ifdef diag_surf_press

        do 510 j=1,jmt
          do 500 i=2,imtm1
            sfc_prx_avg(i,j) = sfc_prx_avg(i,j) * 10.0 / time_avg_norm
            sfc_pry_avg(i,j) = sfc_pry_avg(i,j) * 10.0 / time_avg_norm
 500      continue
          sfc_prx_avg(1,j)     = sfc_prx_avg(imtm1,j)
          sfc_pry_avg(1,j)     = sfc_pry_avg(imtm1,j)
          sfc_prx_avg(imt,j)   = sfc_prx_avg(2,j)
          sfc_pry_avg(imt,j)   = sfc_pry_avg(2,j)
 510    continue


c       ------------------------------ Surface pressure gradients

         plabel(1:35) = '    OCEAN ZONAL SURF PRESS GRADIENT'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
c        WGL April 8, 2002 Label ODPX made consistent with MPI version.
c                          Also packing set to 2.
c        packing reset back to 1
 
         call cccprn(sfc_prx_avg,itt,4HODPX,0,1)

         plabel(1:35) = '    OCEAN MERID SURF PRESS GRADIENT'
         call fbufout(iunccco,lbuf,10*machine+8,ktest)
c        WGL April 8, 2002 Label ODPY made consistent with MPI version.
c                          Also packing set to 2.
c        Packing reset back to 1
 
         call cccprn(sfc_pry_avg,itt,4HODPY,0,1)

#endif

c
c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection
c

c-------------------------------------------------------------------
c output rhs_time_avg to icccrh if rhs_avg is defined
c------------------------------------------------------------------
#ifdef rhs_avg

c      Feb 15, 2007 WGL
c          removal of call that outputs data description section as 
c          the output is now appended to the end of the gz file.    
c
c        call dahead(icccri, icccrh)
c ----------------------------------------- rh file
c      do 800 n=1,nt
c
c      Feb 15, 2007 WGL
c              Limit nt loop for only T&S for now (nt=2), or else if
c              more tracers are used, the salinity terms will be
c              unnecessarily repeated.

c      WGL Nov 13/09 Pull initialization out of loop,
c      and minimize i loop from 2 to imtm1 for cyclic bc.

          do 700 k = 1,km
            do 690 j = 1,jmt
              do 680 i = 1,imt
                  ccc3rm(i,j,k) = 0.0
 680          continue
 690        continue
 700      continue


       do 800 n = 1,2
         do 790 lr=1,nrhs

c         do 700 k = 1,km
c           do 690 j = 1,jmt
c             do 680 i = 1,imt
c                 ccc3rm(i,j,k) = 0.0
c680          continue
c690        continue
c700      continue

             do 780 j = 1,jmt
c              do 778 i = 1,imt
               do 778 i = 2,imtm1
                 do 776 k = 1,kmt(i,j)
                 ccc3rm(i,j,k) = rhs_time_avg(i,k,j,lr,n)
     >                       / time_avg_norm
 776           continue
 778        continue
c#ifdef cyclic
            do 774 k = 1,km
              ccc3rm(1,j,k)   = ccc3rm(imtm1,j,k)
              ccc3rm(imt,j,k) = ccc3rm(2,j,k)
 774        continue
c#endif
 780      continue


       if (n .eq.1) then
  
         if (lr.eq.1) then
            plabel(1:35) = '    TEMP TOTAL ZONAL ADVECTION     '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTADX,4)

         elseif (lr.eq.2) then
            plabel(1:35) = '    TEMP TOTAL MERIDIONAL ADVECTION'
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTADY,4)

         elseif (lr.eq.3) then
            plabel(1:35) = '    TEMP TOTAL VERTICAL ADVECTION  '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTADZ,4)

         elseif (lr.eq.4) then
            plabel(1:35) = '    TEMP ZONAL ISOPYCNAL DIFFUSION '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTIDX,4)

         elseif (lr.eq.5) then
            plabel(1:35) = '    TEMP MERIDONAL ISOPYCNAL DIFFUS'
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTIDY,4)

         elseif (lr .eq.6) then
            plabel(1:35) = '    TEMP VERTICAL DIFFUSION        '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTVDZ,4)

         elseif (lr .eq.7) then
            plabel(1:35) = '    TEMP VERTICAL ISOPYCNAL DIFFUS '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTIDZ,4)

         elseif ( lr .eq.8) then
            plabel(1:35) = '    TEMP BOLUS ZONAL ADVECTION     '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTBAX,4)

         elseif (lr .eq.9) then
            plabel(1:35) = '    TEMP BOLUS MERIDIONAL ADVECTION'
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTBAY,4)

         elseif (lr .eq. 10) then
            plabel(1:35) = '    TEMP BOLUS VERTICAL ADVECTION  '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTBAZ,4)


         elseif (lr .eq. 11) then
            plabel(1:35) = '    TEMP SOURCES                   '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTSRC,4)


         elseif (lr .eq. 12) then
            plabel(1:35) = '    TEMP RATE OF CHANGE            '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HTTND,4)
         endif

       else
 
         if (lr.eq.1) then
            plabel(1:35) = '    SALT TOTAL ZONAL ADVECTION     '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSADX,4)

         elseif (lr.eq.2) then
            plabel(1:35) = '    SALT TOTAL MERIDIONAL ADVECTION'
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSADY,4)

         elseif (lr.eq.3) then
            plabel(1:35) = '    SALT TOTAL VERTICAL ADVECTION  '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSADZ,4)

         elseif (lr.eq.4) then
            plabel(1:35) = '    SALT ZONAL ISOPYCNAL DIFFUSION '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSIDX,4)

         elseif (lr.eq.5) then
            plabel(1:35) = '    SALT MERIDONAL ISOPYCNAL DIFFUS'
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSIDY,4)

         elseif (lr .eq.6) then
            plabel(1:35) = '    SALT VERTICAL DIFFUSION        '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSVDZ,4)

         elseif (lr .eq.7) then
            plabel(1:35) = '    SALT VERTICAL ISOPYCNAL DIFFUS '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSIDZ,4)

         elseif (lr .eq.8) then
            plabel(1:35) = '    SALT BOLUS ZONAL ADVECTION     '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSBAX,4)

         elseif (lr .eq.9) then
            plabel(1:35) = '    SALT BOLUS MERIDIONAL ADVECTION'
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSBAY,4)

         elseif (lr .eq. 10) then
            plabel(1:35) = '    SALT BOLUS VERTICAL ADVECTION  '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSBAZ,4)

         elseif (lr .eq. 11) then
            plabel(1:35) = '    SALT SOURCES                   '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSSRC,4)

         elseif (lr .eq. 12) then
            plabel(1:35) = '    SALT RATE OF CHANGE            '
            call fbufout(icccrh,lbuf,10*machine+8,ktest)
            call cc3prh(ccc3rm,itt,4HSTND,4)
         endif

       endif


       write(stdout,'("test for rh n & irhs=",i2,i4)') n, lr
 790    continue
 800    continue


#endif


c     WGL Feb 08/07 End Insert of Shan Chen's code (from CAIMOD)




c--------------------------------------------------------------------
c     re-initialize all time-averaged fields and reset time_avg_norm
c--------------------------------------------------------------------


        do 1000 j=1,jmt
          do 990 i=1,imt
            psi_time_avg(i,j)   = c0
            hblt_time_max(i,j)   = c0
#ifdef gm_2d_thickness
            gm2d_time_avg(i,j)  = c0
#endif


#ifdef abiotic
            pco2surf_tavg(i,j) = c0
            dpco2_tavg(i,j) = c0
            co2ex_tavg(i,j) = c0
            c14ex_tavg(i,j) = c0
            co2ep_tavg(i,j) = c0
            c14ep_tavg(i,j) = c0
            phold_tavg(i,j) = c0
#endif  /* abiotic */
c
#ifdef biotic
            pco2surf_tavg(i,j) = c0
            dpco2_tavg(i,j) = c0
            co2ex_tavg(i,j) = c0
            co2ep_tavg(i,j) = c0
            co2tf_tavg(i,j) = c0
            alkep_tavg(i,j) = c0

c   WGL Mar 10/10 uncomment and re-instate!
c   WGL Nov 2/09 5 virtual fluxes have been commented out
c           as we are not outputting them.
            bniep_tavg(i,j) = c0
            bphep_tavg(i,j) = c0
            bzoep_tavg(i,j) = c0
            bdeep_tavg(i,j) = c0
#ifdef bio_varChlN
            bchep_tavg(i,j) = c0
#endif
            phold_tavg(i,j) = c0
c
            btotp_tavg(i,j) = c0
            bexpp_tavg(i,j) = c0
            bgrzz_tavg(i,j) = c0
            bspon_tavg(i,j) = c0
            bscac_tavg(i,j) = c0
            bexpc_tavg(i,j) = c0
c
            bjnit_tavg(i,j) = c0
            bjphy_tavg(i,j) = c0
            bjzoo_tavg(i,j) = c0
            bjdet_tavg(i,j) = c0
#ifdef bio_varChlN
            bjchl_tavg(i,j) = c0
#endif
            bjdic_tavg(i,j) = c0
            bjalk_tavg(i,j) = c0
            bjcac_tavg(i,j) = c0
c
            bjnp_tavg(i,j)  = c0
            bjpd_tavg(i,j)  = c0
            bjpn_tavg(i,j)  = c0
#ifdef bio_Paggr
            bjpagg_tavg(i,j)= c0
#endif
c
            bjzn_tavg(i,j)  = c0
            bjzd_tavg(i,j)  = c0
#ifdef bio_zoo_mort2
            bjzd2_tavg(i,j) = c0
#endif
c
            bjdn_tavg(i,j)  = c0
            bjpon_tavg(i,j) = c0


#ifdef bio_N2fix
            bn2fixs_tavg(i,j) = c0
#endif
#ifdef bio_N2fixpr
            bn2fixs_tavg(i,j) = c0
            bjn2f_tavg(i,j) = c0
#endif
c     
#ifdef bio_varChlN
            bjnch_tavg(i,j) = c0
            bjrlx_tavg(i,j) = c0
#endif
#ifdef bio_diag_limgrowth
c
            bnil_tavg (i,j) = c0
            blil_tavg (i,j) = c0
            bfel_tavg (i,j) = c0
#endif


#ifdef bio_diag_photolight
c
            a_dayl_tavg (i,j) = c0
#endif


#ifdef bio_diag_efratio
            bfrat_tavg(i,j) = c0
            berat_tavg(i,j) = c0
#endif


#endif  /* biotic */
c
#ifdef bioticOCMIP2
            pco2surf_tavg(i,j) = c0
            dpco2_tavg(i,j)  = c0
            co2ex_tavg(i,j)  = c0
            o2ex_tavg(i,j)   = c0
            co2ep_tavg(i,j)  = c0
            o2ep_tavg(i,j)   = c0
            alkep_tavg(i,j)  = c0
            po4ep_tavg(i,j)  = c0
            dopep_tavg(i,j)  = c0
            phold_tavg(i,j)  = c0
#endif  /* bioticOCMIP2 */
c
#ifdef cfc1112
            cfc11ex_tavg(i,j)  = c0
            cfc12ex_tavg(i,j)  = c0
            cfc11ep_tavg(i,j)  = c0
            cfc12ep_tavg(i,j)  = c0
#endif  /* cfc1112 */
c
#ifdef convectout
# ifdef fullconvect
c KZ 1999/06/17 Reinit lcven 
            lcven(i,j) = 0
# endif
# ifdef kmix
c KZ 1999/06/22 reinit hmxlacc
            hmxlacc(i,j) = 0
# endif
# ifdef pwpmix
c KZ 1999/07/03 reinit khmlacc
            khmlacc(i,j) = 0
# endif
#endif   /* convectout */
 990      continue
1000    continue


        do 1100 n=1,nt
          do 1090 j=1,jmt
            do 1080 k=1,km
              do 1070 i=1,imt
                tr_time_avg(i,k,n,j) = c0
c-------------------add for rh file ----------------


c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD)
#ifdef rhs_avg
                do 1069 lr=1,nrhs
                  rhs_time_avg(i,k,j,lr,n) = c0
1069            continue
# endif
c -------------------------------------------------


1070          continue
1080        continue
1090      continue
1100    continue


        do 1200 j = 1,jmt
          do 1185 k = 1,km 
            do 1180 i = 1,imt
              u_time_avg  (i,k,j) = c0
              v_time_avg  (i,k,j) = c0
#ifdef isopycmix
              ui_time_avg (i,k,j) = c0
              vi_time_avg (i,k,j) = c0
#endif
#ifdef abiotic
              alk_tavg(i,k,j) = c0
              dc14ocn_tavg(i,k,j) = c0
#endif
#ifdef biotic
# ifdef bio_varChlN
              bthbalz_tavg(i,k,j)   = c0
              bthchlnz_tavg(i,k,j)  = c0
              rhochlz_tavg(i,k,j)   = c0
              balphathz_tavg(i,k,j) = c0
# endif
# ifdef bio_diag_exportfluxes
              bcafz_tavg(i,k,j)  = 0.0
              bponfz_tavg(i,k,j) = 0.0
# endif
#endif
#ifdef convectout
# if defined constvmix && !defined pwpmix
              nconxy(i,j,k) = 0
# endif  /* constvmix AND NOT pwpmix */
#endif   /* convectout */
 1180       continue
 1185     continue
 1200   continue



#if defined bio_diag_limgrowth || defined biotic
        do j = 1,jmt
           do k = 1,lev_eu
              do i = 1,imt
# ifdef biotic
#  ifdef bio_diag_photolight
              bktdz_tavg(i,k,j)   = c0
              basdz_tavg(i,k,j)   = c0
              bimstdz_tavg(i,k,j) = c0
              bimsbdz_tavg(i,k,j) = c0
              simstdz_tavg(i,k,j) = c0
              simsbdz_tavg(i,k,j) = c0
#  endif
# endif
# ifdef bio_diag_limgrowth
                 bnilz_tavg(i,k,j)   = c0
                 blilz_tavg(i,k,j)   = c0
                 bfelz_tavg(i,k,j)   = c0
# endif
              enddo
           enddo
        enddo
#endif


        time_avg_norm = c0


#include "fini.h"
      R_FINI_
      return
      end



      subroutine coupler_time_average_gather
#include "top.h"
      
#ifdef coupler_cgcm
c====================================================================
c
c                  subroutine coupler_time_average_gather
c
c   Purpose:  Gather the time-averaging fields from all ocean nodes
c              needed for the daily coupling by the coupler on ogcm
c              node 0.
c====================================================================


#include "mpi_ocean.h"
#include "param.h"
#include "ccc_time_avg.h"
#ifdef biotic
# include "carbon_bio_diag_2D.h"
#endif


      real work (imt*km*nt*jmt)  ! must be as large as needed for join_time_data
      integer nl


      R_START_
#include "start.h" /* This contains executable statements */


      #ifdef using_mpi
        if (nnode > 1) then
            call join_time_data(imt*km*nt, tr_time2_avg, work)
            call join_time_data(imt*km,    u_time2_avg,  work)
            call join_time_data(imt*km,    v_time2_avg,  work)
            call join_time_data(imt,    sst2_time2_avg,  work)
            call join_time_data(imt,    hblt_time2_max,  work)
#ifdef biotic
            call join_time_data(imt,   co2ex_time2_avg,  work)
#endif
            #ifdef freezecheck
              do nl = 1, nlfrz
                call join_time_data(imt,   tadjst2,      work)
              enddo
            #endif
        endif
      #endif
 
#endif /* coupler_cgcm */


#include "fini.h"
      R_FINI_
      return
      end


c--------------------------------------------------------------------------
c    $Id: ccc_time_average.F,v 1.3 2009/05/15 22:25:49 acrngcm Exp $
c--------------------------------------------------------------------------
