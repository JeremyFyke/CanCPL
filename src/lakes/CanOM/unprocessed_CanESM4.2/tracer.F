#include "CPP_I"
#include "CPP_I_ocean"

      subroutine tracer(j)
#include "top.h"

c=======================================================================
c
c     tracer computes tracer quantities at time level n+1 for row j
c
c=======================================================================
c
#include "param.h"
#include "accel.h"
#include "ccc_time_avg.h"
#include "cdiag.h"
#include "chmix.h"
#ifdef isopycmix
# include "cisop.h"
#endif
#if defined mod_river_salt_flux || defined biotic
# include "coord.h"
#endif
#include "cregin.h"
#include "ctask.h"
#include "cvbc.h"
#if defined ewmix2 || defined ewmix3
# include "ctmngr.h"
# include "horizmix.h"
#endif
#include "cvmix.h"
#include "emode.h"
#include "grdvar.h"
#include "index.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"
#include "slabs.h"
#include "switch.h"
#include "temp.h"
#ifdef upwind3
# include "upwnd.h"
#endif

c#ifdef solar_penetr   
# if !defined biotic 
#include "solarpenetr.h"
# include "coord.h"

      real     bj_it(imt,km), b_opt(km+1)
# ifdef solar_penetr_diel_phys
     $,        b_optD(km+1)
# endif
     $,        bi_par(imt,km+1), bi_av(imt,km)
     $,        sourctC(imt,km)
     $,        bk_t_cm
     $,        hflux_factor

      real     bim0, av2max
# ifdef solar_penetr_diel_phys
     $,        bip0, corrI(imt), bipark(imt,km+1)
     $,        pi2c, pi4r, ccsc, cc90, av2maxc, av2maxs
     $,        bi_00, bi_smax
      integer  nn
# endif

# endif /* !biotic */ 
c#endif  /* solar_penetr */  

c    WGL Feb 15/07 Insert Shan Chen's code (from CAGMOD) here, but
c                  re-organize ifdef for proper selection
c

#if defined rhs_avg

c--------------------add for rh file -----------------------------
      real divux,    divuy,    divuz
      real divuisox, divuisoy, divuisoz
      real tmpyn,    tmpys

#endif

c    WGL Feb 14/07 End insert of Shan Chen's code (CAGMOD)

#ifdef abiotic
#include "abiotic.h"
#endif
c
      
#ifdef biotic
c
# include "biosource.h"
# include "bioqsol.h"
# ifdef bio_Fe_mask
#  include "biolfemap.h"
# endif

# if defined bio_varChlN || defined bio_diag_limgrowth \
                         || defined bio_diag_exportfluxes \
                         || defined bio_diag_photolight
#  include "carbon_bio_diag_3D.h"
# endif

# include "carbon_bio_diag_2D.h"
# include "carbon_ice.h"
c
# include "carbon_daily.h"
c
        
      real      bj_prod(imt,km), bj_np(imt,km)
     $,         bj_pn(imt,km), bj_pz(imt,km), bj_pd(imt,km)
     $,         bj_zn(imt,km), bj_zd(imt,km)
#ifdef bio_zoo_mort2
     $,         bj_zd2(imt,km)
#endif
     $,         bj_dn(imt,km)
     $,         bgrowth(imt,km), bgraze(imt,km)
#ifndef bio_PON_sink_vel
     $,         ponfz(imt,km), bj_npon(imt,km)
#endif
#ifdef bio_PON_sink_vel
     $,         ponfz(imt,km), bj_pon(imt,km)
#endif
#ifdef bio_N2fix
     $,         bn2fix(imt,km)
#endif
#ifdef bio_N2fixpr
     $,         bn2fix(imt,km)
#endif
# ifdef bio_Tfunc
     $,         Tfunc(imt,km)
# endif
# ifdef bio_Tfunc_re
     $,         Tfuncre(imt,km)
# endif
     $,         cafz(imt,km), bj_ca(imt,km)
#ifdef bio_CaCO3_rainr_temp
     $,         rainr_fctr(imt)
#endif
     $,         bj_n(imt,km), termL(imt,km), termN(imt,km)
c
     $,         bj_it(imt,km), b_opt(km+1)
     $,                        b_opto(km+1)
#ifdef bio_diel_dt
     $,         b_optD(km+1)
     $,         b_optDo(km+1)
#endif
     $,         bi_par(imt,km+1), bi_av(imt,km)
     $,         bi_paro(imt,km+1)
#ifdef bio_Paggr
     $,         bj_agg(imt,km)
#endif
#ifdef bio_varChlN
     $,         bj_chlrelax(imt,km)
# ifdef bio_varChlNnutr
     $,         termNth(imt,km)
# endif
#endif
        
      real      sourctC(imt,km,nt)


      real      ponfc(imt)
#ifndef bio_PON_sink_vel
     $,         donfr(km)
#endif

      real      bas, bim0, av2max
# ifdef bio_diel_dt
     $,         bip0, corrI(imt), bipark(imt,km+1)
     $,                           biparko(imt,km+1)
#  ifdef bio_diel_polarday
     $,         pi2c, pi4r, ccsc, cc90, av2maxc, av2maxs
     $,         bi_00, bi_smax
#  endif
# endif
     $,         bimsb, bimst
     $,         bk_t_cm, br_ik
     $,         bk_t_cmo
     $,         sbimsb, sbimst, sumbj_dn, tphadj, tzoadj

      real      bncc, bnrc2, bnbb, bnd0

      real      platt_polyproxy
# ifdef bio_diel_dt
      real      ein_polyproxy
      integer   nn
# endif
#endif  /* biotic */

        

#ifdef bioticOCMIP2
c        
      real bj_prod(imt,km), bj_dp(imt,km)
     $,         popfz(imt,km), bj_ppop(imt,km)
     $,         cafz(imt,km), bj_ca(imt,km)
     $,         bj_po4(imt,km), ro2p(imt,km)
        
      real dopfr(km), po4tau(km), popfc(imt)
        
# include "biosourceOCMIP2.h"
# include "bioPO4map.h"
# include "coord.h"
c
#endif  /* bioticOCMIP2 */
        
#if defined biotic || defined bioticOCMIP2 || defined cfc1112
c
# if defined holefilling || defined holefilling_last
      real sumhtb(nt), sumdta(nt)
      real taold(imt,km,nt), tanew(imt,km,nt)
      real boxfxh, fxh, tafctr
# endif
c
#endif  /* biotic OR bioticOCMIP2 OR cfc1112 */
        

      real twodt(km)

#if defined  rhs_avg
      real    twodtr
      integer n
#endif
 
      integer i,j, k, m, jdiff, kz, mt2, nl
      real tad, tmix, zwkrivr

                                                                               
#if defined fullconvect || defined pwpmix
c KZ 1999/03/22 Adding full convection (Rahmstorf)
c
# if defined convectout && !defined pwpmix
c KZ 1999/06/14 Adding convectout capability when fullconvect
#  include "nconh.h"
# endif  /* convectout */
c
# include "fullconv.h"

      common /cstate/ to(km), so(km), c(km,9)
# ifdef pwpmix
c KZ Oct 1999
c Added if defined pwpmix, to get sigo as well (needed in Rb calculation)

     $,         sigo(km)
# endif  /* pwpmix */

      real    dens, tq, sq, c
c
c-----------------------------------------------------------------------
c     statement function
c-----------------------------------------------------------------------
c
      dens (tq, sq, k) = (c(k,1) + (c(k,4) + c(k,7)*sq)*sq +
     $                   (c(k,3) + c(k,8)*sq + c(k,6)*tq)*tq)*tq +
     $                   (c(k,2) + (c(k,5) + c(k,9)*sq)*sq)*sq
c
c-----------------------------------------------------------------------

#endif   /* fullconvect */


#ifndef keepterms

c---------------------------------------------------------------------
c     define operators using statement functions ...
c     otherwise they will be dimensioned in "slabs.h"
c---------------------------------------------------------------------

# include "fdift.h"
#endif
      R_START_
#include "start.h"  /* This contains executable statements */
c

c#ifdef solar_penetr   
# if !defined biotic 
      hflux_factor      = c100 / rho_cp_o
#endif

      if (j .eq. jsrow) then
c
c-----------------------------------------------------------------------
c       on the first row of a task:
c
c       1) compute the advective coefficients at the south face of the
c          "t" grid box for the next row (jsrow+1)
c
c       2) return
c
c-----------------------------------------------------------------------
c     remove the do-100 and do-170 loops found in MOM 1.1
c-----------------------------------------------------------------------
c
c     if "isopycmix" is defined, compute the flux at the center of the 
c     southern face of the "t" grid box, "es", for the next row
c
#ifdef isopycmix

        do 175 m=1,nt
          call isop1 (j, m)
 175    continue

#endif
c
#ifdef upwind3
        do m=1,nt
          do k=1,km
            do i=2,imtm1
            tplusys(i,k,m) = fm(i,k,jp)*talfy(j,1)*t(i,k,jp,nc,m)
     &                      +fm(i,k,jm)*tgamy(j,1)*t(i,k,jm,nc,m)
     &                      +(tbety(j,1)+(1.-fm(i,k,jp))*talfy(j,1)
     &                                  +(1.-fm(i,k,jm))*tgamy(j,1))
     &                       *t(i,k,jc,nc,m)*fm(i,k,jc)
            tmnusys(i,k,m) = fm(i,k,jc)*tbety(j,2)*t(i,k,jc,nc,m)
     &                      +fm(i,k,jpp) *tdely(j,2)*t(i,k,jpp,nc,m)
     &                      +(talfy(j,2)+(1.-fm(i,k,jc))*tbety(j,2)
     &                                  +(1.-fm(i,k,jpp) )*tdely(j,2))
     &                       *t(i,k,jp,nc,m)*fm(i,k,jp)
            enddo
          enddo
        enddo
c
#endif

        do i=1,imt
c#ifdef solar_penetr   
# if !defined biotic 
# ifdef solar_penetr_diag_phys

           a_bk_t(i,j)   = c0

# endif
#endif

#ifdef biotic
c     
           btotp(i,j) = c0
           bexpp(i,j) = c0
           bgrzz(i,j) = c0
           bspon(i,j) = c0
           bscac(i,j) = c0
           bexpc(i,j) = c0
c     
           bjnit(i,j) = c0
           bjphy(i,j) = c0
           bjzoo(i,j) = c0
           bjdet(i,j) = c0
# ifdef bio_varChlN
           bjchl(i,j) = c0
# endif
           bjdic(i,j) = c0
           bjalk(i,j) = c0
           bjcac(i,j) = c0
c     
           bjnp(i,j) = c0
           bjpd(i,j) = c0
           bjpn(i,j) = c0
# ifdef bio_Paggr
           bjpagg(i,j)= c0
# endif
c
           bjzn(i,j)  = c0
           bjzd(i,j)  = c0
# ifdef bio_zoo_mort2
           bjzd2(i,j) = c0
# endif
c
           bjdn(i,j)   = c0
           bjpon(i,j)  = c0
c           
# ifdef bio_N2fix
           bn2fixs(i,j) = c0
# endif
# ifdef bio_N2fixpr
           bn2fixs(i,j) = c0
           bjn2f(i,j)   = c0
c          data bn2coef/0.408,0.349,0.156,0.062,0.025/
# endif
# ifdef bio_varChlN
c
           bjnch(i,j)   = c0
           bjrlx(i,j)   = c0
c
           do k=1,km
              bthbalz  (i,k) = c0
              bthchlnz (i,k) = c0
              rhochlz  (i,k) = c0
              balphathz(i,k) = c0
           enddo
# endif

# ifdef bio_diag_limgrowth
c     
           bnil(i,j) = c0
           blil(i,j) = c0
           bfel(i,j) = c0

           do k=1,lev_eu
              bnilz(i,k) = c0
              blilz(i,k) = c0
              bfelz(i,k) = c0
           enddo
c
# endif
           
# ifdef bio_diag_photolight
c     
           a_dayl (i,j) = 12.0
c
           do k=1,km
              a_bk_t(i,k)   = c0
              a_bas(i,k)    = c0
              a_bimst(i,k)  = c0
              a_bimsb(i,k)  = c0
              a_sbimst(i,k) = c0
              a_sbimsb(i,k) = c0
           enddo
# endif
           
# ifdef bio_diag_efratio
           bfrat(i,j)   = c0
           berat(i,j)   = c0
# endif
           
# ifdef bio_diag_exportfluxes
           do k=1,km
              bcafz(imt,k)  = c0
              bponfz(imt,k) = c0
           enddo
# endif

#endif  /* biotic */

        enddo          /* i loop */

#include "fini.h"
      R_FINI_
        return
      else



#ifdef ewmix2
c     WGL April 9, 2002 The ewmix2 code that was tested in lfp/lfq
c                       and originally appeared in LFD has been
c                       been included here. This is the modification
c                       allows mixing single grids between 2 different
c                       (but adjacent) latitudes.
c     WGL January 7, 2002
c     ewmix2 added
c
c     This scheme requires that the two places to be mixed happen to be
c     one latitude away from each other. In particular, the ATL side MUST
c     be 1 lower than the Mediterranean side. There is a test to ensure this!
c     If this is true, then before any calculations are done, complete east-west
c     mixing between appropriate locations is performed BEFORE any other
c     calculations are done within tracer.
c
c       FOr 192x96 cgcm3
c       j = 68   a =  .3472692738E+11 m^2    : 0.506124747863
c       j = 69   a =  .3388644813E+11 m^2    : 0.493875252137
c

      if (j.eq.jatlmx) then
         jdiff = jmedmx - jatlmx
         if (jdiff.ne.1)              call xit('ewmix2',-1)
         do 182 m = 1,nt
            do 180 k = 1,nmedmx
               tmix = t(imedmx,k,jp,nc,m) * 0.493875252137d0
     &              + t(iatlmx,k,jc,nc,m) * 0.506124747863d0
               t(imedmx,k,jp,nc,m) = tmix
               t(iatlmx,k,jc,nc,m) = tmix
  180       continue
  182    continue
      endif

#endif

#ifdef ewmix3
c     WGL Oct 28/05 Implement new version of ewmix2 from WM's MEVMOD
c             and call this option ewmix3.

c
c     WM Sep 13, 2005 Modified to implement ewmix2 mixing at Gibralter
c     through source function with relaxation const of 40d
c
c     WGL April 9, 2002 The ewmix2 code that was tested in lfp/lfq
c                       and originally appeared in LFD has been
c                       been included here. This is the modification
c                       allows mixing single grids between 2 different
c                       (but adjacent) latitudes.
c     WGL January 7, 2002
c     ewmix2 added
c
c     This scheme requires that the two places to be mixed happen to be
c     one latitude away from each other. In particular, the ATL side MUST
c     be 1 lower than the Mediterranean side. There is a test to ensure this!
c     If this is true, then before any calculations are done,complete east-west
c     mixing between appropriate locations is performed BEFORE any other
c     calculations are done within tracer.
c
c       FOr 192x96 cgcm3
c       j = 68   a =  .3472692738E+11 m^2    : 0.506124747863
c       j = 69   a =  .3388644813E+11 m^2    : 0.493875252137
c

      tconmed=secday/45.0d0
      if (j.eq.jatlmx) then
         jdiff = jmedmx - jatlmx
         if (jdiff.ne.1)              call xit('ewmix3',-1)
         do 182 m = 1,nt
            do 180 k = 1,nmedmx
               tmix = t(imedmx,k,jp,nm,m) * 0.493875252137d0
     &              + t(iatlmx,k,jc,nm,m) * 0.506124747863d0
               sourct(iatlmx,k,m) = sourct(iatlmx,k,m) +
     &              tconmed*(tmix - t(iatlmx,k,jc,nm,m))
 180        continue
 182     continue
      endif

      if (j.eq.jatlmx+1) then
         jdiff = jmedmx - jatlmx
         if (jdiff.ne.1)              call xit('ewmix3',-1)
         do 186 m = 1,nt
            do 184 k = 1,nmedmx
               tmix = t(imedmx,k,jc,nm,m) * 0.493875252137d0
     &              + t(iatlmx,k,jm,nm,m) * 0.506124747863d0
               sourct(imedmx,k,m) = sourct(imedmx,k,m) -
cwjm16dec05     &           tconmed*(tmix - t(iatlmx,k,jm,nm,m))*1.0248223
     &           tconmed*(tmix - t(iatlmx,k,jm,nm,m))*1.024802813407d0
 184        continue
 186     continue
      endif

#endif

c
c-----------------------------------------------------------------------
c       on all but the first row of a task:
c
c       1) compute the advective coefficients "fuw" at the west face of
c         the "t" grid box & "fvn" at the north face of the "t" grid box
c
c       2) initialize "w" & "tracers"
c-----------------------------------------------------------------------
c     "fuw" and "fvn" are already computed in "hrzdiv", so do not
c      compute them here (as did MOM 1.1)
c-----------------------------------------------------------------------

c     assign "fuw" and "fvn"

      do 200 k=1,km
        do 190 i=1,imt
          fuw(i,k) = fuwt1(i,k)
          fvn(i,k) = fvnt1(i,k)
 190    continue
 200  continue

#if defined upwind3 && defined isopycmix
      do k=1,km
        do i=2,imt
c         fuw(i,k) = fuw(i,k) + c2*uisop(i-1,k)*cstr(j)
          fuw(i,k) = fuw(i,k) +    uisop(i-1,k)           
        enddo
# ifdef cyclic
              fuw(1  ,k) = fuw(imtm1,k)
# endif
      enddo
#endif
c
      endif

c-----------------------------------------------------------------------
c     vertical velocity is already computed in "hrzdiv", so do not
c     compute it here (this is a change from MOM 1.1)
c-----------------------------------------------------------------------

        do 400 k=0,km
          do 390 i=istart,iend
            w(i,k) = wsouth(i,k)
 390      continue
 400    continue

#ifdef isopycmix
c
c         add fk3(i,k+1,3) (the zz term from isopycnal mixing) to
c         vdc(i,k) for use in implicit mixing

# ifdef kmix
          do 605 m=1,2
# endif

             do 610 i=1,imt
# ifdef kmix
                   vdc(i,km,m) = c0
# else
                   vdc(i,km)   = c0
# endif
610          continue

             do 630 k=1,kmm1
c
                do 620 i=1,imt
# ifdef kmix
                   vdc(i,k,m) = vdc(i,k,m) + fk3(i,k+1,3)
# else
                   vdc(i,k)   = vdc(i,k)   + fk3(i,k+1,3)
# endif
620             continue
630          continue

# ifdef kmix
605       continue
# endif
#endif

#ifdef upwind3
       do 10 k=1,km
         do 10 i=1,imt
             tal(i,k) = talf(k,2)
             tde(i,k) = tdel(k,2)
10     continue
       do 11 i=1,imt
         kz = kmt(i,j)
           if (kz.gt.0.and.kz.lt.km) then
             tal(i,kz-1) = tal(i,kz-1) + tde(i,kz-1)
             tde(i,kz-1) = c0
           endif
11     continue
c
        do k=1,km
          do i=2,imtm1
            fvtotn(i,k) = fvn(i,k)
# ifdef isopycmix
     &                             + visopn(i,k)*csu(j)
# endif
            fvtots(i,k) = fvst(i,k)
# ifdef isopycmix
     &                              + visops(i,k)*csu(j-1)
# endif
          enddo
        enddo
c
#endif

c#ifdef solar_penetr   
# if !defined biotic 

c init local arrays
c 
        do i = 1,imt
           do k=1,km
              bj_it(i,k)        = c0
              bi_av(i,k)        = c0
              sourctC(i,k)      = c0
           enddo
        enddo

        do k=1,km+1
           b_opt(k)       = c0
# ifdef solar_penetr_diel_phys
           b_optD(k)       = c0
# endif
           bi_par(i,k)    = c0
        enddo


c CASE 1 : daylength = 0.0
 
        if (dayl(j).eq.0.0) then
           do i=2,imtm1
              do k=1,km
                 bj_it(i,k)  = 0.0
                 bi_par(i,k) = 0.0
# ifdef solar_penetr_diel_phys
                 bipark(i,k) = 0.0
# endif 
                 bi_av(i,k)  = 0.0
                 bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * Chl_clim(i,j)

              enddo    /* k loop */

              if (eots) then
                 bkt_cdav(i,j) = bkt_cdav(i,j) + bk_t_cm
              endif
 
              bi_par(i,km+1) = 0.0

# ifdef solar_penetr_diel_phys
              bipark(i,km+1) = 0.0
# endif 
# ifdef solar_penetr_diag_phys
              a_bk_t(i,j)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m]
# endif 

           enddo    /* i loop */

           goto 3001

        endif

c CASE 2 : daylength <= 24 hrs
 

# ifdef solar_penetr_diel_phys
c
c CASE 2a : daylength = 24 hrs polar day
c
c12345678901234567890123456789012345678901234567890123456789012345678901
c 

        if (dayl(j).eq.24.0) then
 
           pi2c = pic/2.0
           pi4r = 4.0/pic
 
           ccsc = sin(yt(j)/radian)*sin(decl)
     $                        -cos(yt(j)/radian)*cos(decl)
           cc90 = sign(1.0,yt(j))*sin(decl)

           av2maxc = ccsc / ( ccsc + pi4r*(cc90-ccsc) )
 
           av2maxs = pi2c - pi2c*av2maxc
 
           do i=1,imt
 
c correction factor to make sure daily-mean of calculated I = OFSG
c 
              corrI(i) = 0.0
 
              do nn = 1,nstepsday
                 corrI(i) = corrI(i) +
     $                ( av2maxc +
     $                  av2maxs * sin( pic*tod(i,nn)/24.0 ) )
     $                 / nstepsday
              enddo
 
           enddo
 
           b_opt(1)  = 0.0
           b_optD(1) = 0.0
 
           do i=2,imtm1

           if (kmt(i,j).gt.0) then

              bi_00   = a_par * av2maxc * Snoice(i,j)

              bi_smax = a_par * av2maxs * Snoice(i,j)

              bip0 = ( bi_00 + bi_smax * sin( pic*tod(i,ntod)/24.0 ) )
     $                                    / corrI(i)

c array of daily-mean PAR no-ice irradiance at depth
c     
              bi_par(i,1) = a_par * Snoice(i,j)

c array of current diel PAR no-ice iradiance at depth
c     
              bipark(i,1) = bip0

              do k=1,kmt(i,j)
                 bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * Chl_clim(i,j)

              if (eots) then
                 bkt_cdav(i,j) = bkt_cdav(i,j) + bk_t_cm
              endif
              b_opt(k+1) =  b_opt(k) + bk_t_cm*dzt(k)
              b_optD(k+1)=  b_optD(k)+ bkt_pdav(i,j)*dzt(k)
 
              bi_par(i,k+1) = bi_par(i,1) * exp(-b_optD(k+1))
     $                                                   * fm(i,k+1,jc)
 
              bipark(i,k+1) = bipark(i,1) * exp(-b_opt(k+1))
     $                                                   * fm(i,k+1,jc)
 

              bi_av(i,k)    = (bi_par(i,k) - bi_par(i,k+1))
     $                                               / (bk_t_cm*dzt(k))
 
              enddo  /* k = 1, kmt(i,j) */

#  ifdef solar_penetr_diag_phys
              a_bk_t(i,j)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m]
#  endif 

c deal with temperature s/s terms
c 
              bj_it(i,1)      = (0.0           - bipark(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
              do k=2,kmt(i,j)-1
                 bj_it(i,k)   = (bipark(i,k) - bipark(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
              enddo
              bj_it(i,kmt(i,j)) = (bipark(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
 

              do k=kmt(i,j)+1,km
                 bj_it(i,k)  = 0.0
                 bi_par(i,k) = 0.0
                 bipark(i,k) = 0.0
                 bi_av(i,k)  = 0.0
              enddo
 
              bi_par(i,km+1) = 0.0
              bipark(i,km+1) = 0.0

           else
 
              do k=1,km
                 bj_it(i,k)  = 0.0
                 bi_par(i,k) = 0.0
                 bipark(i,k) = 0.0
                 bi_av(i,k)  = 0.0
 
# ifdef solar_penetr_diag_phys
                 a_bk_t(i,j)   = 0.0
# endif 
              enddo
 
           endif  /* if ocean point */
 
           enddo  /* i loop */


           goto 3001

        endif  /* if a polar day */

c
c CASE 2b : daylength < 24 hrs
c
c12345678901234567890123456789012345678901234567890123456789012345678901
c 

c calculate coeff for converting daily-mean to max I
c 
        av2max = (pic/2.0)*(24.0/dayl(j))
 

        do i=1,imt
 
c correction factor to make sure daily-mean of calculated I = OFSG
c 
           corrI(i) = 0.0
 
           do nn = 1,nstepsday
              corrI(i) = corrI(i) + (av2max/nstepsday) *
     $             max( sin( pic*(tod(i,nn)-dawn(j))/dayl(j) ) , 0.0 )
           enddo
 
        enddo
 
        b_opt(1)  = 0.0
        b_optD(1) = 0.0
 
        do i=2,imtm1
 
        if (kmt(i,j).gt.0) then
 
c bim0 is PAR fraction of the noon max no-ice insolation I_m_0
c 
           bim0 = a_par * av2max * Snoice(i,j)
 
c bip0 is the actual Ipar for current diel timestep
c 
           bip0 = bim0 *
     $          max( sin( pic*(tod(i,ntod)-dawn(j))/dayl(j) ) , 0.0 )
     $          / corrI(i)
 

c array of daily-mean PAR no-ice irradiance at depth
c 
           bi_par(i,1) = a_par * Snoice(i,j)
 
c array of current diel PAR no-ice iradiance at depth
c 
           bipark(i,1) = bip0
 
           do k=1,kmt(i,j)
              bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * Chl_clim(i,j)

              b_opt(k+1) =  b_opt(k) + bk_t_cm*dzt(k)
              b_optD(k+1)=  b_optD(k)+ bkt_pdav(i,j)*dzt(k)
 
              bi_par(i,k+1) = bi_par(i,1) * exp(-b_optD(k+1))
     $                                                   * fm(i,k+1,jc)
 
              bipark(i,k+1) = bipark(i,1) * exp(-b_opt(k+1))
     $                                                   * fm(i,k+1,jc)
 

              bi_av(i,k)    = (bi_par(i,k) - bi_par(i,k+1))
     $                                               / (bk_t_cm*dzt(k))

           enddo  /* k = 1, kmt(i,j) */

#  ifdef solar_penetr_diag_phys
           a_bk_t(i,j)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m]
#  endif

           if (eots) then
              bkt_cdav(i,j) = bkt_cdav(i,j) + bk_t_cm
           endif

c 
c deal with temperature s/s terms
c 
           bj_it(i,1)      = (0.0           - bipark(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
           do k=2,kmt(i,j)-1
              bj_it(i,k)   = (bipark(i,k) - bipark(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
           enddo
           bj_it(i,kmt(i,j)) = (bipark(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
 

# endif  /* solar_penetr_diel_phys */

# ifndef solar_penetr_diel_phys
 
c calculate coeff for converting daily-mean to max I
c 
           av2max = (pic/2)*(24.0/dayl(j))
 
           b_opt(1)  = 0.0
 
           do i=2,imtm1
 
           if (kmt(i,j).gt.0) then
 
c bim0 is the PAR fraction of the no-ice noon max insolation I_m_0
c 
              bim0 = a_par * av2max * Snoice(i,j)
 
c array of daily-mean PAR no-ice insolation
c 
              bi_par(i,1) = a_par * Snoice(i,j)
 
              do k=1,kmt(i,j)
 
                 bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * Chl_clim(i,j)

                 b_opt(k+1) =  b_opt(k) + bk_t_cm*dzt(k)
 
                 bi_par(i,k+1) = bi_par(i,1) * exp(-b_opt(k+1))
     $                                                   * fm(i,k+1,jc)
 
                 bi_av(i,k)    = (bi_par(i,k) - bi_par(i,k+1))
     $                                               / (bk_t_cm*dzt(k))

              enddo  /* k = 1, kmt(i,j) */

#  ifdef solar_penetr_diag_phys
              a_bk_t(i,j)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m]
#  endif  

              if (eots) then
                 bkt_cdav(i,j) = bkt_cdav(i,j) + bk_t_cm
              endif
 
c deal with temperature s/s terms
c 
              bj_it(i,1)      = (0.0           - bi_par(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
              do k=2,kmt(i,j)-1
                 bj_it(i,k)   = (bi_par(i,k) - bi_par(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
              enddo
              bj_it(i,kmt(i,j)) = (bi_par(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
 
# endif  /* NOT solar_penetr_diel_phys */

              do k=kmt(i,j)+1,km
                 bj_it(i,k)  = 0.0
                 bi_par(i,k) = 0.0
# ifdef solar_penetr_diel_phys
                 bipark(i,k) = 0.0
# endif 
                 bi_av(i,k)  = 0.0
              enddo

              bi_par(i,km+1) = 0.0
# ifdef solar_penetr_diel_phys
              bipark(i,km+1) = 0.0
# endif 
 
           else   /* i.e. if NOT ocean point */

              do k=1,km
                 bj_it(i,k)  = 0.0
                 bi_par(i,k) = 0.0
# ifdef solar_penetr_diel_phys
                 bipark(i,k) = 0.0
# endif 
                 bi_av(i,k)  = 0.0
 
              enddo
 
#ifdef solar_penetr_diag_phys
              a_bk_t(i,j)   = 0.0
# endif 
           endif  /* if ocean point */
 

        enddo  /* i loop */
 

 3001      continue

        do k=1,km
           do i=2,imtm1
 
c Temperature s/s term due to light penetration
c 
              sourctC(i,k)   = bj_it(i,k)
              sourct (i,k,1) = sourct (i,k,1) + sourctC(i,k)
c# ifdef solar_penetr_noice2
     $                        *solicemskt(i,j)
c# endif
           enddo
        enddo

# endif /* !biotic */ 
c#endif  /* solar_penetr */  



#ifdef biotic
c init local arrays
c
        do i = 1,imt
           do k=1,km

              bj_prod(i,k)      = c0
              bj_np(i,k)        = c0
              bj_pn(i,k)        = c0
              bj_pz(i,k)        = c0
              bj_pd(i,k)        = c0
              bj_zn(i,k)        = c0
              bj_zd(i,k)        = c0
#ifdef bio_zoo_mort2
              bj_zd2(i,k)       = c0
#endif
              bj_dn(i,k)        = c0
              bgrowth(i,k)      = c0
              bgraze(i,k)       = c0
#ifndef bio_PON_sink_vel
              ponfz(i,k)        = c0
              bj_npon(i,k)      = c0
#endif                        
#ifdef bio_PON_sink_vel       
              bj_pon(i,k)       = c0
              ponfz(i,k)        = c0
#endif
#ifdef bio_N2fix
              bn2fix(i,k)       = c0
#endif                        
#ifdef bio_N2fixpr            
              bn2fix(i,k)       = c0
#endif                        
# ifdef bio_Tfunc
              Tfunc(i,k)        = c0
# endif                       
# ifdef bio_Tfunc_re
              Tfuncre(i,k)      = c0
# endif                       
              cafz(i,k)         = c0
              bj_ca(i,k)        = c0
              bj_n(i,k)         = c0
              termL(i,k)        = c0
              termN(i,k)        = c0
# ifdef bio_varChlNnutr
              termNth(i,k)      = c0
# endif
              bj_it(i,k)        = c0
              bi_av(i,k)        = c0
#ifdef bio_Paggr              
              bj_agg(i,k)       = c0
#endif                        

              do m = 1,nt
                 sourctC(i,k,m) = c0
              enddo

           enddo   /*   k   */

        
           ponfc(i)          = c0

#ifdef bio_CaCO3_rainr_temp   
           rainr_fctr(i)     = c0
#endif                        

        enddo    /*   i   */

#ifndef bio_PON_sink_vel      
        do k=1,km
           donfr(k)       = c0
        enddo
#endif

        do k=1,km+1
           b_opt(k)       = c0
           b_opto(k)       = c0
#ifdef bio_diel_dt
           b_optD(k)       = c0
           b_optDo(k)       = c0
#endif
           bi_par(i,k)    = c0
           bi_paro(i,k)    = c0
        enddo

c
c move Tfunc calculation here
c
#ifdef bio_Tfunc
        do k=1,km
           do i=2,imtm1
              Tfunc(i,k) = exp( (-aTfunc) * (
     $          (1.0/(min(t(i,k,jc,nm,1),30.0)+273.15))
     $        - (1.0/303.15) ) )
           enddo
        enddo
#endif
        

#ifdef bio_Tfunc_re
        do k=1,km
           do i=2,imtm1
              Tfuncre(i,k) = exp( (-aTfunc_re) * (
     $          (1.0/(min(t(i,k,jc,nm,1),30.0)+273.15))
     $        - (1.0/303.15) ) )
           enddo
        enddo
#endif
        
c
c move termN N limitation term calculation here
c
        do k=1,km
           do i=2,imtm1
              termN(i,k) = t(i,k,jc,nm,5)/(bk_n_mol+t(i,k,jc,nm,5))
              termN(i,k) = max( termN(i,k), 0.0 )
#ifdef bio_varChlNnutr
c              termNth(i,k) = t(i,k,jc,nm,5)/(0.5e-3+t(i,k,jc,nm,5))
c              termNth(i,k) = t(i,k,jc,nm,5)/(0.25e-3+t(i,k,jc,nm,5))

              termNth(i,k) = t(i,k,jc,nm,5)/(0.1e-3+t(i,k,jc,nm,5))
              termNth(i,k) = max( termNth(i,k), 0.0 )

#endif
           enddo
        enddo
        

c CASE 1 : daylength = 0.0

        if (dayl(j).eq.0.0) then
           bas = 0.0
           do i=2,imtm1
              do k=1,km
                 termL(i,k)  = 0.0
                 bj_it(i,k)  = 0.0
                 bi_par(i,k) = 0.0
                 bi_paro(i,k) = 0.0
# ifdef bio_diel_dt
                 bipark(i,k) = 0.0
                 biparko(i,k) = 0.0
# endif
                 bi_av(i,k)  = 0.0

                 bk_t_cmo = bk_w_cm +
     $                bk_chl_cm_g * Chl_clim(i,j)

# ifndef bio_varChlN
                 bk_t_cm = bk_w_cm +
     $                bk_c_cm_mol * ( t(i,k,jc,nm,6) + t(i,k,jc,nm,8) )
# endif

#ifdef bio_varChlN
                 bthbalz(i,k)   = bth_m_N * mskocn(i,j)
# ifdef bio_varChlNnutr
                 bthbalz(i,k) = bthbalz(i,k) * termNth(i,k)
# endif
                 if (t(i,k,jc,nm,6).gt.c0) then
                    bthchlnz(i,k) = max(t(i,k,jc,nm,9),0.0)
     $                                                 / t(i,k,jc,nm,6)
                    bthchlnz(i,k) = min( bthchlnz(i,k), bth_m_N )
     $                * mskocn(i,j)
                 else
                    bthchlnz(i,k) = 0.0
                 endif

                 rhochlz(i,k)   = 0.0

                 balphathz(i,k) = balchl_N * bthchlnz(i,k)
     $                * mskocn(i,j)

                 bj_chlrelax(i,k) = 0.0

# ifdef bio_lightatt_chl1
                 bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * t(i,k,jc,nm,9)
# endif
# ifdef bio_lightatt_chl2
                 bk_t_cm = ( 0.027 +
     $                0.0518 * (t(i,k,jc,nm,9)*1000.0)**(0.428) )
     $                / 100.0                 
# endif

#endif

                 if (eots) then
                    bkt_cdav(i,j,k) = bkt_cdav(i,j,k) + bk_t_cm
                    bkt_cdavo(i,j,k) = bkt_cdavo(i,j,k) + bk_t_cmo
                 endif


              enddo    /* k loop */

              bi_par(i,km+1) = 0.0
              bi_paro(i,km+1) = 0.0
# ifdef bio_diel_dt
              bipark(i,km+1) = 0.0
              biparko(i,km+1) = 0.0
# endif

#ifdef bio_diag_photolight
c
              do k=1, km
                 a_bk_t(i,k)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m]
                 a_bas(i,k)    = c0
                 a_bimst(i,k)  = c0
                 a_bimsb(i,k)  = c0
                 a_sbimst(i,k) = c0
                 a_sbimsb(i,k) = c0
              enddo

              a_dayl(i,j)   = c0
#endif

           enddo    /* i loop */

#ifdef bio_diag_photolight
           a_dayl(  1,j) = a_dayl(imtm1,j)
           a_dayl(imt,j) = a_dayl(    2,j)
#endif

           goto 2001

        endif


c CASE 2 : daylength <= 24 hrs


#ifdef bio_diel_dt

# ifdef bio_diel_polarday

c CASE 2a : daylength = 24 hrs polar day
c12345678901234567890123456789012345678901234567890123456789012345678901
c

        if (dayl(j).eq.24.0) then

           pi2c = pic/2.0
           pi4r = 4.0/pic

           ccsc = sin(yt(j)/radian)*sin(decl)
     $                        -cos(yt(j)/radian)*cos(decl)
           cc90 = sign(1.0,yt(j))*sin(decl)
           
           av2maxc = ccsc / ( ccsc + pi4r*(cc90-ccsc) )

           av2maxs = pi2c - pi2c*av2maxc

           do i=1,imt

c correction factor to make sure daily-mean of calculated I = OFSG
c
              corrI(i) = 0.0

              do nn = 1,nstepsday
                 corrI(i) = corrI(i) + 
     $                ( av2maxc +
     $                  av2maxs * sin( pic*tod(i,nn)/24.0 ) )
     $                 / nstepsday
              enddo

           enddo

           b_opt(1)  = 0.0
           b_optD(1) = 0.0
           b_opto(1)  = 0.0
           b_optDo(1) = 0.0

           do i=2,imtm1

           if (kmt(i,j).gt.0) then

              bi_00   = a_par * av2maxc * Snoice(i,j)
              
              bi_smax = a_par * av2maxs * Snoice(i,j)

              bip0 = ( bi_00 + bi_smax * sin( pic*tod(i,ntod)/24.0 ) )
     $             / corrI(i)

c array of daily-mean PAR no-ice irradiance at depth
c
              bi_par(i,1) = a_par * Snoice(i,j) 
              bi_paro(i,1) = a_par * Snoice(i,j) 

c array of current diel PAR no-ice iradiance at depth
c
              bipark(i,1) = bip0 
              biparko(i,1) = bip0 

           do k=1,kmt(i,j)


              bk_t_cmo = bk_w_cm +
     $                bk_chl_cm_g * Chl_clim(i,j)
# ifndef bio_varChlN
              bk_t_cm = bk_w_cm + 
     $                 bk_c_cm_mol * ( t(i,k,jc,nm,6) + t(i,k,jc,nm,8) )
# endif

#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
              bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * t(i,k,jc,nm,9)
# endif
# ifdef bio_lightatt_chl2
              bk_t_cm = ( 0.027 +
     $                0.0518 * (t(i,k,jc,nm,9)*1000.0)**(0.428) )
     $                /100.0
# endif
#endif

              if (eots) then
                 bkt_cdav(i,j,k) = bkt_cdav(i,j,k) + bk_t_cm
                 bkt_cdavo(i,j,k) = bkt_cdavo(i,j,k) + bk_t_cmo
              endif


#ifdef kzkt
              if (k.eq.1) then
                 if ((j.eq.28).and.(i.eq.25)) then
c SO point :  i,j = 25,28
                    write(6,*)'SO: k_t = ',itt,i,j,bk_t_cm
                 elseif ((j.eq.45).and.(i.eq.108)) then
c EP point :  i,j = 108,45
                    write(6,*)'EP: k_t = ',itt,i,j,bk_t_cm
                 elseif ((j.eq.75).and.(i.eq.182)) then
c NA point :  i,j = 182,75
                    write(6,*)'NA: k_t = ',itt,i,j,bk_t_cm
                 endif
                 call flush(6)
              endif
#endif

              b_opt(k+1) =  b_opt(k) + bk_t_cm*dzt(k)
              b_optD(k+1)=  b_optD(k)+ bkt_pdav(i,j,k)*dzt(k)

              bi_par(i,k+1) = bi_par(i,1) * exp(-b_optD(k+1))
     $                                                   * fm(i,k+1,jc)

              bipark(i,k+1) = bipark(i,1) * exp(-b_opt(k+1))
     $                                                   * fm(i,k+1,jc)
              b_opto(k+1) =  b_opto(k) + bk_t_cmo*dzt(k)
              b_optDo(k+1)=  b_optDo(k)+ bkt_pdavo(i,j,k)*dzt(k)

              bi_paro(i,k+1) = bi_paro(i,1) * exp(-b_optDo(k+1))
     $                                                   * fm(i,k+1,jc)

              biparko(i,k+1) = biparko(i,1) * exp(-b_opto(k+1))
     $                                                   * fm(i,k+1,jc)

              bi_av(i,k)    = (bi_par(i,k) - bi_par(i,k+1))
     $                                               / (bk_t_cm*dzt(k))

#ifdef bio_varChlN
c
# ifndef bio_Tfunc
              bthbalz(i,k)  = bth_m_N * mskocn(i,j) /
     $                ( 1.0 + bth_b*bi_av(i,k) )
# endif

# ifdef bio_Tfunc
              bthbalz(i,k)  = bth_m_N * mskocn(i,j) /
     $                ( 1.0 + bth_b * bi_av(i,k) /
     $                            ( Tfunc(i,k) )   )
# endif

# ifdef bio_varChlNnutr
              bthbalz(i,k) = bthbalz(i,k) * termNth(i,k)
# endif

              if (t(i,k,jc,nm,6).gt.c0) then
                 bthchlnz(i,k) = max(t(i,k,jc,nm,9),0.0)
     $                                                 / t(i,k,jc,nm,6)
                 bthchlnz(i,k) = min( bthchlnz(i,k), bth_m_N )
     $                * mskocn(i,j)
              else
                 bthchlnz(i,k) = 0.0
              endif


              balphathz(i,k) = balchl_N * bthchlnz(i,k)
     $                * mskocn(i,j)

              bj_chlrelax(i,k) = br_tau * max(t(i,k,jc,nm,6),0.0)
     $                 * ( bthbalz(i,k) - bthchlnz(i,k) )

#endif


c A = v_m*PH/k_t
c bas is Ab_star = A / (v_m PH delz) = 1.0/(bk_t delz)
c it is normalized to biomass
c
              bas     = 1.0 / (bk_t_cm*dzt(k))
     $                * mskocn(i,j)

c reciprocal Ik = 1/Ik = alpha/(v_m*f(Temp))
c

#ifndef bio_varChlN
# ifndef bio_Tfunc
              br_ik = balpha/  bv_m                ! now in 1/(W/m^2)
c                                                  ! to match Qsol in W/m^2
# endif
# ifdef bio_Tfunc
              br_ik = balpha/( bv_m * Tfunc(i,k) ) ! now in 1/(W/m^2) 
c                                                  ! to match Qsol in W/m^2
# endif
#endif

#ifdef bio_varChlN
# ifndef bio_Tfunc
              br_ik = balphathz(i,k)/ bv_m         ! now in 1/(W/m^2)
c                                                  ! to match Qsol in W/m^2
# endif
# ifdef bio_Tfunc
              br_ik = balphathz(i,k) / 
     $                       ( bv_m * Tfunc(i,k) ) ! now in 1/(W/m^2) 
c                                                  ! to match Qsol in W/m^2
# endif
#endif

c bims is Im_star = I_p_0 / Ik
c
              bimst = bip0 * br_ik * exp(-b_opt(k))
              bimsb = bimst * exp(-bk_t_cm*dzt(k))


c calculate the elliptic integral
c
              sbimst = ein_polyproxy(bimst)
              sbimsb = ein_polyproxy(bimsb)

              termL(i,k) = bas * (sbimst - sbimsb)

c make sure termL(i,k) is between 0.0 and 1.0
c
              termL(i,k) = max(termL(i,k), 0.0)
              termL(i,k) = min(termL(i,k), 1.0)

#ifdef bio_diag_photolight
c
              a_bk_t(i,k)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m] 
              a_bas(i,k)    = bas            * mskocn(i,j) ! nondim
              a_bimst(i,k)  = bimst          * mskocn(i,j) ! nondim
              a_bimsb(i,k)  = bimsb          * mskocn(i,j) ! nondim
              a_sbimst(i,k) = sbimst         * mskocn(i,j) ! nondim
              a_sbimsb(i,k) = sbimsb         * mskocn(i,j) ! nondim
#endif

           enddo  /* k = 1, kmt(i,j) */
           
#ifdef bio_diag_photolight
           a_dayl(i,j)   = dayl(j) ! [h]
#endif

           termL(i,kmt(i,j)) = bas * sbimst
           termL(i,kmt(i,j)) = max(termL(i,kmt(i,j)), 0.0)
           termL(i,kmt(i,j)) = min(termL(i,kmt(i,j)), 1.0)


c
c deal with temperature s/s terms
c
# ifdef bio_cmoc_chl_solar_heating
           bj_it(i,1)      = (0.0           - bipark(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
           do k=2,kmt(i,j)-1
              bj_it(i,k)   = (bipark(i,k) - bipark(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
           enddo
           bj_it(i,kmt(i,j)) = (bipark(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
# else
           bj_it(i,1)      = (0.0           - biparko(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
           do k=2,kmt(i,j)-1
              bj_it(i,k)   = (biparko(i,k) - biparko(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
           enddo
           bj_it(i,kmt(i,j)) = (biparko(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
# endif

           do k=kmt(i,j)+1,km
#ifdef bio_varChlN
              bthbalz(i,k)   = 0.0
              bthchlnz(i,k)  = 0.0
              balphathz(i,k) = 0.0
              bj_chlrelax(i,k) = 0.0
#endif
              termL(i,k)  = 0.0
              bj_it(i,k)  = 0.0
              bi_par(i,k) = 0.0
              bi_paro(i,k) = 0.0
# ifdef bio_diel_dt
              bipark(i,k) = 0.0
              biparko(i,k) = 0.0
# endif
              bi_av(i,k)  = 0.0
           enddo

           bi_par(i,km+1) = 0.0
           bi_paro(i,km+1) = 0.0
# ifdef bio_diel_dt
           bipark(i,km+1) = 0.0
           biparko(i,km+1) = 0.0
# endif

        else

           do k=1,km
#ifdef bio_varChlN
              bthbalz(i,k)   = 0.0
              bthchlnz(i,k)  = 0.0
              balphathz(i,k) = 0.0
              bj_chlrelax(i,k) = 0.0
#endif
              termL(i,k)  = 0.0
              bj_it(i,k)  = 0.0
              bi_par(i,k) = 0.0
              bi_paro(i,k) = 0.0
# ifdef bio_diel_dt
              bipark(i,k) = 0.0
              biparko(i,k) = 0.0
# endif
              bi_av(i,k)  = 0.0

#ifdef bio_diag_photolight
c
              a_bk_t(i,k)   = 0.0
              a_bas(i,k)    = 0.0
              a_bimst(i,k)  = 0.0
              a_bimsb(i,k)  = 0.0
              a_sbimst(i,k) = 0.0
              a_sbimsb(i,k) = 0.0
#endif
           enddo

        endif  /* if ocean point */


        enddo  /* i loop */


#ifdef bio_diag_photolight
        a_dayl(  1,j) = a_dayl(imtm1,j)
        a_dayl(imt,j) = a_dayl(    2,j)
#endif

        goto 2001

        endif  /* bio_diel_polarday  */

# endif  /* bio_diel_polarday */


c calculate coeff for converting daily-mean to max I
c
        av2max = (pic/2.0)*(24.0/dayl(j))


        do i=1,imt

c correction factor to make sure daily-mean of calculated I = OFSG
c
           corrI(i) = 0.0

           do nn = 1,nstepsday
              corrI(i) = corrI(i) + (av2max/nstepsday) * 
     $             max( sin( pic*(tod(i,nn)-dawn(j))/dayl(j) ) , 0.0 )
           enddo

        enddo

        b_opt(1)  = 0.0
        b_optD(1) = 0.0
        b_opto(1)  = 0.0
        b_optDo(1) = 0.0

        do i=2,imtm1

        if (kmt(i,j).gt.0) then

c bim0 is PAR fraction of the noon max no-ice insolation I_m_0
c
           bim0 = a_par * av2max * Snoice(i,j)

c bip0 is the actual Ipar for current diel timestep
c
           bip0 = bim0 * 
     $          max( sin( pic*(tod(i,ntod)-dawn(j))/dayl(j) ) , 0.0 )
     $          / corrI(i)

           
c array of daily-mean PAR no-ice irradiance at depth
c
           bi_par(i,1) = a_par * Snoice(i,j) 
           bi_paro(i,1) = a_par * Snoice(i,j) 

c array of current diel PAR no-ice iradiance at depth
c
           bipark(i,1) = bip0 
           biparko(i,1) = bip0 

           do k=1,kmt(i,j)


              bk_t_cmo = bk_w_cm +
     $                  bk_chl_cm_g * Chl_clim(i,j)

# ifndef bio_varChlN
              bk_t_cm = bk_w_cm + 
     $                 bk_c_cm_mol * ( t(i,k,jc,nm,6) + t(i,k,jc,nm,8) )
# endif

#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
              bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * t(i,k,jc,nm,9)
# endif
# ifdef bio_lightatt_chl2
              bk_t_cm = ( 0.027 +
     $                0.0518 * (t(i,k,jc,nm,9)*1000.0)**(0.428) )
     $                /100.0
# endif
#endif

              if (eots) then
                 bkt_cdav(i,j,k) = bkt_cdav(i,j,k) + bk_t_cm
                 bkt_cdavo(i,j,k) = bkt_cdavo(i,j,k) + bk_t_cmo
              endif


#ifdef kzkt
              if (k.eq.1) then
                 if ((j.eq.28).and.(i.eq.25)) then
c SO point :  i,j = 25,28
                    write(6,*)'SO: k_t = ',itt,i,j,bk_t_cm
                 elseif ((j.eq.45).and.(i.eq.108)) then
c EP point :  i,j = 108,45
                    write(6,*)'EP: k_t = ',itt,i,j,bk_t_cm
                 elseif ((j.eq.75).and.(i.eq.182)) then
c NA point :  i,j = 182,75
                    write(6,*)'NA: k_t = ',itt,i,j,bk_t_cm
                 endif
                 call flush(6)
              endif
#endif

              b_opt(k+1) =  b_opt(k) + bk_t_cm*dzt(k)
              b_optD(k+1)=  b_optD(k)+ bkt_pdav(i,j,k)*dzt(k)

              bi_par(i,k+1) = bi_par(i,1) * exp(-b_optD(k+1))
     $                                                   * fm(i,k+1,jc)

              bipark(i,k+1) = bipark(i,1) * exp(-b_opt(k+1))
     $                                                   * fm(i,k+1,jc)
              b_opto(k+1) =  b_opto(k) + bk_t_cmo*dzt(k)
              b_optDo(k+1)=  b_optDo(k)+ bkt_pdavo(i,j,k)*dzt(k)

              bi_paro(i,k+1) = bi_paro(i,1) * exp(-b_optDo(k+1))
     $                                                   * fm(i,k+1,jc)

              biparko(i,k+1) = biparko(i,1) * exp(-b_opto(k+1))
     $                                                   * fm(i,k+1,jc)


              bi_av(i,k)    = (bi_par(i,k) - bi_par(i,k+1))
     $                                               / (bk_t_cm*dzt(k))


#ifdef kzday
              write(*,*)'traceru bkt: i96j48k1 = '
     $             ,itt,i,j,k,eots,b_optD(k),bkt_pdav(i,j,k)
     $             ,bi_par(i,k),bi_av(i,k)
#endif


#ifdef bio_varChlN
c
# ifndef bio_Tfunc
              bthbalz(i,k)  = bth_m_N * mskocn(i,j) /
     $                ( 1.0 + bth_b*bi_av(i,k) )
# endif

# ifdef bio_Tfunc
              bthbalz(i,k)  = bth_m_N * mskocn(i,j) /
     $                ( 1.0 + bth_b * bi_av(i,k) /
     $                            ( Tfunc(i,k) )   )
# endif

# ifdef bio_varChlNnutr
              bthbalz(i,k) = bthbalz(i,k) * termNth(i,k)
# endif

              if (t(i,k,jc,nm,6).gt.c0) then
                 bthchlnz(i,k) = max(t(i,k,jc,nm,9),0.0)
     $                                                 / t(i,k,jc,nm,6)
                 bthchlnz(i,k) = min( bthchlnz(i,k), bth_m_N )
     $                * mskocn(i,j)
              else
                 bthchlnz(i,k) = 0.0
              endif


              balphathz(i,k) = balchl_N * bthchlnz(i,k)
     $                * mskocn(i,j)

              bj_chlrelax(i,k) = br_tau * max(t(i,k,jc,nm,6),0.0)
     $                 * ( bthbalz(i,k) - bthchlnz(i,k) )

#endif


c A = v_m*PH/k_t
c bas is Ab_star = A / (v_m PH delz) = 1.0/(bk_t delz)
c it is normalized to biomass
c
              bas     = 1.0 / (bk_t_cm*dzt(k))
     $                * mskocn(i,j)

c reciprocal Ik = 1/Ik = alpha/(v_m*f(Temp))
c

#ifndef bio_varChlN
# ifndef bio_Tfunc
              br_ik = balpha/  bv_m                ! now in 1/(W/m^2)
c                                                  ! to match Qsol in W/m^2
# endif
# ifdef bio_Tfunc
              br_ik = balpha/( bv_m * Tfunc(i,k) ) ! now in 1/(W/m^2) 
c                                                  ! to match Qsol in W/m^2
# endif
#endif

#ifdef bio_varChlN
# ifndef bio_Tfunc
              br_ik = balphathz(i,k)/ bv_m         ! now in 1/(W/m^2)
c                                                  ! to match Qsol in W/m^2
# endif
# ifdef bio_Tfunc
              br_ik = balphathz(i,k) / 
     $                       ( bv_m * Tfunc(i,k) ) ! now in 1/(W/m^2) 
c                                                  ! to match Qsol in W/m^2
# endif
#endif

c bims is Im_star = I_p_0 / Ik
c
              bimst = bip0 * br_ik * exp(-b_opt(k))
              bimsb = bimst * exp(-bk_t_cm*dzt(k))

c calculate the elliptic integral
c
              sbimst = ein_polyproxy(bimst)
              sbimsb = ein_polyproxy(bimsb)

              termL(i,k) = bas * (sbimst - sbimsb)

c make sure termL(i,k) is between 0.0 and 1.0
c
              termL(i,k) = max(termL(i,k), 0.0)
              termL(i,k) = min(termL(i,k), 1.0)

#ifdef bio_diag_photolight
c
              a_bk_t(i,k)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m] 
              a_bas(i,k)    = bas            * mskocn(i,j) ! nondim
              a_bimst(i,k)  = bimst          * mskocn(i,j) ! nondim
              a_bimsb(i,k)  = bimsb          * mskocn(i,j) ! nondim
              a_sbimst(i,k) = sbimst         * mskocn(i,j) ! nondim
              a_sbimsb(i,k) = sbimsb         * mskocn(i,j) ! nondim
#endif

           enddo  /* k = 1, kmt(i,j) */
           
#ifdef bio_diag_photolight
           a_dayl(i,j)   = dayl(j) ! [h]
#endif

           termL(i,kmt(i,j)) = bas * sbimst
           termL(i,kmt(i,j)) = max(termL(i,kmt(i,j)), 0.0)
           termL(i,kmt(i,j)) = min(termL(i,kmt(i,j)), 1.0)


c
c deal with temperature s/s terms
c
# ifdef bio_cmoc_chl_solar_heating
           bj_it(i,1)      = (0.0           - bipark(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
           do k=2,kmt(i,j)-1
              bj_it(i,k)   = (bipark(i,k) - bipark(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
           enddo
           bj_it(i,kmt(i,j)) = (bipark(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
# else
           bj_it(i,1)      = (0.0           - biparko(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
           do k=2,kmt(i,j)-1
              bj_it(i,k)   = (biparko(i,k) - biparko(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
           enddo
           bj_it(i,kmt(i,j)) = (biparko(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
# endif

#endif  /* bio_diel_dt */



#ifndef bio_diel_dt

c calculate coeff for converting daily-mean to max I
c
        av2max = (pic/2)*(24.0/dayl(j))

        b_opt(1)  = 0.0
        b_opto(1)  = 0.0

        do i=2,imtm1

        if (kmt(i,j).gt.0) then

c bim0 is the PAR fraction of the no-ice noon max insolation I_m_0
c
           bim0 = a_par * av2max * Snoice(i,j)

c array of daily-mean PAR no-ice insolation
c
           bi_par(i,1) = a_par * Snoice(i,j) 
           bi_paro(i,1) = a_par * Snoice(i,j) 

           do k=1,kmt(i,j)

              bk_t_cmo = bk_w_cm +
     $                  bk_chl_cm_g * Chl_clim(i,j)

# ifndef bio_varChlN
              bk_t_cm = bk_w_cm + 
     $                 bk_c_cm_mol * ( t(i,k,jc,nm,6) + t(i,k,jc,nm,8) )
# endif

#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
              bk_t_cm = bk_w_cm +
     $                bk_chl_cm_g * t(i,k,jc,nm,9)
# endif
# ifdef bio_lightatt_chl2
              bk_t_cm = ( 0.027 +
     $                0.0518 * (t(i,k,jc,nm,9)*1000.0)**(0.428) )
     $                /100.0
# endif
#endif

              if (eots) then
                 bkt_cdav(i,j,k) = bkt_cdav(i,j,k) + bk_t_cm
                 bkt_cdavo(i,j,k) = bkt_cdavo(i,j,k) + bk_t_cmo
              endif

#ifdef kzday
              if ((i.eq.96).and.(j.eq.48).and.(k.eq.1)) then
                 write(*,*)'tracer bkt: i96j48k1 = '
     $                  ,itt,eots,bk_t_cm,bkt_cdav(96,48,1)
              endif
#endif


#ifdef kzkt
              if (k.eq.1) then
                 if ((j.eq.28).and.(i.eq.25)) then
c SO point :  i,j = 25,28
                    write(6,*)'SO: k_t = ',itt,i,j,bk_t_cm
                 elseif ((j.eq.45).and.(i.eq.108)) then
c EP point :  i,j = 108,45
                    write(6,*)'EP: k_t = ',itt,i,j,bk_t_cm
                 elseif ((j.eq.75).and.(i.eq.182)) then
c NA point :  i,j = 182,75
                    write(6,*)'NA: k_t = ',itt,i,j,bk_t_cm
                 endif
                 call flush(6)
              endif
#endif

              b_opt(k+1) =  b_opt(k) + bk_t_cm*dzt(k)

              bi_par(i,k+1) = bi_par(i,1) * exp(-b_opt(k+1))
     $                                                   * fm(i,k+1,jc)
              b_opto(k+1) =  b_opto(k) + bk_t_cmo*dzt(k)

              bi_paro(i,k+1) = bi_paro(i,1) * exp(-b_opto(k+1))
     $                                                   * fm(i,k+1,jc)

              bi_av(i,k)    = (bi_par(i,k) - bi_par(i,k+1))
     $                                               / (bk_t_cm*dzt(k))

#ifdef bio_varChlN
c
# ifndef bio_Tfunc
              bthbalz(i,k)  = bth_m_N * mskocn(i,j) /
     $                ( 1.0 + bth_b*bi_av(i,k) )
# endif

# ifdef bio_Tfunc
              bthbalz(i,k)  = bth_m_N * mskocn(i,j) /
     $                ( 1.0 + bth_b * bi_av(i,k) /
     $                            ( Tfunc(i,k) )   )
# endif

# ifdef bio_varChlNnutr
              bthbalz(i,k) = bthbalz(i,k) * termNth(i,k)
# endif

              if (t(i,k,jc,nm,6).gt.c0) then
                 bthchlnz(i,k) = max(t(i,k,jc,nm,9),0.0)
     $                                                 / t(i,k,jc,nm,6)
                 bthchlnz(i,k) = min( bthchlnz(i,k), bth_m_N )
     $                * mskocn(i,j)
              else
                 bthchlnz(i,k) = 0.0
              endif


              balphathz(i,k) = balchl_N * bthchlnz(i,k)
     $                * mskocn(i,j)

              bj_chlrelax(i,k) = br_tau * max(t(i,k,jc,nm,6),0.0)
     $                 * ( bthbalz(i,k) - bthchlnz(i,k) )

#endif


c A = v_m*D*PH/k_t
c bas is Ab_star = A / (v_m PH delz *delt_day) = D/(24 bk_t delz)
c it is normalized to biomass
c
              bas  = dayl(j)/(24.0*bk_t_cm*dzt(k))
     $                * mskocn(i,j)


c reciprocal Ik = 1/Ik = alpha/(v_m*f(Temp))
c

#ifndef bio_varChlN
# ifndef bio_Tfunc
              br_ik = balpha/  bv_m                ! now in 1/(W/m^2)
c                                                  ! to match Qsol in W/m^2
# endif
# ifdef bio_Tfunc
              br_ik = balpha/( bv_m * Tfunc(i,k) ) ! now in 1/(W/m^2) 
c                                                  ! to match Qsol in W/m^2
# endif
#endif

#ifdef bio_varChlN
# ifndef bio_Tfunc
              br_ik = balphathz(i,k)/ bv_m         ! now in 1/(W/m^2)
c                                                  ! to match Qsol in W/m^2
# endif
# ifdef bio_Tfunc
              br_ik = balphathz(i,k) / 
     $                       ( bv_m * Tfunc(i,k) ) ! now in 1/(W/m^2) 
c                                                  ! to match Qsol in W/m^2
# endif
#endif

c bims is Im_star = I_m_0 / Ik
c
              bimst = bim0 * br_ik * exp(-b_opt(k))
              bimsb = bimst * exp(-bk_t_cm*dzt(k))

c Im_star has to be between 0.0 and 20.0
c
              bimst = max(bimst,  0.0)
              bimst = min(bimst, 20.0)
              bimsb = max(bimsb,  0.0)
              bimsb = min(bimsb, 20.0)

c calculate the Platt integral
c
              sbimst = platt_polyproxy(bimst)
              sbimsb = platt_polyproxy(bimsb)

              termL(i,k) = bas * (sbimst - sbimsb)

c make sure termL(i,k) is between 0.0 and 1.0
c
              termL(i,k) = max(termL(i,k), 0.0)
              termL(i,k) = min(termL(i,k), 1.0)

#ifdef bio_diag_photolight
c
              a_bk_t(i,k)   = bk_t_cm * c100 * mskocn(i,j) ! [1/m] 
              a_bas(i,k)    = bas            * mskocn(i,j) ! nondim
              a_bimst(i,k)  = bimst          * mskocn(i,j) ! nondim
              a_bimsb(i,k)  = bimsb          * mskocn(i,j) ! nondim
              a_sbimst(i,k) = sbimst         * mskocn(i,j) ! nondim
              a_sbimsb(i,k) = sbimsb         * mskocn(i,j) ! nondim
#endif

           enddo  /* k = 1, kmt(i,j) */
           
#ifdef bio_diag_photolight
           a_dayl(i,j)   = dayl(j) ! [h]
#endif

           termL(i,kmt(i,j)) = bas * sbimst
           termL(i,kmt(i,j)) = max(termL(i,kmt(i,j)), 0.0)
           termL(i,kmt(i,j)) = min(termL(i,kmt(i,j)), 1.0)

c12345678901234567890123456789012345678901234567890123456789012345678901
c deal with temperature s/s terms
c
# ifdef bio_cmoc_chl_solar_heating
           bj_it(i,1)      = (0.0           - bi_par(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
           do k=2,kmt(i,j)-1
              bj_it(i,k)   = (bi_par(i,k) - bi_par(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
           enddo
           bj_it(i,kmt(i,j)) = (bi_par(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
# else
           bj_it(i,1)      = (0.0           - bi_paro(i,2))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(1)
           do k=2,kmt(i,j)-1
              bj_it(i,k)   = (bi_paro(i,k) - bi_paro(i,k+1))
     $                                           * frice(i,j)
     $                                           * hflux_factor / dzt(k)
           enddo
           bj_it(i,kmt(i,j)) = (bi_paro(i,kmt(i,j))  - 0.0)
     $                                    * frice(i,j)
     $                                    * hflux_factor / dzt(kmt(i,j))
# endif

#endif  /* NOT bio_diel_dt */


           do k=kmt(i,j)+1,km
#ifdef bio_varChlN
              bthbalz(i,k)   = 0.0
              bthchlnz(i,k)  = 0.0
              balphathz(i,k) = 0.0
              bj_chlrelax(i,k) = 0.0
#endif
              termL(i,k)  = 0.0
              bj_it(i,k)  = 0.0
              bi_par(i,k) = 0.0
              bi_paro(i,k) = 0.0
# ifdef bio_diel_dt
              bipark(i,k) = 0.0
              biparko(i,k) = 0.0
# endif
              bi_av(i,k)  = 0.0
           enddo

           bi_par(i,km+1) = 0.0
           bi_paro(i,km+1) = 0.0
# ifdef bio_diel_dt
           bipark(i,km+1) = 0.0
           biparko(i,km+1) = 0.0
# endif


        else

           do k=1,km
#ifdef bio_varChlN
              bthbalz(i,k)   = 0.0
              bthchlnz(i,k)  = 0.0
              balphathz(i,k) = 0.0
              bj_chlrelax(i,k) = 0.0
#endif
              termL(i,k)  = 0.0
              bj_it(i,k)  = 0.0
              bi_par(i,k) = 0.0
              bi_paro(i,k) = 0.0
# ifdef bio_diel_dt
              bipark(i,k) = 0.0
              biparko(i,k) = 0.0
# endif
              bi_av(i,k)  = 0.0

#ifdef bio_diag_photolight
c
              a_bk_t(i,k)   = 0.0
              a_bas(i,k)    = 0.0
              a_bimst(i,k)  = 0.0
              a_bimsb(i,k)  = 0.0
              a_sbimst(i,k) = 0.0
              a_sbimsb(i,k) = 0.0
#endif
           enddo

        endif  /* if ocean point */


        enddo  /* i loop */


#ifdef bio_diag_photolight
        a_dayl(  1,j) = a_dayl(imtm1,j)
        a_dayl(imt,j) = a_dayl(    2,j)
#endif


 2001   continue

   
#ifndef bio_PON_sink_vel
c construct a DON-fraction array for Detritus:
c we only take PON from the euphotic zone (first level) for
c calculations of sinking particle flux and CaCO3 fluxes
c
        donfr(1) = bsigma

        do k=2,km
           donfr(k) = 1.0
        enddo
#endif

c calculate NPZD sources and sinks first
c

        do k=1,km

           twodt(k) = c2dtts*dtxcel(k)

           do i=2,imtm1

c impose min concentrations for P and Z
c
              tPHadj = max( (t(i,k,jc,nm,6) - tPHmin) , 0.0)
              tZOadj = max( (t(i,k,jc,nm,7) - tZOmin) , 0.0)
              

              bgrowth(i,k) = bv_m_sec *
#ifdef bio_Tfunc
     $                     Tfunc(i,k) *
#endif
     $           min( 
     $             termN(i,k)
     $,            termL(i,k)
#ifdef bio_Fe_mask
     $,            blfe(i,j,k) )
#else
     $,            bl_fe )
#endif

              bgrowth(i,k) = max( bgrowth(i,k), 0.0 )


#ifdef bio_varChlN
              if (termL(i,k).gt.0.0) then
                 rhochlz(i,k) =    bth_m_N * mskocn(i,j) *
     $                            bgrowth(i,k) * 86400.0 /
     $                 ( balphathz(i,k) * bi_av(i,k) )
              else
                 rhochlz(i,k) =    0.0
              endif
#endif


              bgraze(i,k)  = br_m_sec *
#ifdef bio_Tfunc_zoo
     $                     Tfunc(i,k) *
#endif
     $        t(i,k,jc,nm,6)*t(i,k,jc,nm,6)/
     $        (bk_p2+t(i,k,jc,nm,6)*t(i,k,jc,nm,6))


c---------- P and Z Losses to D and N ---------------

c Jpd = bm_pd*P
              bj_pd(i,k) = bm_pd_sec * 
#ifdef bio_Tfunc_all
     $                     Tfunc(i,k) *
#endif
     $                     tPHadj

#ifdef bio_Paggr
c Jagg = b_agg*P^2
              bj_agg(i,k) = b_agg_mol_s *
     $                     tPHadj*tPHadj
              bj_agg(i,k) = min(bj_agg(i,k) , (0.7*tPHadj))
#endif

c Jpn = bm_pn*P
              bj_pn(i,k) = bm_pn_sec * 
#ifdef bio_Tfunc_all
     $                     Tfunc(i,k) *
#endif
     $                     tPHadj

c Jzn = bm_zn*Z
              bj_zn(i,k) = bm_zn_sec * 
#ifdef bio_Tfunc_zoo
     $                     Tfunc(i,k) *
#endif
     $                     tZOadj

c Jzd = bm_zd*Z
              bj_zd(i,k) = bm_zd_sec * 
#ifdef bio_Tfunc_all
     $                     Tfunc(i,k) *
#endif
     $                     tZOadj

#ifdef bio_zoo_mort2
c Jzd2 = bm_zd2*Z^2
              bj_zd2(i,k) = bm_zd2_mol_s *
# ifdef bio_Tfunc_all
     $                     Tfunc(i,k) *
# endif
     $                     tZOadj * tZOadj
#endif


c-------- D remineralization Jdn = br_e*D -----------
c
              bj_dn(i,k) = br_e_sec  * 
#if defined bio_Tfunc && !defined bio_Tfunc_re
     $                    Tfunc(i,k) *
#endif
#ifdef bio_Tfunc_re
     $                  Tfuncre(i,k) *
#endif

     $                    max( t(i,k,jc,nm,8), 0.0 )

c adjust Jdn not to exceed local available DE and be positive
c
              bj_dn(i,k) =
     $              min( (t(i,k,jc,nm,8)/twodt(k))
     $                                   + bj_pd(i,k) + bj_zd(i,k)
#ifdef bio_zoo_mort2
     $                                   + bj_zd2(i,k)
#endif
#ifdef bio_Paggr
     $                                   + bj_agg(i,k)
#endif
     $                                                , bj_dn(i,k) )
              bj_dn(i,k) = max( bj_dn(i,k), 0.0 )

           enddo
        enddo

#ifdef bio_N2fix
        do i=2,imtm1
           bn2fix(i,1) = bn2fixc*termL(i,1)*frice(i,j)*
     $            max(0.0, (min(t(i,1,jc,nm,1),30.0)-20.0))
     $                    * mskocn(i,j)

           do k=2,kmt(i,j)-1
              bn2fix(i,k) = 0.0
           enddo

           bn2fix(i,kmt(i,j)) = (-bn2fix(i,1)) * 
     $                                   (dzt(1) / dzt(kmt(i,j)))

           bn2fixs(i,j) = bn2fix(i,1) * (dzt(1)/100.0)
        enddo

        bn2fixs(  1,j) = bn2fixs(imtm1,j)
        bn2fixs(imt,j) = bn2fixs(    2,j)
#endif


#ifdef bio_N2fixpr
        do i=2,imtm1
# ifdef model192x96v5

c using analythical integral function
c
c c = a+k_t coefficient from Ken's notes, with a = 0.1 = 10/50
c
#ifdef bio_diel_dt
           bnbb = max(bkt_pdav(i,j,1),bk_w_cm)*100.0
#else
           bnbb = (bk_w_cm + bk_chl_cm_g * t(i,1,jc,nm,9))*100.0
#endif

#ifdef kzday
           write(*,*)'bnbb =',i,j,bkt_pdav(i,j,1),bnbb
#endif


           bnd0 = 50.0
c           bnd0 = 20.0
c           bnd0 = 0.0

           bncc = 0.1 + bnbb
           bnrc2 = 1.0 / (bncc*bncc)

c12345678901234567890123456789012345678901234567890123456789012345678901

           bn2fix(i,1) = bn2fixc * (c100/dzt(1)) * (bi_par(i,1)/350.0) *
     $          ( ( exp(1.0) * 0.1 * bnrc2 *
     $            (1.0 - (bncc*50.0+1.0)*exp(-bncc*50.0)) ) +
     $            ( (bnd0/500.0) * (1.0 - exp(-bnbb*50.0))/bnbb ) )
     $            * frice(i,j) *
#ifdef bio_diel_dt
     $            max(0.0, (min(bts_pdav(i,j),30.0)-20.0))
     $              * ( 1 - (bns_pdav(i,j)/((bk_n_mol+bns_pdav(i,j)))) )
#else
     $            max(0.0, (min(t(i,1,jc,nm,1),30.0)-20.0))
     $                    * ( 1 - termN(i,1) )
#endif
     $                    * mskocn(i,j)


           bn2fixs(i,j) = bn2fix(i,1) * dzt(1)

           sumbj_dn = 0.0
           do k=2,kmt(i,j)
              sumbj_dn = sumbj_dn + bj_dn(i,k)*dzt(k)
           enddo
           if (sumbj_dn.eq.0.0) sumbj_dn = 1.e-20

           do k=2,kmt(i,j)
              bn2fix(i,k) = ( (-bn2fixs(i,j)) * bj_dn(i,k)
     $                        / (sumbj_dn+1.e-20*msklnd(i,j)) )
     $                    * mskocn(i,j)
           enddo
# endif

# ifdef model256x192l40v1
 
c this section calculates integrated N2 fixation for a 50 m layer (eq 19 of Zahariev et al)
c and temporarily stores it in layer 1; the dzt(1) term that converts to concentration has
c been removed and is implemented where the new N is distributed among the layers
c L33 version is below this version
c 2009/03/10 JRC

#ifdef bio_diel_dt
           bnbb = max(bkt_pdav(i,j,1),bk_w_cm)*100.0
#else
           bnbb = (bk_w_cm + bk_chl_cm_g * t(i,1,jc,nm,9))*100.0
#endif

           bnd0 = 50.0
           bncc = 0.1 + bnbb
           bnrc2 = 1.0 / (bncc*bncc)

c12345678901234567890123456789012345678901234567890123456789012345678901
c there are parameters hardwired into the code here that really should not be
c but I don't want to do a wholesale rewrite of Kos' code yet

           bn2fix(i,1) = bn2fixc * (bi_par(i,1)/350.0) *
     $          ( ( exp(1.0) * 0.1 * bnrc2 *
     $            (1.0 - (bncc*50.0+1.0)*exp(-bncc*50.0)) ) +
     $            ( (bnd0/500.0) * (1.0 - exp(-bnbb*50.0))/bnbb ) )
     $            * frice(i,j) *
#ifdef bio_diel_dt
     $            max(0.0, (min(bts_pdav(i,j),30.0)-20.0))
     $              * ( 1 - (bns_pdav(i,j)/((bk_n_mol+bns_pdav(i,j)))) )
#else
     $            max(0.0, (min(t(i,1,jc,nm,1),30.0)-20.0))
     $                    * ( 1 - termN(i,1) )
#endif
     $                    * mskocn(i,j)

c now we redistribute the N source among the first five layers according to the profile shown in Figure 2b of Zahariev et al
c 0.02 = 1/50 converts to concentration; scaling by layer thickness is necessary to maintain overall mass conservation
c as layers are not identically 10 m thick
c 2009/03/10 JRC

           bn2fix(i,5) = bn2fix(i,1)*bn2coef(5)*0.02*1000./dzt(5)
           bn2fix(i,4) = bn2fix(i,1)*bn2coef(4)*0.02*1000./dzt(4)
           bn2fix(i,3) = bn2fix(i,1)*bn2coef(3)*0.02*1000./dzt(3)
           bn2fix(i,2) = bn2fix(i,1)*bn2coef(2)*0.02*1000./dzt(2)
           bn2fix(i,1) = bn2fix(i,1)*bn2coef(1)*0.02*1000./dzt(1)


c May 22/09 WGL   The following line was modified for Jim
c store this for the denitrification calculation
           bn2fixs(i,j) = bn2fix(i,1)*dzt(1)+bn2fix(i,2)*dzt(2)+
     $        bn2fix(i,3)*dzt(3)+bn2fix(i,4)*dzt(4)+bn2fix(i,5)*dzt(5)

           sumbj_dn = 0.0
           do k=6,kmt(i,j)
              sumbj_dn = sumbj_dn + bj_dn(i,k)*dzt(k)
           enddo
           if (sumbj_dn.eq.0.0) sumbj_dn = 1.e-20

           do k=6,kmt(i,j)
              bn2fix(i,k) = ( (-bn2fixs(i,j))* bj_dn(i,k)
     $                        / (sumbj_dn+1.e-20*msklnd(i,j)) )
     $                    * mskocn(i,j)
           enddo
# endif

# ifdef model192x96l33v1
 
#ifdef bio_diel_dt
           bnbb = max(bkt_pdav(i,j,1),bk_w_cm)*100.0
#else
           bnbb = (bk_w_cm + bk_chl_cm_g * t(i,1,jc,nm,9))*100.0
#endif

           bnd0 = 50.0
           bncc = 0.1 + bnbb
           bnrc2 = 1.0 / (bncc*bncc)

c12345678901234567890123456789012345678901234567890123456789012345678901

           bn2fix(i,1) = bn2fixc * (bi_par(i,1)/350.0) *
     $          ( ( exp(1.0) * 0.1 * bnrc2 *
     $            (1.0 - (bncc*50.0+1.0)*exp(-bncc*50.0)) ) +
     $            ( (bnd0/500.0) * (1.0 - exp(-bnbb*50.0))/bnbb ) )
     $            * frice(i,j) *
#ifdef bio_diel_dt
     $            max(0.0, (min(bts_pdav(i,j),30.0)-20.0))
     $              * ( 1 - (bns_pdav(i,j)/((bk_n_mol+bns_pdav(i,j)))) )
#else
     $            max(0.0, (min(t(i,1,jc,nm,1),30.0)-20.0))
     $                    * ( 1 - termN(i,1) )
#endif
     $                    * mskocn(i,j)

c now we redistribute the N source among the first three layers according to the profile shown in Figure 2b of Zahariev et al
c 0.02 = 1/50 converts to concentration; scaling by layer thickness is kludged to retain total integrated value since first
c 3 layers in this grid sum to only 45 m
c 2009/03/10 JRC


           bn2fix(i,3) = bn2fix(i,1)*bn2coef(3)*0.02*1666./dzt(3)
           bn2fix(i,2) = bn2fix(i,1)*bn2coef(2)*0.02*1666./dzt(2)
           bn2fix(i,1) = bn2fix(i,1)*bn2coef(1)*0.02*1667./dzt(1)

c May 22/09 WGL   The following line was modified for Jim  
c store this for the denitrification calculation
           bn2fixs(i,j) = bn2fix(i,1)*dzt(1)+bn2fix(i,2)*dzt(2)+
     $          bn2fix(i,3)*dzt(3)

           sumbj_dn = 0.0
           do k=4,kmt(i,j)
              sumbj_dn = sumbj_dn + bj_dn(i,k)*dzt(k)
           enddo
           if (sumbj_dn.eq.0.0) sumbj_dn = 1.e-20

           do k=4,kmt(i,j)
              bn2fix(i,k) = ( (-bn2fixs(i,j))* bj_dn(i,k)
     $                        / (sumbj_dn+1.e-20*msklnd(i,j)) )
     $                    * mskocn(i,j)
           enddo
# endif

        enddo

        bn2fixs(  1,j) = bn2fixs(imtm1,j)
        bn2fixs(imt,j) = bn2fixs(    2,j)

#endif  /* bio_N2fixpr */




        do k=1,km
           do i=2,imtm1
              

c------------- Growth and Grazing of P --------------

c Jnp = growth*P but do not grow negative P
c
              bj_np(i,k) = frice(i,j) * bgrowth(i,k) * 
     $                                      max( t(i,k,jc,nm,6), 0.0 )

c adjust bj_np to not exceed local available adjusted NI and be positive
c
              bj_np(i,k) = 
     $        min( (t(i,k,jc,nm,5)/twodt(k)) 
     $                        + bj_zn(i,k) + bj_dn(i,k) + bj_pn(i,k)
#ifdef bio_N2fix
     $                                     + bn2fix(i,k)
#endif
#ifdef bio_N2fixpr
     $                                     + bn2fix(i,k)
#endif
     $                                                  , bj_np(i,k) )
              bj_np(i,k) = max( bj_np(i,k), 0.0 )


c J_n = -Jnp + Jzn + Jdn + Jpn = J_N_star for use in ALK equation
c
              bj_n(i,k) =  (-bj_np(i,k)) + bj_zn(i,k) + bj_dn(i,k)
     $                                   + bj_pn(i,k)
              


c Jpz = grazing*Z but do not graze by negative Z
c
              bj_pz(i,k) = bgraze(i,k) * 
     $                                      max( t(i,k,jc,nm,7), 0.0 )

c adjust bj_pz to not exceed local available adjusted P and be positive
c
              bj_pz(i,k) = 
     $        min( ( (t(i,k,jc,nm,6)-tPHmin)/twodt(k) 
     $                    + bj_np(i,k) - bj_pd(i,k) - bj_pn(i,k) 
#ifdef bio_Paggr
     $                    - bj_agg(i,k)
#endif
     $                            )
     $                                                , bj_pz(i,k) )

              bj_pz(i,k) = max( bj_pz(i,k), 0.0 )


c Jprod = (1-g_a)*Jpz + Jpd + Jagg + Jzd + Jzd2
c
c  April 28/08 JC/WGL:
c
c  OFPF is equivalent to (1.0-bg_a)*bj_pz(i,k)
c  but currently is not saved to GZ output as it can be calculated
c  off-line from OFPZ.

              bj_prod(i,k) = 
     $             (1.0-bg_a)*bj_pz(i,k) + bj_pd(i,k) + bj_zd(i,k)
#ifdef bio_zoo_mort2
     $                    + bj_zd2(i,k)
#endif
#ifdef bio_Paggr
     $                    + bj_agg(i,k)
#endif

           enddo
        enddo



c
c-------------------------- J_PON and J_Ca ----------------------------
c

#ifdef bio_PON_sink_vel
c
        do i=2,imtm1

           ponfz(i,1) = bw_s_cm * max(t(i,1,jc,nm,8),0.0)

           ponfz(i,1) = 
     $        min(  ( (t(i,1,jc,nm,8)/twodt(1))
     $                        + bj_prod(i,1) - bj_dn(i,1) ) * dzt(1)
     $                                                  , ponfz(i,1)  )
           ponfz(i,1) = max (ponfz(i,1), 0.0 )


           do k=2,km
              ponfz(i,k) =  bw_s_cm * max(t(i,k,jc,nm,8),0.0)

              ponfz(i,k) = 
     $        min(  ( (t(i,k,jc,nm,8)/twodt(k))
     $                        + bj_prod(i,k) - bj_dn(i,k) ) * dzt(k)
     $                                                  , ponfz(i,k)  )
              ponfz(i,k) = max (ponfz(i,k), 0.0 )
           enddo

        enddo


        do i=2,imtm1

c sinking flux of PON available from euphotic zone
c
           ponfc(i) =  ponfz(i,lev_eu)

# ifdef bio_CaCO3_rainr_temp
           rainr_fctr(i) =         exp(0.6*(t(i,lev_eu,jc,nm,1)-10.0))
     $                   / ( 1.0 + exp(0.6*(t(i,lev_eu,jc,nm,1)-10.0)) )
     $                   * mskocn(i,j)
# endif

           do k=1,lev_eu-1
              cafz(i,k)  = 0.0
           enddo


c CaCO3 flux from euphotic zone
c
           cafz(i,lev_eu) = br_ca
# ifdef bio_CaCO3_rainr_temp
     $                      * rainr_fctr(i) 
# endif
     $                      * br_cn * ponfc(i)


           do k=lev_eu+1,kmt(i,j)
              cafz(i,k)  = cafz(i,lev_eu) 
     $                      * exp(-(zw(k)-zw(lev_eu))/bd_ca_cm)
           enddo

           do k=kmt(i,j)+1, km
              cafz(i,k)  = 0.0
           enddo

# ifdef bio_CaCO3_off
           do k=1,km
              cafz(i,k)   = 0.0
           enddo
# endif

        enddo


# ifdef bio_diag_exportfluxes
        do i=2,imtm1
           do k=1,km
              bcafz(i,k)  = cafz(i,k)
              bponfz(i,k) = ponfz(i,k)
           enddo
        enddo
#  ifdef cyclic
        do k=1,km
           bcafz(  1,k) = bcafz(imtm1,k)
           bcafz(imt,k) = bcafz(    2,k)
c
           bponfz(  1,k) = bponfz(imtm1,k)
           bponfz(imt,k) = bponfz(    2,k)
        enddo
#  endif
# endif

c now do the source/sink terms for PON and CaCO3
c
        do i=2,imtm1
c
c make sure to add the burial fluxes to the surface
c
           bj_pon(i,1) =  
     $                ( -ponfz(i,1) + ponfz(i,kmt(i,j)) ) / dzt(1)
     $                   * mskocn(i,j)

           bj_ca(i,1) = ( -cafz(i,1) + cafz(i,kmt(i,j)) ) / dzt(1)
     $                   * mskocn(i,j)
           
           do k=2,kmt(i,j)
              bj_pon(i,k) = 
     $                   ( ponfz(i,k-1) - ponfz(i,k) ) / dzt(k)
              bj_ca(i,k) = ( cafz(i,k-1) - cafz(i,k) ) / dzt(k)
           enddo

           do k=kmt(i,j)+1, km
              bj_pon(i,k) = 0.0
              bj_ca(i,k)   = 0.0
           enddo

# ifdef bio_CaCO3_off
           do k=1,km
              bj_ca(i,k)   = 0.0
           enddo
# endif
          
        enddo

#endif  /* bio_PON_sink_vel */


#ifndef bio_PON_sink_vel

c sinking flux of PON available from euphotic zone
c
        do i=2,imtm1
           ponfc(i)     = ( 1.0-donfr(1) ) * dzt(1) * bj_prod(i,1)
        enddo

        do i=2,imtm1
           do k=1,kmt(i,j)
              ponfz(i,k) = ponfc(i)*(zw(k)/dzt(1))**(-pona)
              cafz(i,k)  = br_ca*br_cn*ponfc(i)
     $                      * exp(-(zw(k)-dzt(1))/bd_ca_cm)

           enddo
           do k=kmt(i,j)+1,km
              ponfz(i,k) = ponfz(i,kmt(i,j))
              cafz(i,k)  = cafz(i,kmt(i,j))
           enddo
        enddo

c compute CaCO3 source within euphotic zone as a fixed fraction
c of PON produced in the euphotic zone
c make sure to add the burial CaCO3 flux to the surface to preserve ALK
c also calculate surface J_npon
c
        do i=2,imtm1
           bj_ca(i,1)   = (-cafz(i,1) + cafz(i,kmt(i,j)))/dzt(1)

# ifdef bio_PON_OCMIP_vbot
           bj_npon(i,1) = 0.0
# endif

# ifdef bio_PON_OCMIP_vtop
c
c add bottom PON left back to mixed layer and remineralize it
c
           bj_npon(i,1) = ponfz(i,kmt(i,j)) / dzt(1)
# endif

        enddo


c compute -dF/dz contribution of PON as a Nitrogen source 
c below euphotic zone
c also compute -dFca/dz CaCO3 dissolution as a DIC source 
c below euphotic zone
c
        do k=2,km
           do i=2,imtm1
              bj_npon(i,k) = -(ponfz(i,k)-ponfz(i,k-1))/dzt(k)
              bj_ca(i,k)   = -(cafz(i,k) -cafz(i,k-1) )/dzt(k)
           enddo
        enddo


c J_n = -Jnp + Jzn + Jdn + Jpn + Jnpon
c
        do i=2,imtm1
           do k=1,kmt(i,j)
              bj_n(i,k) =  (-bj_np(i,k)) + bj_zn(i,k) + bj_dn(i,k) 
     $                                   + bj_pn(i,k) + bj_npon(i,k)
           enddo

# ifdef bio_PON_OCMIP_vbot
c add bottom PON flux as a source of N there (instantaneous remin.)
c
           bj_n(i,kmt(i,j)) = bj_n(i,kmt(i,j)) +
     $                                 ponfz(i,kmt(i,j)) / dzt(kmt(i,j))

# endif
           do k=kmt(i,j)+1,km
              bj_n(i,k)     = 0.0
           enddo
        enddo

#endif  /* NOT bio_PON_sink_vel */



        do k=1,km
           do i=2,imtm1

c Temperature s/s term due to light penetration
c
              sourctC(i,k,1) = bj_it(i,k)
              sourct (i,k,1) = sourct (i,k,1) + sourctC(i,k,1)
c# ifdef solar_penetr_noice2
     $                        *solicemskt(i,j)
c# endif


c Nitrogen net source/sink term
c
              sourctC(i,k,5) = bj_n(i,k)
#ifdef bio_N2fix
     $                                   + bn2fix(i,k)
#endif
#ifdef bio_N2fixpr
     $                                   + bn2fix(i,k)
#endif
              sourct (i,k,5) = sourct (i,k,5) + sourctC(i,k,5)


c Phytoplankton net source/sink term
c
              sourctC(i,k,6) = 
     $              bj_np(i,k) - bj_pz(i,k) - bj_pd(i,k) - bj_pn(i,k)
#ifdef bio_Paggr
     $                    - bj_agg(i,k)
#endif
              sourct (i,k,6) = sourct (i,k,6) + sourctC(i,k,6)


c Zooplankton net source/sink term
c
              sourctC(i,k,7) = 
     $              bg_a*bj_pz(i,k) - bj_zn(i,k) - bj_zd(i,k)
#ifdef bio_zoo_mort2
     $                              - bj_zd2(i,k)
#endif
              sourct (i,k,7) = sourct (i,k,7) + sourctC(i,k,7)


c Detritus net source/sink term
c
              sourctC(i,k,8) = 
#ifdef bio_PON_sink_vel
     $                       bj_prod(i,k) - bj_dn(i,k) + bj_pon(i,k)
#endif
#ifndef bio_PON_sink_vel
     $              donfr(k)*bj_prod(i,k) - bj_dn(i,k)
#endif
              sourct (i,k,8) = sourct (i,k,8) + sourctC(i,k,8)


c DIC net biological source/sink:
c
              sourctC(i,k,3) = 
# ifdef bioDIC_Nstar
     $             br_cn*bj_n(i,k)     + bj_ca(i,k)
# else
     $             br_cn*sourctC(i,k,5) + bj_ca(i,k)
# endif
              sourct (i,k,3) = sourct (i,k,3) + sourctC(i,k,3)


c ALK net biological source/sink:
c
              sourctC(i,k,4) =      -bj_n(i,k) + 2.0*bj_ca(i,k)
              sourct (i,k,4) = sourct (i,k,4) + sourctC(i,k,4)


#ifdef bio_varChlN
# ifdef bio_jchl_v1
              sourctC(i,k,9) =  bthbalz(i,k) * sourctC(i,k,6)
# endif
# ifdef bio_jchl_v2
              sourctC(i,k,9) =  bthchlnz(i,k) * sourctC(i,k,6)
     $            +    bj_chlrelax(i,k)
# endif
# ifdef bio_jchl_v4
              sourctC(i,k,9) =  br_tau * t(i,k,jc,nm,6)
     $                 * ( bthbalz(i,k) - bthchlnz(i,k) )
     $                    + bthbalz(i,k) * sourctC(i,k,6)
# endif
#endif

#ifdef bio_varChlNdiag
              sourctC(i,k,9) =  c0
#endif
              sourct (i,k,9) = sourct (i,k,9) + sourctC(i,k,9)
              
           enddo
        enddo


c
c----------------------------------------------------------------------------
c--------------------------  DIAGNOSTICS section ----------------------------
c

#ifdef   bio_diag_limgrowth
        do i=2,imtm1
           bnil(i,j) = 0.0
           blil(i,j) = 0.0
           bfel(i,j) = 0.0
           
           do k=1,lev_eu
              bnilz(i,k) = termN(i,k)
              blilz(i,k) = termL(i,k)
# ifdef bio_Fe_mask
              bfelz(i,k) = blfe(i,j,k)
# else
              bfelz(i,k) = bl_fe
# endif
              bnil(i,j) = bnil(i,j) + bnilz(i,k)*dzt(k)
              blil(i,j) = blil(i,j) + blilz(i,k)*dzt(k)
              bfel(i,j) = bfel(i,j) + bfelz(i,k)*dzt(k)
           enddo

              bnil(i,j) = bnil(i,j) / zw(lev_eu)
              blil(i,j) = blil(i,j) / zw(lev_eu)
              bfel(i,j) = bfel(i,j) / zw(lev_eu)
        enddo

        do k=1,lev_eu
           bnilz(  1,k) = bnilz(imtm1,k)
           bnilz(imt,k) = bnilz(    2,k)
           blilz(  1,k) = blilz(imtm1,k)
           blilz(imt,k) = blilz(    2,k)
           bfelz(  1,k) = bfelz(imtm1,k)
           bfelz(imt,k) = bfelz(    2,k)
        enddo

        bnil (  1,j) = bnil (imtm1,j)
        bnil (imt,j) = bnil (    2,j)
        blil (  1,j) = blil (imtm1,j)
        blil (imt,j) = blil (    2,j)
        bfel (  1,j) = bfel (imtm1,j)
        bfel (imt,j) = bfel (    2,j)
        
#endif /* bio_diag_limgrowth */

#ifdef bio_diag_photolight
        do k=1,km
           a_bk_t  (  1,k) = a_bk_t  (imtm1,k) 
           a_bk_t  (imt,k) = a_bk_t  (    2,k) 
c     
           a_bas  (  1,k)  = a_bas  (imtm1,k)
           a_bas  (imt,k)  = a_bas  (    2,k)
c     
           a_bimst(  1,k)  = a_bimst(imtm1,k)
           a_bimst(imt,k)  = a_bimst(    2,k)
c     
           a_bimsb(  1,k)  = a_bimsb(imtm1,k)
           a_bimsb(imt,k)  = a_bimsb(    2,k)
c     
           a_sbimst(  1,k) = a_sbimst(imtm1,k)
           a_sbimst(imt,k) = a_sbimst(    2,k)
c     
           a_sbimsb(  1,k) = a_sbimsb(imtm1,k)
           a_sbimsb(imt,k) = a_sbimsb(    2,k)
        enddo
#endif


#ifdef bio_varChlN

        do k=1,lev_eu
           bthbalz(  1,k)   = bthbalz(imtm1,k)
           bthbalz(imt,k)   = bthbalz(    2,k)
c
           bthchlnz(  1,k)  = bthchlnz(imtm1,k)
           bthchlnz(imt,k)  = bthchlnz(    2,k)
c
           rhochlz(  1,k)   = rhochlz(imtm1,k)
           rhochlz(imt,k)   = rhochlz(    2,k)
c
           balphathz(  1,k) = balphathz(imtm1,k)
           balphathz(imt,k) = balphathz(    2,k)
        enddo

c
#endif /* bio_varChlN */


        do i=2,imtm1
           
           bexpp(i,j) = ponfc(i)

           bspon(i,j) = ponfz(i,kmt(i,j)) * mskocn(i,j)

           bscac(i,j) = cafz(i,kmt(i,j))  * mskocn(i,j)

           bexpc(i,j) = cafz(i,lev_eu)

           btotp(i,j) = c0
           bgrzz(i,j) = c0
c
           bjnit(i,j) = c0
           bjphy(i,j) = c0
           bjzoo(i,j) = c0
           bjdet(i,j) = c0
           bjchl(i,j) = c0
           bjdic(i,j) = c0
           bjalk(i,j) = c0
           bjcac(i,j) = c0
c
           bjnp(i,j)  = c0
           bjpd(i,j)  = c0
           bjpn(i,j)  = c0
#ifdef bio_Paggr
           bjpagg(i,j)= c0
#endif
c
           bjzn(i,j)  = c0
           bjzd(i,j)  = c0
#ifdef bio_zoo_mort2
           bjzd2(i,j) = c0
#endif
c
           bjdn(i,j)  = c0
           bjpon(i,j) = c0
c
# ifdef bio_N2fixpr
           bjn2f(i,j) = c0
# endif
c
# ifdef bio_varChlN
           bjnch(i,j) = c0
           bjrlx(i,j) = c0
# endif

           do k=1,lev_eu
              btotp(i,j) = btotp(i,j) + bj_np(i,k) * dzt(k)
              bgrzz(i,j) = bgrzz(i,j) + bj_pz(i,k) * dzt(k)
c                                     
              bjnit(i,j) = bjnit(i,j) + sourctC(i,k,5) * dzt(k)
              bjphy(i,j) = bjphy(i,j) + sourctC(i,k,6) * dzt(k)
              bjzoo(i,j) = bjzoo(i,j) + sourctC(i,k,7) * dzt(k)
              bjdet(i,j) = bjdet(i,j) + sourctC(i,k,8) * dzt(k)
# ifdef bio_varChlN                   
              bjchl(i,j) = bjchl(i,j) + sourctC(i,k,9) * dzt(k)
# endif                               
              bjdic(i,j) = bjdic(i,j) + sourctC(i,k,3) * dzt(k)
              bjalk(i,j) = bjalk(i,j) + sourctC(i,k,4) * dzt(k)
              bjcac(i,j) = bjcac(i,j) + bj_ca(i,k) * dzt(k)
c                                     
              bjnp(i,j)  = bjnp(i,j)  + bj_np(i,k) * dzt(k)
              bjpd(i,j)  = bjpd(i,j)  + bj_pd(i,k) * dzt(k)
              bjpn(i,j)  = bjpn(i,j)  + bj_pn(i,k) * dzt(k)
# ifdef bio_Paggr                     
              bjpagg(i,j)= bjpagg(i,j)+ bj_agg(i,k) * dzt(k)
# endif                               
c                                     
              bjzn(i,j)  = bjzn(i,j)  + bj_zn(i,k) * dzt(k)
              bjzd(i,j)  = bjzd(i,j)  + bj_zd(i,k) * dzt(k)
# ifdef bio_zoo_mort2                 
              bjzd2(i,j) = bjzd2(i,j) + bj_zd2(i,k)* dzt(k)
# endif                               
c                                     
              bjdn(i,j)  = bjdn(i,j)  + bj_dn(i,k) * dzt(k)
              bjpon(i,j) = bjpon(i,j) + bj_pon(i,k)* dzt(k)
c                                     
# ifdef bio_N2fixpr                   
              bjn2f(i,j) = bjn2f(i,j) + bn2fix(i,k)* dzt(k)
# endif                               
c                                     
# ifdef bio_varChlN                   
#  ifdef bio_jchl_v1
              bjnch(i,j) = bjnch(i,j) +
     $                     (bthbalz(i,k)*sourctC(i,k,6)) * dzt(k)
              bjrlx(i,j) = bjrlx(i,j) +              c0 * dzt(k)
#  endif
#  ifdef bio_jchl_v2
              bjnch(i,j) = bjnch(i,j) + 
     $                     (bthchlnz(i,k)*sourctC(i,k,6)) * dzt(k)
              bjrlx(i,j) = bjrlx(i,j) + bj_chlrelax(i,k) * dzt(k)
#  endif

# endif                               

#ifdef bio_diag_efratio
              if (btotp(i,j).gt.0.0) then
                 bfrat(i,j) =  (-bjnit(i,j)*zw(lev_eu)) / btotp(i,j)
                 berat(i,j) =  bexpp(i,j) / btotp(i,j)
              else
                 bfrat(i,j) =  0.0
                 berat(i,j) =  0.0
              endif
#endif
           enddo

c           bjnit(i,j) = bjnit(i,j)  / zw(lev_eu)
c           bjphy(i,j) = bjphy(i,j)  / zw(lev_eu)
c           bjzoo(i,j) = bjzoo(i,j)  / zw(lev_eu)
c           bjdet(i,j) = bjdet(i,j)  / zw(lev_eu)
# ifdef bio_varChlN               
c           bjchl(i,j) = bjchl(i,j)  / zw(lev_eu)          
# endif
# ifdef bio_varChlNdiag
           bjchl(i,j) = c0
# endif
c           bjdic(i,j) = bjdic(i,j)  / zw(lev_eu)            
c           bjalk(i,j) = bjalk(i,j)  / zw(lev_eu)          
c           bjcac(i,j) = bjcac(i,j)  / zw(lev_eu)          
c     
c           bjnp(i,j)  = bjnp(i,j)   / zw(lev_eu)
c           bjpd(i,j)  = bjpd(i,j)   / zw(lev_eu)          
c           bjpn(i,j)  = bjpn(i,j)   / zw(lev_eu)          
# ifdef bio_Paggr
c           bjpagg(i,j)= bjpagg(i,j) / zw(lev_eu)
# endif
c      
c           bjzn(i,j)  = bjzn(i,j)   / zw(lev_eu)          
c           bjzd(i,j)  = bjzd(i,j)   / zw(lev_eu)          
# ifdef bio_zoo_mort2
c           bjzd2(i,j) = bjzd2(i,j)  / zw(lev_eu)
# endif
c     
c           bjdn(i,j)  = bjdn(i,j)   / zw(lev_eu)
c           bjpon(i,j) = bjpon(i,j)  / zw(lev_eu)          
c         
# ifdef bio_N2fixpr
c           bjn2f(i,j) = bjn2f(i,j)  / zw(lev_eu)
# endif                                          
c                                                
# ifdef bio_varChlN                              
c           bjnch(i,j) = bjnch(i,j)  / zw(lev_eu)
c           bjrlx(i,j) = bjrlx(i,j)  / zw(lev_eu)
# endif 
# ifdef bio_varChlNdiag
           bjnch(i,j) =  c0
           bjrlx(i,j) =  c0
# endif
           
        enddo

        btotp(  1,j) = btotp(imtm1,j)
        btotp(imt,j) = btotp(    2,j)
        bexpp(  1,j) = bexpp(imtm1,j)
        bexpp(imt,j) = bexpp(    2,j)
        bgrzz(  1,j) = bgrzz(imtm1,j)
        bgrzz(imt,j) = bgrzz(    2,j)
        bspon(  1,j) = bspon(imtm1,j)
        bspon(imt,j) = bspon(    2,j)
        bscac(  1,j) = bscac(imtm1,j)
        bscac(imt,j) = bscac(    2,j)
        bexpc(  1,j) = bexpc(imtm1,j)
        bexpc(imt,j) = bexpc(    2,j)
c                              
        bjnit(  1,j) = bjnit(imtm1,j)
        bjnit(imt,j) = bjnit(    2,j)
        bjphy(  1,j) = bjphy(imtm1,j)
        bjphy(imt,j) = bjphy(    2,j)
        bjzoo(  1,j) = bjzoo(imtm1,j)
        bjzoo(imt,j) = bjzoo(    2,j)
        bjdet(  1,j) = bjdet(imtm1,j)
        bjdet(imt,j) = bjdet(    2,j)
# ifdef bio_varChlN  
        bjchl(  1,j) = bjchl(imtm1,j)
        bjchl(imt,j) = bjchl(    2,j)
# endif                        
        bjdic(  1,j) = bjdic(imtm1,j)
        bjdic(imt,j) = bjdic(    2,j)
        bjalk(  1,j) = bjalk(imtm1,j)
        bjalk(imt,j) = bjalk(    2,j)
        bjcac(  1,j) = bjcac(imtm1,j)
        bjcac(imt,j) = bjcac(    2,j)
c                              
        bjnp(  1,j)  = bjnp(imtm1,j) 
        bjnp(imt,j)  = bjnp(    2,j) 
        bjpd(  1,j)  = bjpd(imtm1,j) 
        bjpd(imt,j)  = bjpd(    2,j) 
        bjpn(  1,j)  = bjpn(imtm1,j) 
        bjpn(imt,j)  = bjpn(    2,j) 
# ifdef bio_Paggr    
        bjpagg(  1,j)= bjpagg(imtm1,j)
        bjpagg(imt,j)= bjpagg(    2,j)
# endif
c
        bjzn(  1,j)  = bjzn(imtm1,j) 
        bjzn(imt,j)  = bjzn(    2,j) 
        bjzd(  1,j)  = bjzd(imtm1,j) 
        bjzd(imt,j)  = bjzd(    2,j) 
        bjzd2(  1,j) = bjzd2(imtm1,j) 
        bjzd2(imt,j) = bjzd2(    2,j) 
c
        bjdn(  1,j)  = bjdn(imtm1,j) 
        bjdn(imt,j)  = bjdn(    2,j) 
        bjpon(  1,j) = bjpon(imtm1,j) 
        bjpon(imt,j) = bjpon(    2,j) 
c
# ifdef bio_N2fixpr
        bjn2f(  1,j) = bjn2f(imtm1,j)
        bjn2f(imt,j) = bjn2f(    2,j)
# endif
c
# ifdef bio_varChlN
        bjnch(  1,j) = bjnch(imtm1,j) 
        bjnch(imt,j) = bjnch(    2,j) 
        bjrlx(  1,j) = bjrlx(imtm1,j) 
        bjrlx(imt,j) = bjrlx(    2,j) 

# endif
# ifdef bio_diag_efratio
        bfrat(  1,j) = bfrat(imtm1,j)
        bfrat(imt,j) = bfrat(    2,j)
        berat(  1,j) = berat(imtm1,j)
        berat(imt,j) = berat(    2,j)
# endif              

# ifdef cyclic
c 
c for Temp 
c 
        do k=1,km 
           sourct(  1,k,1) = sourct(imtm1,k,1) 
           sourct(imt,k,1) = sourct(    2,k,1) 
c     
           sourctC(  1,k,1) = sourctC(imtm1,k,1) 
           sourctC(imt,k,1) = sourctC(    2,k,1) 
        enddo 
c     
c for Carbon 
c     
        do m=3,nt 
           do k=1,km 
              sourct(  1,k,m) = sourct(imtm1,k,m) 
              sourct(imt,k,m) = sourct(    2,k,m) 
c     
              sourctC(  1,k,m) = sourctC(imtm1,k,m) 
              sourctC(imt,k,m) = sourctC(    2,k,m) 
           enddo 
        enddo 
# endif
c
#endif  /* biotic */
c


#ifdef bioticOCMIP2

c convert some paramaters to model units
c        
        bo2_0_mol  = bo2_0/1000.0           ! [mol O2 /m^3]

        btau_sec   = btau*86400.0           ! [s] 
        bkappa_sec = bkappa/(86400.0*365.0) ! [s^-1]

        bd_ca_cm   = bd_ca*100.0            ! [cm]
        

c construct a DOP-fraction array;
c we only take POP from the euphotic zone (first level) for
c calculations of sinking particle flux and CaCO3 fluxes
c
c ro2p(i,k) = br_o2p if [O2]> [O2]_0, and zero otherwise
c
c for more detailed treatment, need to invoke bz_c and assign nonzero dopfr 
c accordingly
c
        dopfr(1)  = bsigma
        po4tau(1) = 1.0/btau_sec

        do k=2,km
           dopfr(k)  = 0.0
           po4tau(k) = 0.0
        enddo

c calculate PO4, DOP, O2 sources and sinks first
c

        do k=1,km
           do i=2,imtm1

              bj_prod(i,k) = po4tau(k) * 
     $   max( 0.0, (t(i,k,jc,nm,5) - po4map(i,j,k)) )

              ro2p(i,k)    = br_o2p*
     $                max( 0.0, sign(1.0,(t(i,k,jc,nm,7) - bo2_0_mol)) )

c Jdp = bkappa*DOP
c
              bj_dp(i,k)  = bkappa_sec * t(i,k,jc,nm,6)

           enddo
        enddo


c sinking flux of POP available from euphotic zone
c
        do i=2,imtm1
           popfc(i)     = ( 1.0-dopfr(1) ) * dzt(1) * bj_prod(i,1)
           bj_ppop(i,1) = 0.0
        enddo

        do i=2,imtm1
           do k=1,kmt(i,j)
              popfz(i,k) = popfc(i)*(zw(k)/dzt(1))**(-ba_pop)
              cafz(i,k)  = br_ca*br_cp*popfc(i)
     $                      * exp(-(zw(k)-dzt(1))/bd_ca_cm)
           enddo
           do k=kmt(i,j)+1,km
              popfz(i,k) = popfz(i,kmt(i,j))
              cafz(i,k)  = cafz(i,kmt(i,j))
           enddo
        enddo

c compute CaCO3 source within euphotic zone as a fixed fraction
c of PON produced in the euphotic zone
c make sure to add the burial CaCO3 flux to the surface to preserve ALK
c
        do i=2,imtm1
           bj_ca(i,1)   = ( (-br_ca)*br_cp*popfc(i) + cafz(i,kmt(i,j)) )
     $                                                          / dzt(1)
        enddo


c compute -dF/dz contribution of POP as a PO4 source below euphotic zone
c
c also compute dFca/dz CaCO3 precipitation sink below euphotic zone
c
        do k=2,km
           do i=2,imtm1
              bj_ppop(i,k) = -(popfz(i,k)-popfz(i,k-1))/dzt(k)
              bj_ca(i,k)   = -(cafz(i,k) -cafz(i,k-1) )/dzt(k)
           enddo
        enddo


c Jpo4 = Jppop - Jprod + Jdp
c
        do i=2,imtm1
           do k=1,kmt(i,j)
              bj_po4(i,k)     = bj_ppop(i,k) - bj_prod(i,k) + bj_dp(i,k)
           enddo

c add bottom POP flux as a source of PO4 there (instantaneous remin.)
c
           bj_po4(i,kmt(i,j)) = bj_po4(i,kmt(i,j)) + 
     $                                 popfz(i,kmt(i,j)) / dzt(kmt(i,j))

           do k=kmt(i,j)+1,km
              bj_po4(i,k)     = 0.0
           enddo
        enddo


        do k=1,km
           do i=2,imtm1


              
c PO4 net source/sink term
c
              sourctC(i,k,5) = sourctC(i,k,5) + bj_po4(i,k)

c DOP net source/sink term
c
              sourctC(i,k,6) = sourctC(i,k,6) + dopfr(k)*bj_prod(i,k) - 
     $                                bj_dp(i,k)

c O2 net source/sink term
c
              sourctC(i,k,7) = sourctC(i,k,7) - ro2p(i,k)*bj_po4(i,k)

 

c DIC net biological source/sink:
c
              sourctC(i,k,3) = sourctC(i,k,3) + br_cp*bj_po4(i,k) + 
     $                                bj_ca(i,k)

c ALK net biological source/sink:
c
              sourctC(i,k,4) = sourctC(i,k,4) - br_np*bj_po4(i,k) + 
     $                              2*bj_ca(i,k)

           enddo
        enddo

# ifdef cyclic
        do m=3,nt
           do k=1,km
              sourctC(  1,k,m) = sourctC(imtm1,k,m)
              sourctC(imt,k,m) = sourctC(    2,k,m)
           enddo
        enddo
# endif
c

#endif  /* bioticOCMIP2 */
c

          do 1200 m=1,nt
#ifdef upwind3

           k=1
           do i=istart,iend
              tplus(i,k) = talf(k,1)*t(i,k+1,jc,nc,m) +
     &             tbet(k,1)*t(i,k  ,jc,nc,m)
              tmnus(i,k) = tal (i,k)*t(i,k+1,jc,nc,m) +
     &             tbet(k,2)*t(i,k  ,jc,nc,m)
     &             +tde (i,k)*t(i,k+2,jc,nc,m)
           enddo

           do 12 k=2,kmm1-1
             do 12 i=istart,iend
               tplus(i,k) = talf(k,1)*t(i,k+1,jc,nc,m) +
     &                      tbet(k,1)*t(i,k  ,jc,nc,m)
     &                     +tgam(k,1)*t(i,k-1,jc,nc,m)
               tmnus(i,k) = tal (i,k)*t(i,k+1,jc,nc,m) +
     &                      tbet(k,2)*t(i,k  ,jc,nc,m)
     &                     +tde (i,k)*t(i,k+2,jc,nc,m)
12         continue

           k=kmm1
           do i=istart,iend
              tplus(i,k) = talf(k,1)*t(i,k+1,jc,nc,m) +
     &             tbet(k,1)*t(i,k  ,jc,nc,m)
     &             +tgam(k,1)*t(i,k-1,jc,nc,m)
              tmnus(i,k) = tal (i,k)*t(i,k+1,jc,nc,m) +
     &             tbet(k,2)*t(i,k  ,jc,nc,m)
           enddo

 
        do k=1,km
          do i=2,imtm1
            tplusx(i,k) = fm(i+1,k,jc)*talfx(i,1)*t(i+1,k,jc,nc,m)
     &                   +fm(i-1,k,jc)*tgamx(i,1)*t(i-1,k,jc,nc,m)
     &                   +(tbetx(i,1)+(1.-fm(i+1,k,jc))*talfx(i,1)
     &                               +(1.-fm(i-1,k,jc))*tgamx(i,1))
     &                    *t(i,k,jc,nc,m)*fm(i,k,jc)
          enddo
          do i=1,imtm2
            tmnusx(i,k) = (talfx(i,2)+(1.-fm(i+2,k,jc))*tdelx(i,2)
     &                               +(1.-fm(i  ,k,jc))*tbetx(i,2))
     &                    *t(i+1,k,jc,nc,m)*fm(i+1,k,jc)
     &                   +fm(i  ,k,jc)*tbetx(i,2)*t(i  ,k,jc,nc,m)
     &                   +fm(i+2,k,jc)*tdelx(i,2)*t(i+2,k,jc,nc,m)
          enddo
# ifdef cyclic
          tplusx(imt,k)   = tplusx(2,k)
          tplusx(1,k)     = tplusx(imtm1,k)
          tmnusx(imtm1,k) = tmnusx(1,k)
          tmnusx(imt  ,k) = tmnusx(2,k)
# endif
        enddo
c  
       if (j.ne.jmtm1) then
        do k=1,km
          do i=2,imtm1
            tplusyn(i,k,m) = fm(i,k,jp)*talfy(j,1)*t(i,k,jp,nc,m)
     &                      +fm(i,k,jm)*tgamy(j,1)*t(i,k,jm,nc,m)
     &                      +(tbety(j,1)+(1.-fm(i,k,jp))*talfy(j,1)
     &                                  +(1.-fm(i,k,jm))*tgamy(j,1))
     &                       *t(i,k,jc,nc,m)*fm(i,k,jc)
            tmnusyn(i,k,m) = fm(i,k,jc)*tbety(j,2)*t(i,k,jc,nc,m)
     &                      +fm(i,k,jpp) *tdely(j,2)*t(i,k,jpp,nc,m)
     &                      +(talfy(j,2)+(1.-fm(i,k,jc))*tbety(j,2)
     &                                  +(1.-fm(i,k,jpp))*tdely(j,2))
     &                       *t(i,k,jp,nc,m)*fm(i,k,jp)
          enddo
        enddo
c
        do k=1,km
          do i=2,imtm1
            fvnup(i,k) = (fvtotn(i,k)+abs(fvtotn(i,k)))*tplusyn(i,k,m)
     &                  +(fvtotn(i,k)-abs(fvtotn(i,k)))*tmnusyn(i,k,m)
            fvstup(i,k) = (fvtots(i,k)+abs(fvtots(i,k)))*tplusys(i,k,m)
     &                   +(fvtots(i,k)-abs(fvtots(i,k)))*tmnusys(i,k,m)
          enddo
        enddo
c   
       else
        do k=1,km
          do i=2,imtm1
            fvnup(i,k) = fvtotn(i,k)*(t(i,k,jc,nc,m)+t(i,k,jp,nc,m))
            fvstup(i,k) = (fvtots(i,k)+abs(fvtots(i,k)))*tplusys(i,k,m)
     &                   +(fvtots(i,k)-abs(fvtots(i,k)))*tmnusys(i,k,m)
          enddo
        enddo
       endif
#endif
c
c-----------------------------------------------------------------------
c           calculate quantities for the computation of
c           vertical diffusion and advection of tracers
c-----------------------------------------------------------------------
c
#ifdef kmix
c           use diffusivity coefficients for temperature and
c           for salinity (= all other tracers)

            mt2 = min(m,2)
#endif
            do 700 k=1,kmm1
              do 690 i=istart,iend
#ifdef kmix
               vtf(i,k) = vdc(i,k,mt2)*(t(i,k,jc,nm,m)-t(i,k+1,jc,nm,m))
#else
               vtf(i,k) = vdc(i,k)    *(t(i,k,jc,nm,m)-t(i,k+1,jc,nm,m))
#endif
     $                     *dzwr(k)

#ifdef upwind3
                wtot(i,k) = w(i,k)
# ifdef isopycmix
     &                             + wisop(i,k)
# endif
                fwb1(i,k) =   (wtot(i,k)-abs(wtot(i,k)))*tplus(i,k)
     &                       +(wtot(i,k)+abs(wtot(i,k)))*tmnus(i,k)
#else
                fwb1(i,k)= w(i,k)*(t(i,k,jc,nc,m) + t(i,k+1,jc,nc,m))
#endif
690           continue
700         continue
c
c           for vertical diffusion of tracers:
c           set k=0 elements to reflect surface tracer flux.
c           set bottom level "kz" to reflect insulation condition.
c           for vertical advection of tracers:
c           set k=0 elements of vertical advection array to the rigid
c           lid condition (w(0) = 0). also assume w(km)=0. If "kz" <
c           "km" and there is a bottom slope, w(kz) may be non zero.
c
c
            do 800 i=istart,iend
              fwb1(i,0)        = c0
              fwb1(i,km)       = c0
#ifdef mod_river_salt_flux
# ifdef mod_river_salt_flux_bug

              if ((m.eq.2) .and. (maskrivf(i,j).eq.1) ) then
                 zwkrivr       = 1.0d0 / zw(kriv)
                 vtf(i,0)      = stf(i,m)*dzt(1)*zwkrivr
                 do 805 k = 2,kriv
                    sourct(i,k,m) = sourct(i,k,m) + stf(i,m)*zwkrivr
 805             continue
              else
                 vtf(i,0)      = stf(i,m)
              endif
# else
              if ((m.eq.2) .and. (maskrivf(i,j).eq.1) ) then
                 zwkrivr       = 1.0d0 / zw(kriv)

               do 805 k=1,kriv
                 sourct(i,k,m)  = sourct(i,k,m) + stf(i,m)*zwkrivr
  805          continue
               stf(i,m)         = c0
               vtf(i,0)         = c0

              else
                 vtf(i,0)      = stf(i,m)
              endif
# endif

#else  
              vtf(i,0)      = stf(i,m)
#endif
              vtf(i,kmt(i,j))  = btf(i,m)
800         continue

c-----------------------------------------------------------------------
c           construct auxiliary arrays for statement functions to
c           prevent unnecessary computation.
c-----------------------------------------------------------------------

            do 900 k=1,km
              do 890 i=istart,iend+1
#ifdef upwind3
                aux1(i,k) = ((fuw(i,k)+abs(fuw(i,k)))*tplusx(i-1,k)
     &                      +(fuw(i,k)-abs(fuw(i,k)))*tmnusx(i-1,k)
     &                      )*p5
#else
                aux1(i,k) = fuw(i,k)*(t(i,k,jc,nc,m)+t(i-1,k,jc,nc,m))
     &                      *p5
#endif
#ifndef isopycmix
                aux2(i,k) = dxu2r(i-1)*(t(i,k,jc,nm,m)-t(i-1,k,jc,nm,m))
#endif
890           continue
900         continue

c-----------------------------------------------------------------------
c           construct tracer source terms
c-----------------------------------------------------------------------

c-----------------------------------------------------------------------
c           code change:
c           instead of using the restoring term "restr(imt,1:nt)", now 
c           the surface flux array "smf(imt,nt)" is used in the model

#ifdef isopycmix

c-----------------------------------------------------------------------
c           construct arrays for use in isopycnal diffusion calculation
c-----------------------------------------------------------------------

            call isop1 (j, m)
# ifndef upwind3
c
c     compute "wisop"*(tracer) at the center of the top face of the "t"
c     grid box
c
      do 962 k=1,kmm1
        do 961 i=istart,iend
          wisopt(i,k) = wisop(i,k)*(t(i,k,jc,nm,m)+t(i,k+1,jc,nm,m))
 961    continue
 962  continue

c
c     now consider the top and bottom boundaries
c
      do 965 i=istart,iend
        wisopt(i,0) = c0
        wisopt(i,km) = c0
 965  continue
c
# endif
#endif
#ifdef keepterms
c
c-----------------------------------------------------------------------
c           if terms are defined as arrays, then calculate them here
c           otherwise statement functions will be used
c-----------------------------------------------------------------------
c
            do 980 k=1,km
              do 970 i=istart,iend
#include "fdift.h"
970           continue
980         continue
#endif
c
c-----------------------------------------------------------------------
c           calculate the new tracer quantities allowing for implicit
c           treatment of vertical diffusion
c-----------------------------------------------------------------------
c
            do 1000 k=1,km
              twodt(k) = c2dtts*dtxcel(k)
              do 990 i=istart,iend
                ta(i,k,m) = (t(i,k,jc,nm,m) + twodt(k)*(
     $                       UTx(i,k) + VTy(i,k) + WTz(i,k)
#ifdef isopycmix
     $                     + Tisox(i,k) + Tisoy(i,k) + Tisoz(i,k)
# ifndef upwind3
c
c     add in the isopycnal mixing advection terms
c
     $                     - UTxiso(i,k) - VTyiso(i,k) - WTziso(i,k)
c
# endif
#else
     $                     + Txx(i,k) +Tyy(i,k)
#endif
#if defined implicitvmix || defined isopycmix
     $                     + Tzz(i,k)*(c1-aidif)
#else
     $                     + Tzz(i,k)
#endif
#if defined abiotic && !defined run_future
     $                     - Lambda(m)*t(i,k,jc,nm,m)
#endif
     $                     + sourct(i,k,m))
     $                                   )*fm(i,k,jc)
990           continue
1000        continue

c    WGL Feb 15/07 Insert Shan Chen's code (from CAGMOD) here, but
c                  re-organize ifdef for proper selection
c

#if defined rhs_avg

            do 1001 k=1,km
              do 991 i=istart,iend

c--------------------add for rh file -----------------------------
      divux = (fuwt1(i+1,k) - fuwt1(i,k))*dxtr(i)*cstr(j)
      divuy = (fvn(i,k) - fvst(i,k))*csdytr(j)
c     divuz = (w(i,k) - w(i,k-1))*dztr(k)
      divuz = -divux - divuy

      divuisox = (uisop(i,k) - uisop(i-1,k))*dxtr(i)*cstr(j)
      divuisoy = (visopn(i,k)*csu(j) - visops(i,k)*csu(j-1))
     &                                              *csdytr(j)
c     divuisoz = (wisop(i,k) - wisop(i,k-1))*dztr(k)
      divuisoz = -divuisox - divuisoy

      ra(i,k,1,m) = (UTx(i,k)+t(i,k,jc,nc,m)*
     &              (divux + divuisox))*fm(i,k,jc)
      ra(i,k,2,m) = (VTy(i,k)+t(i,k,jc,nc,m)*
     &              (divuy + divuisoy))*fm(i,k,jc)
      ra(i,k,3,m) = (WTz(i,k)+t(i,k,jc,nc,m)*
     &              (divuz + divuisoz))*fm(i,k,jc)

# ifdef isopycmix
      ra(i,k,4,m) = Tisox(i,k)*fm(i,k,jc)
      ra(i,k,5,m) = Tisoy(i,k)*fm(i,k,jc)
      ra(i,k,7,m) = Tisoz(i,k)*fm(i,k,jc)
      ra(i,k,11,m)= sourct(i,k,m)*fm(i,k,jc)
      ra(i,k,12,m)= 0
# else
      ra(i,k,4,m) = Txx(i,k)*fm(i,k,jc)
      ra(i,k,5,m) = Tyy(i,k)*fm(i,k,jc)
      ra(i,k,7,m) = sourct(i,k, m)*fm(i,k,jc)
      ra(i,k,8,m) = 0
# endif

# ifdef isopycmix

      ra(i,k,8,m) = ( cstr(j)*dxtr(i)*(
     &   ((uisop(i-1,k)+abs(uisop(i-1,k)))*tplusx(i-1,k)
     & +(uisop(i-1,k)-abs(uisop(i-1,k)))*tmnusx(i-1,k)
     &                      )*p5 -
     & ((uisop(i,k)+abs(uisop(i,k)))*tplusx(i,k)
     & +(uisop(i,k)-abs(uisop(i,k)))*tmnusx(i,k)
     &                      )*p5)
     & + t(i,k,jc,nc,m)*divuisox )*fm(i,k,jc)

       tmpys = visops(i,k)*csu(j-1)
       tmpyn = visopn(i,k)*csu(j)
       if (j.ne.jmtm1) then
         ra(i,k,9,m) = ( csdyt2r(j)*(
     &     ((tmpys+abs(tmpys))*tplusys(i,k,m)
     &     +(tmpys-abs(tmpys))*tmnusys(i,k,m))
     &   - ((tmpyn+abs(tmpyn))*tplusyn(i,k,m)
     &     +(tmpyn-abs(tmpyn))*tmnusyn(i,k,m))
     &     ) + t(i,k,jc,nc,m)*divuisoy )*fm(i,k,jc)
       else
         ra(i,k,9,m) = ( csdyt2r(j)*(
     &     ((tmpys+abs(tmpys))*tplusys(i,k,m)
     &     +(tmpys-abs(tmpys))*tmnusys(i,k,m))
     &   -   tmpyn*(t(i,k,jc,nc,m)+t(i,k,jp,nc,m))
     &     )  + t(i,k,jc,nc,m)*divuisoy )*fm(i,k,jc)
      endif

       ra(i,k,10,m)= ( dzt2r(k)*(
     &       ((wisop(i,k)-abs(wisop(i,k)))*tplus(i,k)
     &       +(wisop(i,k)+abs(wisop(i,k)))*tmnus(i,k))
     &  -    ((wisop(i,k-1)-abs(wisop(i,k-1)))*tplus(i,k-1)
     &       +(wisop(i,k-1)+abs(wisop(i,k-1)))*tmnus(i,k-1))
     &     ) + t(i,k,jc,nc,m)*divuisoz )*fm(i,k,jc)

# endif

991           continue
1001        continue
#endif

c----------------------------------------------------------------
c    WGL Feb 14/07 End insert of Shan Chen's code (CAGMOD)

#ifdef bio_varChlNdiag
            do k=1,km
               do i=istart,iend
                  ta(i,k,9) = bthbalz(i,k) * ta(i,k,6)
               enddo
            enddo
#endif


#if defined biotic || defined bioticOCMIP2 || defined cfc1112
c
c KZ Jun 2002 hole filling scheme to counteract negative concentrations
c due to centered differencing over large gradients
c
                                                                                         
c sumhtb is the old weighted sum for row j
c sumdta is the weighted difference (after resetting all negative
c values (if any) to epsln=1.0e-20)
c skip adjusting temp and salt as both can be negative (temp is in deg.C
c and salt is in msu = (psu/1000.0 - 0.035)
c
                                                                                         
# ifdef holefilling
                                                                                         
        if (m.ge.3) then
           sumhtb(m) = 0.0
           sumdta(m) = 0.0
           tafctr = 1.0
                            
           do i=2,imtm1
              fxh = cst(j)*dyt(j)*dxt(i)
              do k=1,kmt(i,j)
                 boxfxh = fxh*dzt(k)*fm(i,k,jc)
c
                 taold(i,k,m) = ta(i,k,m)
                 tanew(i,k,m) = max(0.0,taold(i,k,m))
     $                        + epsln*max(0.0, sign(1.0, -taold(i,k,m)))
c
                 sumhtb(m) = sumhtb(m) + taold(i,k,m)*boxfxh
                 sumdta(m) = sumdta(m) +
     $                                (tanew(i,k,m)-taold(i,k,m))*boxfxh
c
              enddo
           enddo
                   
c adjust new ta to conserve mass
c
           if (sumhtb(m).le.0.0) goto 1498
c
           tafctr = sumhtb(m) / (sumhtb(m)+sumdta(m))
c
           do i=2,imtm1
              do k=1,kmt(i,j)
                 ta(i,k,m) = tanew(i,k,m) * tafctr
              enddo
           enddo
#ifdef cyclic
           do k=1,km
              ta(1  ,k,m) = ta(imtm1,k,m)
              ta(imt,k,m) = ta(2    ,k,m)
           enddo
#endif

 1498      continue
        endif
                   
# endif /* holefilling */
                         
#endif  /* biotic OR bioticOCMIP2 OR cfc1112 */

#if defined ewmix
# ifdef model192x96l29_3x3v2
            if (j.eq.68) then
               call ewhmix(189,193,m,6)
            else if (j.eq.82) then
               call ewhmix(153,160,m,2)
            endif
# endif
# ifdef model192x96v5
c
c      WGL Feb 11/99       
C      WGL April 23, 2002 ewmix2 added
c
c----------------------------------------------------------------------
c
#  if defined ewmix2 || defined ewmix3
            if (j.eq.81) then
               call ewhmix(152,157,m,2)
            else if (j.eq.82) then
               call ewhmix(152,157,m,2)
            else if (j.eq.89) then
               call ewhmix(130,151,m,2)
            else if (j.eq.90) then
               call ewhmix(130,151,m,2)
            endif
#  else
            if (j.eq.69) then
               call ewhmix(3,188,m,6)
            else if (j.eq.70) then
               call ewhmix(3,188,m,6)
            else if (j.eq.81) then
               call ewhmix(152,157,m,2)
            else if (j.eq.82) then
               call ewhmix(152,157,m,2)
            else if (j.eq.89) then
               call ewhmix(130,151,m,2)
            else if (j.eq.90) then
               call ewhmix(130,151,m,3)
            endif
#  endif
# endif
# ifdef model192x96l33v1
c
c      WGL April 16,2002
c----------------------------------------------------------------------
c
#  if defined ewmix2 || defined ewmix3
            if (j.eq.81) then
               call ewhmix(152,157,m,6)
            else if (j.eq.82) then
               call ewhmix(152,157,m,6)
            else if (j.eq.89) then
               call ewhmix(130,151,m,6)
            else if (j.eq.90) then
               call ewhmix(130,151,m,6)
            endif
#  else
            if (j.eq.69) then
               call ewhmix(3,188,m,10)
            else if (j.eq.70) then
               call ewhmix(3,188,m,10)
            else if (j.eq.81) then
               call ewhmix(152,157,m,6)
            else if (j.eq.82) then
               call ewhmix(152,157,m,6)
            else if (j.eq.89) then
               call ewhmix(130,151,m,6)
            else if (j.eq.90) then
               call ewhmix(130,151,m,6)
            endif
#  endif

# endif
# ifdef model256x192l29
c
c      WGL Feb 11/04 ewmix for 256x192l29 added
c          ewmix2 not valid for this model
c      WGL April 23/04 do 2 grids for Med mixing
c          Northern 2 for lk7mod, southern 2 for lk8mod
c          and compare to single grid case of lk6mod.
c           (J=136,137,138)
c----------------------------------------------------------------------
c
#  if defined ewmix2 || defined ewmix3
            error! ewmix2 or ewmix3 not valid for 256x192l29 model
#  else
            if (j.eq.176) then
               call ewhmix(168,203,m,3)
            else if (j.eq.164) then
               call ewhmix(204,209,m,2)
            else if (j.eq.136) then
               call ewhmix(252,257,m,4)
            endif
#  endif
# endif
# ifdef model256x192l33v1
c
c      WGL Apr 27/06 ewmix for 256x192l33v1 added (starting LQ1MOD)
c      WGL Feb 11/04 ewmix for 256x192l29 added
c          ewmix2 not valid for this model
c      WGL April 23/04 do 2 grids for Med mixing
c          Northern 2 for lk7mod, southern 2 for lk8mod
c          and compare to single grid case of lk6mod.
c           (J=136,137,138)
c----------------------------------------------------------------------
c
#  if defined ewmix2 || defined ewmix3
            error! ewmix2 or ewmix3 not valid for 256x192l33v1 model
#  else
            if (j.eq.176) then
               call ewhmix(168,203,m,7)
            else if (j.eq.164) then
               call ewhmix(204,209,m,6)
            else if (j.eq.136) then
               call ewhmix(252,257,m,8)
            endif
#  endif
# endif

# ifdef model256x192l40v1
c
c      WGL Jan 26/07 ewmix for 256x192l40v1 added (starting LS8MOD)
c----------------------------------------------------------------------
c
#  if defined ewmix2 || defined ewmix3
            error! ewmix2 or ewmix3 not valid for 256x192l40v1 model
#  else
            if (j.eq.176) then
               call ewhmix(168,203,m,14)
            else if (j.eq.164) then
               call ewhmix(204,209,m,11)
            else if (j.eq.136) then
               call ewhmix(252,257,m,19)
            endif
#  endif
# endif

# ifdef model256x192l45v1
c
c      WGL Jun 12/08 ewmix for 256x192l45v1 added (starting AGE)
c----------------------------------------------------------------------
c
#  if defined ewmix2 || defined ewmix3
            error! ewmix2 or ewmix3 not valid for 256x192l45v1 model
#  else
            if (j.eq.176) then
               call ewhmix(168,203,m,19)
            else if (j.eq.164) then
               call ewhmix(204,209,m,15)
            else if (j.eq.136) then
               call ewhmix(252,257,m,24)
            endif
#  endif
# endif

#endif

#ifdef freezecheck
c
c----------------------------------------------------------------------
c           Check to make sure surface values in high latitudes
c           do not go below -1.96   WGL APRIL 16/95
c           (NCOM 1.3 insertion: Aug 25/98  WGL)
c
            if ((m.eq.1) .and. eots) then
               do 1039 nl = 1,nlfrz
                  do 1037 i=2,imtm1
                     if (ta(i,nl,1).lt.-1.96) then
                        tad = -1.96 - ta(i,nl,1)
                        tadjst(i,j,nl) = tadjst(i,j,nl) + tad
# ifdef coupler_cgcm
                        tadjst2(i,j,nl) = tadjst2(i,j,nl) + tad
# endif
                        ta(i,nl,1) = -1.96
                     endif
1037              continue

                  tadjst(1,j,nl)   = tadjst(imtm1,j,nl)
                  tadjst(imt,j,nl) = tadjst(2,j,nl)
# ifdef coupler_cgcm
                  tadjst2(1,j,nl)   = tadjst2(imtm1,j,nl)
                  tadjst2(imt,j,nl) = tadjst2(2,j,nl)
# endif
                  ta(1,nl,1)       = ta(imtm1,nl,1)
                  ta(imt,nl,1)     = ta(2,nl,1)
1039           continue
c
c     WGL Oct 10/03 sum should be over dtts not c2dtts
c
            tadtim(j) = tadtim(j) + dtts
# ifdef coupler_cgcm
            tadtim2(j) = tadtim2(j) + c2dtts
# endif
            endif
c

#endif


#if defined implicitvmix || defined isopycmix
c
c----------------------------------------------------------------------
c           solve vertical diffusion implicitly
c----------------------------------------------------------------------

# if defined  rhs_avg
c     WGL March 16/07 from Shan Chen's CAIMOD, this piece was
c                     missing from the code and was added afterwards into
c                     the LSFMOD code.

       do 1110 k=1,km
         do 1115 i=istart, iend
           aux1(i,k)= ta(i,k,m)
 1115    continue
 1110  continue
c

# endif

            call invtri (ta(1,1,m),  stf(1,m), btf(1,m)

# ifdef kmix
     $,       vdc(1,1,mt2), twodt, kmt, fm(1,1,jc), istart, iend, j)
# else
     $,       vdc         , twodt, kmt, fm(1,1,jc), istart, iend, j)
# endif

c
c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection
c

# if defined  rhs_avg
       do 1120 k=1,km
         twodtr = c1/twodt(k)
         do 1125 i=istart, iend
           ra(i,k,6,m) = (ta(i,k,m)-aux1(i,k))*twodtr*fm(i,k,jc)
 1125    continue
 1120  continue

c----------------- add for rh  file-------------------
#  ifdef isopycmix
       do 1130 k=1,km
         do 1135 i=istart, iend
           ra(i,k,12,m)=(ta(i,k,m)- t(i,k,jc,nm,m))/twodt(k)
     &                  *fm(i,k,jc)
c      if (ra(i,k,12,m) .ne. 0) then
c         write(stdout, *) "**********wrong pattern ************"
c      endif
 1135    continue
 1130  continue
#  else

       do 1130 k=1,km
         do 1135 i=istart,iend
           ra(i,k,8,m) = (ta(i,k,m)-t(i,k,jc,nm,m))/twodt(k)
     &                   *fm(i,k,jc)
 1135    continue
 1130  continue
#  endif
# endif

c    WGL Feb 08/07   end insert of CAIMOD code


#endif
c-----------------------------------------------------------------------
# ifdef isopycmix
c
c     save the north - central isopycnal diffusion of "e(i,k,2)"
c     (yy + zy terms ... xy is neglected) into "es(i,k,m)" for
c     use during the next j row calculation
c
      do 1190 k=1,km
        do 1180 i=1,imt
          es(i,k,m) = e(i,k,2)
1180    continue
1190  continue
c
# endif

1200      continue

# if !defined implicitvmix && !defined pwpmix
#  ifndef fullconvect
c
c-----------------------------------------------------------------------
c         convectively adjust water column if gravitationally unstable
c         over longitudinal strips of ocean points
c-----------------------------------------------------------------------
c
c         ncon determines number of passes through convection loop
c
c         ks=1: compare lev. 1 to 2; 3 to 4; etc.
c         ks=2: compare lev. 2 to 3; 4 to 5; etc.
c
          do 1400 n=1,ncon
            do 1390 ks=1,2
c
c             find density for entire slab for stability determination
c
              call statec (ta(1,1,1), ta(1,1,2), tempik(1,1,1), ks)
c
c                 set "heavy water" in land to stop convection
c
                  dense = 1.e15
                  do 1340 i=istart,iend
                    k = kmt(i,j) + 1
                    if (k .le. km) then
                      tempik(i,k,1) = dense
                    endif
1340              continue
c
c                 if unstable,  mix tracers on adjoining levels
c
                  do 1370 m=1,nt
                    do 1360 k=ks,kmm1,2
                      do 1350 i=istart,iend
                        if (tempik(i,k,1) .gt. tempik(i,k+1,1)) then
                          ta(i,k,m) = (dztxcl(k)  *ta(i,k,m) +
     $                                 dztxcl(k+1)*ta(i,k+1,m))
     $                                 *dzwxcl(k)
                          ta(i,k+1,m) = ta(i,k,m)
                        endif
1350                  continue
1360                continue
1370              continue
1390        continue
1400      continue
#  endif /* NOT fullconvect */

#  ifdef fullconvect
c KZ 1999/03/22
c
c-----------------------------------------------------------------------
c         convectively adjust water column if gravitationally unstable
c         using full explicit convection adjustment - Rahmstorfs scheme
c-----------------------------------------------------------------------
c

c
c     because the Unesco equation of state is not valid below -2C, the
c     minimum temperature is set to -2C here for the first "ktchk"
c     vertical levels (see "param.h"; currently ktchk is set to km)
c
        do 1303 k=1,ktchk
           do 1304 i=1,imt
              temp(i,k) = max(-2.0,ta(i,k,1))
 1304      enddo
 1303   enddo

c
c       find density of entire row for stability determination
c
        do 1311 l=1,km-1
           do 1312 i=istart,iend
              l1=l+1
              tup = temp(i,l1)   - to(l1)
              sup =   ta(i,l1,2) - so(l1)
              tlo = temp(i, l)   - to(l1)
              slo =   ta(i, l,2) - so(l1)
              rhoup(i,l1) = dens (tup, sup, l1)
              rholo(i,l)  = dens (tlo ,slo ,l1)
 1312      enddo
 1311   enddo

        do 1305 i=istart,iend
           kcon     = kmt(i,j)
           lctot(i) = 0
c
c KZ 1999/11/02
c lconalast and lconblast have to be reset before the check for kcon=0,
c otherwise lcven(i,j) over land points to the east of a ventilated ocean
c point might get the same value as lcven(i,j) for this ocean point.
c
           lconalast = 0
           lconblast = 0

           if (kcon .eq. 0) goto 1310
           lcon       = 0

c         1. initial search for uppermost unstable pair; if none is
c            found, move on to next column
c
           do 1307 k=kcon-1,1,-1
              if (rholo(i,k) .gt. rhoup(i,k+1)) lcon = k
 1307      enddo

           if (lcon .eq. 0) goto 1310

 1319      lcona = lcon
           lconb = lcon + 1

c         2. mix the first two unstable layers

           dztsum = dztxcl(lcona) + dztxcl(lconb)

c Treat temperature separately
c
           trasum(1)        = ta(i,lcona,1)*dztxcl(lcona) +
     &                        ta(i,lconb,1)*dztxcl(lconb)
           tramix           = trasum(1) / dztsum
           ta(i,lcona,1) = tramix
           ta(i,lconb,1) = tramix
           ttt = max(-2.0,tramix)
           temp(i,lcona) = ttt
           temp(i,lconb) = ttt

           do 1309 n=2,nt
              trasum(n)        = ta(i,lcona,n)*dztxcl(lcona) +
     &                           ta(i,lconb,n)*dztxcl(lconb)
              tramix           = trasum(n) / dztsum
              ta(i,lcona,n) = tramix
              ta(i,lconb,n) = tramix
 1309      enddo
c
c         3. test layer below lconb
c
 1306      continue
           if (lconb .eq. kcon) goto 1308
c
           l1 = lconb + 1
           rholo(i,lconb) = dens (temp(i,lconb)-to(l1)
     &,                           ta(i,lconb,2)-so(l1), l1)
c
           if (rholo(i,lconb) .gt. rhoup(i,l1)) then
              lconb = lconb+1
              dztsum = dztsum + dztxcl(lconb)

c Treat temperature separately
c
              trasum(1) = trasum(1) + ta(i,lconb,1)*dztxcl(lconb)
              tramix = trasum(1) / dztsum
              ttt = max(-2.0,tramix)
              do 1315 lmix=lcona,lconb
                 ta(i,lmix,1) = tramix
                 temp(i,lmix) = ttt
 1315         enddo

              do 1313 n=2,nt
                 trasum(n) = trasum(n) + ta(i,lconb,n)*dztxcl(lconb)
                 tramix = trasum(n) / dztsum
                 do 1314 lmix=lcona,lconb
                    ta(i,lmix,n) = tramix
 1314            enddo
 1313         enddo
              goto 1306
           end if
c
c         4. test layer above lcona
c
 1308      continue
           if (lcona .gt. 1) then
              l1 = lcona-1
              rholo(i,l1) = dens(temp(i,l1)-to(lcona)
     &,                          ta(i,l1,2)-so(lcona),lcona)
              rhoup(i,lcona) = dens(temp(i,lcona)-to(lcona)
     &,                             ta(i,lcona,2)-so(lcona),lcona)
              if (rholo(i,lcona-1) .gt. rhoup(i,lcona)) then
                 lcona = lcona-1
                 dztsum = dztsum + dztxcl(lcona)

c Treat temperature separately
c
                 trasum(1) = trasum(1) + ta(i,lcona,1)*dztxcl(lcona)
                 tramix = trasum(1) / dztsum
                 ttt = max(-2.0,tramix)
                 do 1318 lmix=lcona,lconb
                    ta(i,lmix,1) = tramix
                    temp(i,lmix) = ttt
 1318            enddo

                 do 1316 n=2,nt
                    trasum(n) = trasum(n) + ta(i,lcona,n)*dztxcl(lcona)
                    tramix = trasum(n) / dztsum
                    do 1317 lmix=lcona,lconb
                       ta(i,lmix,n) = tramix
 1317               enddo
 1316            enddo
                 goto 1306
              end if
           end if
c
c         5. remember the total number of levels mixed by convection
c            in this water column, as well as the ventilated column
c
c KZ 1999/06/17 remember the extent of the last ventilating convection
c
           lctot(i) = lctot(i) + lconb - lcona + 1
           if (lcona .eq. 1) then
              lconalast=lcona
              lconblast=lconb
           endif

c
c         6. resume search if step 3. and 4. have been passed and this
c            unstable part of the water column has thus been removed,
c            i.e. find further unstable areas further down the column
c
           if (lconb .eq. kcon) goto 1310
           lcon = lconb
c
 1302      continue
           lcon = lcon + 1
c
           if (lcon .eq. kcon) goto 1310
c
           if (rholo(i,lcon) .le. rhoup(i,lcon+1)) goto 1302
c
           goto 1319

 1310      continue

#  ifdef convectout
c KZ 1999/06/14 Adding convectout capability when fullconvect
c make sure to count only when column gets ventilated, otherwise
c some levels get counted several times over.
c
c          if (lconalast .eq. 1) then
c
c WGL 1999/10/29 Minor correction: we should only do
c count for convection when we are at the end of a timestep
c or else the values for nconxy may be out by a factor of
c   (steps + steps/nmix) / steps
c
           if ((lconalast.eq.1) .and. eots) then
              do 1320 lmix=lconalast,lconblast
                 nconxy(i,j,lmix) = nconxy(i,j,lmix)+1
 1320         continue
              lcven(i,j) = lcven(i,j) + lconblast
           endif
#  endif  /* convectout */

 1305   enddo  /* istart, iend */
c

# endif /* fullconvect */
#endif  /* NOT implicitvmix  AND NOT pwpmix */

#ifndef pwpmix
c KZ Oct 1999
c Skip all this if pwpmix is on; instead, do it in pwprimix.
                                                                                         
c
#ifdef fourfil
c
c-----------------------------------------------------------------------
c     fourier filter tracers at high latitudes
c-----------------------------------------------------------------------
c
# ifdef cyclic
c
c     set cyclic boundary conditions on newly computed tracers
c
      do 1600 m=1,nt
        do 1590 k=1,km
          ta(1  ,k,m) = ta(imtm1,k,m)
          ta(imt,k,m) = ta(2    ,k,m)
1590    continue
1600  continue
# endif
      call filt (j)
c
#endif

c-----------------------------------------------------------------------
c     transfer quantities computed to the north of the present row
c     to be defined to the south in the computation of the next row
c-----------------------------------------------------------------------
      if (j .ne. jerow) then

        do 1800 k=1,km
          do 1790 i=1,imt
            fuwt1(i,k) = fuwt2(i,k)
c           fvst(i,k) = fvn(i,k)*fx
            fvst(i,k) = fvn(i,k)
            fvnt1(i,k) = fvnt2(i,k)
c
#ifdef upwind3
           do m=1,nt
            tplusys(i,k,m) = tplusyn(i,k,m)
            tmnusys(i,k,m) = tmnusyn(i,k,m)
           enddo
#endif
            rhos(i,k) = rhon(i,k)
1790      continue
1800    continue
      endif
#ifdef cyclic
c
c     set cyclic boundary conditions on newly computed tracers
c
      do 1900 m=1,nt
        do 1890 k=1,km
          ta(1  ,k,m) = ta(imtm1,k,m)
          ta(imt,k,m) = ta(2    ,k,m)

c
c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection
c

#if defined  rhs_avg
           do 1880 n=1,nrhs
              ra(1  ,k,n,m) = ra(imtm1,k,n,m)
              ra(imt,k,n,m) = ra(2    ,k,n,m)
1880       continue
#endif

c    WGL Feb 08/07 End Insert of CAIMOD code


1890    continue
1900  continue
#endif


#ifdef biotic
      if (eots) then
         do i=1,imt
            bts_cdav(i,j) = bts_cdav(i,j) + ta(i,1,1)
            bns_cdav(i,j) = bns_cdav(i,j) + max(ta(i,1,5),0.0)
         enddo
      endif
#endif

#ifdef kzday
      if (j.eq.48) then
         write(*,*)'tracer bts: i96j48   = '
     $        ,itt,eots,ta(96,1,1),bts_cdav(96,48)
         write(*,*)'tracer bns: i96j48   = '
     $        ,itt,eots,ta(96,1,5),bns_cdav(96,48)
      endif
#endif


# ifdef holefilling_last

      do m=3,nt
           sumhtb(m) = 0.0
           sumdta(m) = 0.0
           tafctr = 1.0
                            
           do i=2,imtm1
              fxh = cst(j)*dyt(j)*dxt(i)
              do k=1,kmt(i,j)
                 boxfxh = fxh*dzt(k)*fm(i,k,jc)
c
                 taold(i,k,m) = ta(i,k,m)
                 tanew(i,k,m) = max(0.0,taold(i,k,m))
     $                        + epsln*max(0.0, sign(1.0, -taold(i,k,m)))
c
                 sumhtb(m) = sumhtb(m) + taold(i,k,m)*boxfxh
                 sumdta(m) = sumdta(m) +
     $                                (tanew(i,k,m)-taold(i,k,m))*boxfxh
c
              enddo
           enddo
                   
c adjust new ta to conserve mass
c
           if (sumhtb(m).le.0.0) goto 1499
c
           tafctr = sumhtb(m) / (sumhtb(m)+sumdta(m))
c
           do i=2,imtm1
              do k=1,kmt(i,j)
                 ta(i,k,m) = tanew(i,k,m) * tafctr
              enddo
           enddo
#ifdef cyclic
           do k=1,km
              ta(1  ,k,m) = ta(imtm1,k,m)
              ta(imt,k,m) = ta(2    ,k,m)
           enddo
#endif

 1499      continue
           
        enddo  /* m loop */
                   
# endif /* holefilling_last */


c
#if !defined northpole
c
c-----------------------------------------------------------------------
c     set new velocities at northern wall to zero since no pass through
c     clinic is made for this row
c-----------------------------------------------------------------------
c
      if (j .eq. jmtm1) then
        do 2000 k=1,km
          do 1990 i=1,imt
            ua(i,k) = c0
            va(i,k) = c0
1990      continue
2000    continue
      endif
#endif
                                                            
#endif  /* not defined pwpmix */

#include "fini.h"
      R_FINI_
      return
      end
 
