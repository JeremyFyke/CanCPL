#include "CPP_I"
#include "CPP_I_ocean"

      subroutine ord2_node0
#include "top.h"
#include "param.h"
#include "cccma.h"
#include "ctmngr.h"
#include "emode.h"
#include "iounit.h"
#include "switch.h"
#include "slabs.h"
#include "srfbcd.h"
#include "cccslab.h"
c
#if defined abiotic || defined biotic || defined bioticOCMIP2
c
# include "carbon_ph.h"
c
#endif
c

c#ifdef solar_penetr   
# if !defined biotic 
#include "solarpenetr.h"   
#endif  

#ifdef biotic
# ifdef bio_diel_dt || defined bio_boxatm \
                         || defined bio_climate_emissions
c
# include "carbon_daily.h"
c
# endif
#endif

c
      integer i, ind1, ind2, ind2a, ind2b, ind3a, ind3b, ind3c
      integer ind3d, ind4a, ind4b, ind4c, ind4d, ind5a, ind5b
      integer ittm1, ittm1n, j, k, ltau, mitt1, mitt2, n, nt1
      integer nt2, nt3

      real slabin(imt,km,nvar)

c     WGL July/03 Note only allow for 2 tracers here. Need to
c                 adjust for more later
c KZ added carbon stuff here
c
      real tow2(imt,km,jmt,ntsdsk)
      real sow2(imt,km,jmt,ntsdsk)
      real uow2(imt,km,jmt,ntsdsk)
      real vow2(imt,km,jmt,ntsdsk)
c

#ifdef abiotic
      real diw2(imt,km,jmt,ntsdsk)
      real drw2(imt,km,jmt,ntsdsk)
#endif

#ifdef bioticOCMIP2
      real diw2(imt,km,jmt,ntsdsk)
      real alw2(imt,km,jmt,ntsdsk)
      real pow2(imt,km,jmt,ntsdsk)
      real dpw2(imt,km,jmt,ntsdsk)
      real bow2(imt,km,jmt,ntsdsk)
#endif

#ifdef biotic
      integer ind3e, ind3f, ind3g, ind3h, ind3i, ind3j, ind3k
      integer ind4e, ind4f, ind4g, ind4h, ind4i, ind4j, ind4k

      real diw2(imt,km,jmt,ntsdsk)
      real alw2(imt,km,jmt,ntsdsk)
      real bnw2(imt,km,jmt,ntsdsk)
      real bpw2(imt,km,jmt,ntsdsk)
      real bzw2(imt,km,jmt,ntsdsk)
      real bdw2(imt,km,jmt,ntsdsk)
# ifdef bio_varChlN
      real bcw2(imt,km,jmt,ntsdsk)
# endif
#endif


      real datain(imc,jmc)

      integer idata(imt,jmt)
      integer idepth(km)

      character*35  tlabel

#if defined model192x96v5 || defined model192x96l29_3x3v2 || defined model256x192l29
      data idepth /  250,   750,  1250,  1750,  2300,
     &              2950,  3700,  4550,  5525,  6650,
     &              7925,  9350, 10925, 12650, 14525,
     &             16550, 18725, 21050, 23525, 26150, 
     &             28925, 31850, 34850, 37850, 40850,
     &             43850, 46850, 49850, 52850/ 
#endif
#if defined model192x96l33v1 || defined model256x192l33v1
      data idepth /   75,    225,    375,    550,
     &               775,   1050,   1375,   1775,
     &              2300,   2950,   3700,   4550,
     &              5525,   6650,   7925,   9350,
     &             10925,  12650,  14525,  16550,
     &             18725,  21050,  23525,  26150,
     &             28925,  31850,  34850,  37850,
     &             40850,  43850,  46850,  49850,
     &             52850/
#endif

#if defined  model256x192l40v1
      data idepth /   50,    150,    251,    353,
     &               456,    561,    668,    777,
     &               889,   1005,   1126,   1255,
     &              1395,   1549,   1722,   1921,
     &              2154,   2431,   2766,   3177,
     &              3686,   4319,   5105,   6077,
     &              7268,   8708,  10421,  12421,
     &             14711,  17281,  20109,  23166,
     &             26420,  29838,  33389,  37046,
     &             40786,  44590,  48443,  52333/
#endif

#if defined  model256x192l45v1
      data idepth /
     &               35,   105,   175,   245,   315,
     &              386,   458,   530,   603,   678,
     &              755,   834,   916,  1002,  1093,
     &             1191,  1298,  1417,  1553,  1712,
     &             1900,  2127,  2405,  2748,  3176,
     &             3714,  4386,  5220,  6251,  7510,
     &             9024, 10813, 12887, 15245, 17874,
     &            20751, 23847, 27131, 30571, 34137,
     &            37803, 41548, 45355, 49209, 53099/
#endif

      R_START_
#include "start.h"  /* This contains executable statements */
c     call ctm2etm(osyr,osdy,ossc, 
c    1             eyear,emon,eday,ehour,emin,esec)

c     years  = osyr + (osdy-1.0)/365.0 + ossc/86400.0/365.0

c---------------------------------------

      write(6,*) 'nt=',nt

      call prtlab(ibuf)
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)
      call prtlab(ibuf)
      call getfld2(icccri,datain,4HGRID ,-1,4HORPB,-1,ibuf,maxx,ok)
      call prtlab(ibuf)
      if (.not.ok)  call                           xit('ord2',-10)
      if ((ibuf(5).ne.imc) .or. (ibuf(6).ne.jmc))
     &                                    call xit('ord',-11) 
      ittm1 = ibuf(2)
      if (ittm1.eq.0) ittm1 = -1
      itt   = ittm1 + 1

      do 119 j = 1,jmt
         do 117 i = 1,imc
            p(i,j,2)    = datain(i,j) 
  117    continue
         p(imt,j,2)  = p(2,j,2)
  119 continue
 
c-------------
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      call getfld2(icccri,datain,4HGRID ,-1,4HORPB,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('ord2',-12)
      if (ibuf(2).ne.itt)    call                  xit('ord2',-13)
      if ((ibuf(5).ne.imc).or.(ibuf(6).ne.jmc))
     &                                        call xit('ord',-14) 

      do 129 j = 1,jmt
         do 127 i = 1,imc
            p(i,j,1) = datain(i,j) 
  127    continue
         p(imt,j,1)  = p(2,j,1)
  129 continue
 
c---------------------------------------------

c     Deal with PTD, if odd, reorder
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      call getfld2(icccri,datain,4HGRID ,-1,4HORPD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('ord2',-15)
      ittm1n = ibuf(2)
      if (ittm1n.eq.0) ittm1n = -1
      if (ittm1n.ne.ittm1)  call                  xit('ord2',-16)
      if ((ibuf(5).ne.imc).or.(ibuf(6).ne.jmc))
     &                                        call xit('ord',-17)

      mitt1 = mod(itt,2) + 1
      mitt2 = 3 - mitt1
      do 139 j = 1,jmt
         do 137 i = 1,imc
            ptd(i,j,mitt1) = datain(i,j) 
  137    continue
         ptd(imt,j,mitt1) =ptd(2,j,mitt1)
  139 continue
     
c-------------
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      call getfld2(icccri,datain,4HGRID ,-1,4HORPD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('ord2',-18)
      if (ibuf(2).ne.itt)    call                  xit('ord2',-19)
      if ((ibuf(5).ne.imc).or.(ibuf(6).ne.jmc))
     &                                        call xit('ord',-20)

      do 149 j = 1,jmt
         do 147 i = 1,imc
            ptd(i,j,mitt2) = datain(i,j) 
  147    continue
      ptd(imt,j,mitt2) = ptd(2,j,mitt2)
  149 continue

#if defined abiotic || defined biotic || defined bioticOCMIP2
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      call getfld2(icccri,phold,4HGRID ,-1,4H  PH,-1,ibuf,maxx,ok)      
#endif

c#ifdef solar_penetr   
# if !defined biotic 
# ifdef solar_penetr_diel_phys 
 
c read daily-mean attenuation coefficient k_t [1/cm]  
c 
c12345678901234567890123456789012345678901234567890123456789012345678901 
c 
 
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok) 
      
      call getfld2(icccri,datain,4HGRID ,-1,4HOBKT,-1,ibuf,maxx,ok) 
 
      do j = 1,jmc 
         do i = 1,imc 
            bkt_pdav(i,j) = datain(i,j) 
         enddo 
         bkt_pdav(imt,j) = bkt_pdav(2,j) 
      enddo 
      
# endif /* solar_penetr_diel_phys */ 
 
# endif /* !biotic */ 
c#endif  /* solar_penetr */  

#ifdef biotic
# ifdef bio_diel_dt
c
c read attenuation coefficient k_t [1/cm]
c

      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      do k = 1,km

         call getfld2(icccri,datain,4HGRID ,-1,4HOBKT,-1,ibuf,maxx,ok)

         do j = 1,jmc
            do i = 1,imc
               bkt_pdav(i,j,k) = datain(i,j)
            enddo
            bkt_pdav(imt,j,k) = bkt_pdav(2,j,k)
         enddo

      enddo

c
c read surface daily-mean Temperature [deg.C]
c
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      call getfld2(icccri,datain,4HGRID ,-1,4HOBTS,-1,ibuf,maxx,ok)

      do j = 1,jmc
         do i = 1,imc
            bts_pdav(i,j) = datain(i,j)
         enddo
         bts_pdav(imt,j) = bts_pdav(2,j)
      enddo

c
c read surface daily-mean Nitrogen [molN/m3] or [micromolN/cm3]
c
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      call getfld2(icccri,datain,4HGRID ,-1,4HOBNS,-1,ibuf,maxx,ok)

      do j = 1,jmc
         do i = 1,imc
            bns_pdav(i,j) = datain(i,j)
         enddo
         bns_pdav(imt,j) = bns_pdav(2,j)
      enddo

# endif /* bio_diel_dt */

# if defined bio_boxatm || defined bio_climate_emissions

c
c read global mean pCO2_atm from previous day [ppmv]
c
      call getfld2(icccri,datain,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)

      call getfld2(icccri,bpco2_pdav,4HGRID ,-1,4HAPCO,-1,ibuf,maxx,ok)
# endif

#endif  /* biotic  */


c - move CGS unit slab data into individual 4D records (by variable)
c   and convert units. Though these loops and the ones in inrec could
c   have been combined, it makes it clearer to keep these separate.
c   - we could change these later if we want to save a bit more CPU
c     and memory

      nt1 = mod(itt,ntsdsk)   + 1
      nt2 = mod(itt+1,ntsdsk) + 1
      nt3 = mod(itt+2,ntsdsk) + 1

      call inrec(tow2,4HORTE,ntsdsk,nt1,idepth)
      call inrec(tow2,4HORTE,ntsdsk,nt2,idepth)
      call inrec(sow2,4HORSA,ntsdsk,nt1,idepth)
      call inrec(sow2,4HORSA,ntsdsk,nt2,idepth)
c
#ifdef abiotic
      call inrec(diw2,4HODIC,ntsdsk,nt1,idepth)
      call inrec(diw2,4HODIC,ntsdsk,nt2,idepth)
      call inrec(drw2,4HORDC,ntsdsk,nt1,idepth)
      call inrec(drw2,4HORDC,ntsdsk,nt2,idepth)
#endif
c
#ifdef bioticOCMIP2
      call inrec(diw2,4HODIC,ntsdsk,nt1,idepth)
      call inrec(diw2,4HODIC,ntsdsk,nt2,idepth)
      call inrec(alw2,4HOALK,ntsdsk,nt1,idepth)
      call inrec(alw2,4HOALK,ntsdsk,nt2,idepth)
      call inrec(bnw2,4HOPO4,ntsdsk,nt1,idepth)
      call inrec(bnw2,4HOPO4,ntsdsk,nt2,idepth)
      call inrec(bpw2,4HODOP,ntsdsk,nt1,idepth)
      call inrec(bpw2,4HODOP,ntsdsk,nt2,idepth)
      call inrec(bzw2,4HOBO2,ntsdsk,nt1,idepth)
      call inrec(bzw2,4HOBO2,ntsdsk,nt2,idepth)
#endif
c     
#ifdef biotic
      call inrec(diw2,4HODIC,ntsdsk,nt1,idepth)
      call inrec(diw2,4HODIC,ntsdsk,nt2,idepth)
      call inrec(alw2,4HOALK,ntsdsk,nt1,idepth)
      call inrec(alw2,4HOALK,ntsdsk,nt2,idepth)
      call inrec(bnw2,4HOBNI,ntsdsk,nt1,idepth)
      call inrec(bnw2,4HOBNI,ntsdsk,nt2,idepth)
      call inrec(bpw2,4HOBPH,ntsdsk,nt1,idepth)
      call inrec(bpw2,4HOBPH,ntsdsk,nt2,idepth)
      call inrec(bzw2,4HOBZO,ntsdsk,nt1,idepth)
      call inrec(bzw2,4HOBZO,ntsdsk,nt2,idepth)
      call inrec(bdw2,4HOBDE,ntsdsk,nt1,idepth)
      call inrec(bdw2,4HOBDE,ntsdsk,nt2,idepth)
# ifdef bio_varChlN
      call inrec(bcw2,4HOBCH,ntsdsk,nt1,idepth)
      call inrec(bcw2,4HOBCH,ntsdsk,nt2,idepth)
# endif
#endif
c     
      call inrec(uow2,4HOR_U,ntsdsk,nt1,idepth)
      call inrec(uow2,4HOR_U,ntsdsk,nt2,idepth)
      call inrec(vow2,4HOR_V,ntsdsk,nt1,idepth)
      call inrec(vow2,4HOR_V,ntsdsk,nt2,idepth)

#ifdef slab_equiv
      do 570 j = 1, jmt
         do 550 k = 1,km
            do 530 i = 1,imt
               do n = 1,nvar
                  slabda(i,k,n,nt3,j) = slabda(i,k,n,nt2,j)         
               enddo
 530        continue
 550     continue
 570  continue



      do 900 ltau = 1, ntsdsk
         do 800 j = 1, jmt
            do 700 k = 1,km
               do 600 i = 1,imt
                  slabda(i,k,1,ltau,j) = tow2(i,k,j,ltau)
                  slabda(i,k,2,ltau,j) = sow2(i,k,j,ltau)
c
# ifdef abiotic
                  slabda(i,k,3,ltau,j) = diw2(i,k,j,ltau)
                  slabda(i,k,4,ltau,j) = drw2(i,k,j,ltau)
                  slabda(i,k,5,ltau,j) = uow2(i,k,j,ltau)
                  slabda(i,k,6,ltau,j) = vow2(i,k,j,ltau)
# endif
c
# ifdef bioticOCMIP2
                  slabda(i,k,3,ltau,j) = diw2(i,k,j,ltau)
                  slabda(i,k,4,ltau,j) = alw2(i,k,j,ltau)
                  slabda(i,k,5,ltau,j) = pow2(i,k,j,ltau)
                  slabda(i,k,6,ltau,j) = dpw2(i,k,j,ltau)
                  slabda(i,k,7,ltau,j) = bow2(i,k,j,ltau)
                  slabda(i,k,9,ltau,j) = uow2(i,k,j,ltau)
                  slabda(i,k,10,ltau,j)= vow2(i,k,j,ltau)
# endif
c
# ifdef biotic
                  slabda(i,k,3,ltau,j) = diw2(i,k,j,ltau)
                  slabda(i,k,4,ltau,j) = alw2(i,k,j,ltau)
                  slabda(i,k,5,ltau,j) = bnw2(i,k,j,ltau)
                  slabda(i,k,6,ltau,j) = bpw2(i,k,j,ltau)
                  slabda(i,k,7,ltau,j) = bzw2(i,k,j,ltau)
                  slabda(i,k,8,ltau,j) = bdw2(i,k,j,ltau)
#  ifdef bio_varChlN
                  slabda(i,k,9,ltau,j) = bcw2(i,k,j,ltau)
                  slabda(i,k,10,ltau,j)= uow2(i,k,j,ltau)
                  slabda(i,k,11,ltau,j)= vow2(i,k,j,ltau)
#  else
                  slabda(i,k,9,ltau,j)= uow2(i,k,j,ltau)
                  slabda(i,k,10,ltau,j)= vow2(i,k,j,ltau)
#  endif
# endif

#if !defined abiotic && !defined biotic && !defined bioticOCMIP2
                  slabda(i,k,3,ltau,j) = uow2(i,k,j,ltau)
                  slabda(i,k,4,ltau,j) = vow2(i,k,j,ltau)
# endif

  600          continue
  700       continue
  800    continue
  900 continue

#else
      do 570 j = 1, jmt
         ind1  = j*ntsdsk - ntsdsk
         ind2a = (nt2 + ind1)  * nvar - nvar
         ind2b = (nt3 + ind1)  * nvar - nvar
         do 560 n = 1,nvar
            ind3a = (n   + ind2a) * km   - km
            ind3b = (n   + ind2b) * km   - km
            do 550 k = 1,km
               ind4a = (k   + ind3a) * imt  - imt
               ind4b = (k   + ind3b) * imt  - imt
               do 530 i = 1,imt
                  ind5a = i + ind4a
                  ind5b = i + ind4b
                  sdisk(ind5b) = sdisk(ind5a)
  530          continue
  550       continue
  560    continue
  570 continue

      do 900 j = 1, jmt
         ind1  = j*ntsdsk - ntsdsk
         do 800 ltau = 1, ntsdsk
            ind2  = (ltau + ind1)  * nvar - nvar
            ind3a = (1    + ind2)  * km   - km
            ind3b = (2    + ind2)  * km   - km
            ind3c = (3    + ind2)  * km   - km
            ind3d = (4    + ind2)  * km   - km
# ifdef abiotic
            ind3e = (5    + ind2)  * km   - km
            ind3f = (6    + ind2)  * km   - km
# endif
# ifdef bioticOCMIP2
            ind3e = (5    + ind2)  * km   - km
            ind3f = (6    + ind2)  * km   - km
            ind3g = (7    + ind2)  * km   - km
            ind3h = (8    + ind2)  * km   - km
            ind3i = (9    + ind2)  * km   - km
# endif
# ifdef biotic
            ind3e = (5    + ind2)  * km   - km
            ind3f = (6    + ind2)  * km   - km
            ind3g = (7    + ind2)  * km   - km
            ind3h = (8    + ind2)  * km   - km
            ind3i = (9    + ind2)  * km   - km
            ind3j = (10   + ind2)  * km   - km
#  ifdef bio_varChlN
            ind3k = (11   + ind2)  * km   - km
#  endif
# endif
            do 700 k = 1,km
               ind4a = (k + ind3a) * imt  - imt
               ind4b = (k + ind3b) * imt  - imt
               ind4c = (k + ind3c) * imt  - imt
               ind4d = (k + ind3d) * imt  - imt
# ifdef abiotic
               ind4e = (k + ind3e) * imt  - imt
               ind4f = (k + ind3f) * imt  - imt
# endif
# ifdef bioticOCMIP2
               ind4e = (k + ind3e) * imt  - imt
               ind4f = (k + ind3f) * imt  - imt
               ind4g = (k + ind3g) * imt  - imt
               ind4h = (k + ind3h) * imt  - imt
               ind4i = (k + ind3i) * imt  - imt
# endif
# ifdef biotic
               ind4e = (k + ind3e) * imt  - imt
               ind4f = (k + ind3f) * imt  - imt
               ind4g = (k + ind3g) * imt  - imt
               ind4h = (k + ind3h) * imt  - imt
               ind4i = (k + ind3i) * imt  - imt
               ind4j = (k + ind3j) * imt  - imt
#  ifdef bio_varChlN
               ind4k = (k + ind3k) * imt  - imt
#  endif
# endif
               do 600 i = 1,imt
                  sdisk (i+ind4a) = tow2(i,k,j,ltau)
                  sdisk (i+ind4b) = sow2(i,k,j,ltau)
# ifdef abiotic
                  sdisk (i+ind4c) = diw2(i,k,j,ltau)
                  sdisk (i+ind4d) = drw2(i,k,j,ltau)
                  sdisk (i+ind4e) = uow2(i,k,j,ltau)
                  sdisk (i+ind4f) = vow2(i,k,j,ltau)
# endif
# ifdef bioticOCMIP2
                  sdisk (i+ind4c) = diw2(i,k,j,ltau)
                  sdisk (i+ind4d) = alw2(i,k,j,ltau)
                  sdisk (i+ind4e) = pow2(i,k,j,ltau)
                  sdisk (i+ind4f) = dpw2(i,k,j,ltau)
                  sdisk (i+ind4g) = bow2(i,k,j,ltau)
                  sdisk (i+ind4i) = uow2(i,k,j,ltau)
                  sdisk (i+ind4j) = vow2(i,k,j,ltau)
# endif
# ifdef biotic
                  sdisk (i+ind4c) = diw2(i,k,j,ltau)
                  sdisk (i+ind4d) = alw2(i,k,j,ltau)
                  sdisk (i+ind4e) = bnw2(i,k,j,ltau)
                  sdisk (i+ind4f) = bpw2(i,k,j,ltau)
                  sdisk (i+ind4g) = bzw2(i,k,j,ltau)
                  sdisk (i+ind4h) = bdw2(i,k,j,ltau)
#  ifdef bio_varChlN
                  sdisk (i+ind4i) = bcw2(i,k,j,ltau)
                  sdisk (i+ind4j) = uow2(i,k,j,ltau)
                  sdisk (i+ind4k) = vow2(i,k,j,ltau)
#  else
                  sdisk (i+ind4i) = uow2(i,k,j,ltau)
                  sdisk (i+ind4j) = vow2(i,k,j,ltau)
#  endif
# endif

#if !defined abiotic && !defined biotic && !defined bioticOCMIP2
                  sdisk (i+ind4c) = uow2(i,k,j,ltau)
                  sdisk (i+ind4d) = vow2(i,k,j,ltau)
# endif

  600          continue
  700       continue
  800    continue
  900 continue

#endif

#include "fini.h"
      R_FINI_
      return
      end

      subroutine inrec(var,iname,ntsdsk,n,idepth)
#include "top.h"
#include "param.h"
#include "ctmngr.h"
#include "iounit.h"
#include "cccma.h"

      integer  iname,ntsdsk,n,idepth
      integer  i, j, k
      real     var(imt,km,jmt,ntsdsk)
      real     din(imc,jmc)
 
      R_START_
#include "start.h"  /* This contains executable statements */
      call getfld2(icccri,din,4HLABL ,-1,4HLABL,-1,ibuf,maxx,ok)
     
      do 300 k = 1,km
         call getfld2(icccri,din,4HGRID ,-1,iname,-1,ibuf,maxx,ok)
         if (.not. ok)   call xit('inrec', -1)
         do 200 j = 1,jmc
            do 100 i = 1,imc
               var(i,k,j,n) = din(i,j)
  100       continue
            var(imt,k,j,n) = var(2,k,j,n)
  200    continue
  300 continue

#include "fini.h"
      R_FINI_
      return
      end
