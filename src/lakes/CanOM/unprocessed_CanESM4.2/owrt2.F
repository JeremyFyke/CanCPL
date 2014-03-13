#include "CPP_I"
#include "CPP_I_ocean"

c
c     WGL Summer 2002 restart output routine (CCCma format)
c
      subroutine owrt2
#include "top.h"

#include "param.h"
#include "cccma.h"
#include "ctmngr.h"
#include "emode.h"
#include "iounit.h"
#include "switch.h"
#include "slabs.h"
#include "cccslab.h"
#include "srfbcd.h"
#include "mpi_ocean.h"
#include "timer.h"

#if defined abiotic || defined biotic || defined bioticOCMIP2
# include "carbon_ph.h"
#endif

c#ifdef solar_penetr   
# if !defined biotic 
#include "solarpenetr.h"    
#endif   

#ifdef biotic
c
# include "carbon_daily.h"
c
# if defined bio_climate_concentrations || defined bio_climate_emissions
      real   ppyear,      ppday,             ppsec
      real    pyear, pmon, pday, phour, pmin, psec
      integer timelabel
# endif
c
#endif


      real slabin(imt,km,nvar)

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


      real datout(imc,jmc)

      integer idata(imt,jmt)
      integer idepth(km)
      integer i, ind1, ind2, ind3a, ind3b, ind3c, ind3d, ind4a
      integer ind4b, ind4c, ind4d, j, k, ktest, ltau, mitt1, mitt2
      integer nt1, nt2

      character*45  tpsib1, tpsib2, tptd1,  tptd2
      character*45  ttemp1, tsalt1, tuvel1, tvvel1
      character*45  ttemp2, tsalt2, tuvel2, tvvel2
      character*45  tlabel
#if defined abiotic || defined biotic || defined bioticOCMIP2
      character*45  tph
#endif

c#ifdef solar_penetr   
# if !defined biotic 
      character*45  tktday 
#endif   

#ifdef biotic
      character*45  tktday, ttsday, tnsday
# if defined bio_boxatm || defined bio_climate_concentrations \
                        || defined bio_climate_emissions
     &,             tapcoday
# endif 
#endif

#ifdef abiotic
      character*45  tdic1, trdc1
      character*45  tdic2, trdc2
#endif
#ifdef bioticOCMIP2
      character*45  tdic1, talk1, tpo41, tdop1, tbo21
      character*45  tdic2, talk2, tpo42, tdop2, tbo22
#endif
#ifdef biotic
      character*45  tdic1, talk1, tbni1, tbph1, tbzo1, tbde1, tbch1
      character*45  tdic2, talk2, tbni2, tbph2, tbzo2, tbde2, tbch2
#endif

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

#if  defined model256x192l40v1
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

#if  defined model256x192l45v1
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
      plabel(31:55) = '                         '
      plabel(56:80) = '                         '

      tpsib1 = '    OCEAN PSIB AT T=TAU-1 (CGS)              '
      tpsib2 = '    OCEAN PSIB AT T=TAU (CGS)                '
      tptd1  = '    OCEAN PTD AT T=TAU-1 (CGS)               '
      tptd2  = '    OCEAN PTD AT T=TAU (CGS)                 '
      ttemp1 = '    OCEAN TEMP AT T=TAU-1 (CGS)              ' 
      ttemp2 = '    OCEAN TEMP AT T=TAU (CGS)                '
      tsalt1 = '    OCEAN SALT ANOM AT T=TAU-1 (CGS)         '  
      tsalt2 = '    OCEAN SALT ANOM AT T=TAU (CGS)           '
      tuvel1 = '    OCEAN ZONAL BAROC VEL AT T=TAU-1 (CGS)   ' 
      tuvel2 = '    OCEAN ZONAL BAROC VEL AT T=TAU (CGS)     '
      tvvel1 = '    OCEAN MERID BAROC VEL AT T=TAU-1 (CGS)   ' 
      tvvel2 = '    OCEAN MERID BAROC VEL AT T=TAU (CGS)     '
#if defined abiotic || defined biotic || defined bioticOCMIP2
      tph    = '    surface pH field PH                      '
#endif
c#ifdef solar_penetr   
# if !defined biotic 
      tktday = '    daily-mean attenuation coefficient (1/cm)' 
#endif   

#ifdef biotic
      tktday = '    daily-mean attenuation coefficient (1/cm)'
      ttsday = '    daily-mean surface temperature (degC)    '
      tnsday = '    daily-mean surface nitrogen (molN/m3)    '
# if defined bio_boxatm || defined bio_climate_concentrations \
                        || defined bio_climate_emissions
      tapcoday = '    daily global mean atm pCO2 (ppmv)        '
# endif
#endif

#ifdef abiotic
      tdic1  = '    OCEAN DIC AT T=TAU-1 (MICROMOLES C/CC)   '
      tdic2  = '    OCEAN DIC AT T=TAU (MICROMOLES C/CC)     '
      trdc1  = '    OCEAN DIC14 AT T=TAU-1 (MICROMOLES C/CC) '
      trdc2  = '    OCEAN DIC14 AT T=TAU (MICROMOLES C/CC)   '
#endif

#ifdef bioticOCMIP2
      tdic1  = '    OCEAN DIC AT T=TAU-1 (MICROMOLES C/CC)   '
      tdic2  = '    OCEAN DIC AT T=TAU (MICROMOLES C/CC)     '
      talk1  = '    OCEAN ALK AT T=TAU-1 (MICROEQUIV/CC)     '
      talk2  = '    OCEAN ALK AT T=TAU (MICROEQUIV/CC)       '
      tpo41  = '    OCEAN PO4 AT T=TAU-1 (MICROMOLES P/CC)   '
      tpo42  = '    OCEAN PO4 AT T=TAU (MICROMOLES P/CC)     '
      tdop1  = '    OCEAN DOP AT T=TAU-1 (MICROMOLES P/CC)   '
      tdop2  = '    OCEAN DOP AT T=TAU (MICROMOLES P/CC)     '
      tbo21  = '    OCEAN BO2 AT T=TAU-1 (MICROMOLES O/CC)   '
      tbo22  = '    OCEAN BO2 AT T=TAU (MICROMOLES O/CC)     '
#endif

#ifdef biotic
      tdic1  = '    OCEAN DIC AT T=TAU-1 (MICROMOLES C/CC)   '
      tdic2  = '    OCEAN DIC AT T=TAU (MICROMOLES C/CC)     '
      talk1  = '    OCEAN ALK AT T=TAU-1 (MICROEQUIV/CC)     '
      talk2  = '    OCEAN ALK AT T=TAU (MICROEQUIV/CC)       '
      tbni1  = '    OCEAN BNI AT T=TAU-1 (MICROMOLES N/CC)   '
      tbni2  = '    OCEAN BNI AT T=TAU (MICROMOLES N/CC)     '
      tbph1  = '    OCEAN BPH AT T=TAU-1 (MICROMOLES N/CC)   '
      tbph2  = '    OCEAN BPH AT T=TAU (MICROMOLES N/CC)     '
      tbzo1  = '    OCEAN BZO AT T=TAU-1 (MICROMOLES N/CC)   '
      tbzo2  = '    OCEAN BZO AT T=TAU (MICROMOLES N/CC)     '
      tbde1  = '    OCEAN BDE AT T=TAU-1 (MICROMOLES N/CC)   '
      tbde2  = '    OCEAN BDE AT T=TAU (MICROMOLES N/CC)     '
      tbch1  = '    OCEAN BCH AT T=TAU-1 (MICROGRAMS Chl/CC) '
      tbch2  = '    OCEAN BCH AT T=TAU (MICROGRAMS Chl/CC)   '
#endif


!     collect all the data on node zero.
      #ifdef using_mpi
      if (nnode > 1) then
        TMR_START(tmrA(iJOIN))
        call join
        TMR_END(tmrA(iJOIN))
      endif
      #endif

      if (mynode .ne. 0) return

c     copy input restart files datadescription file
c     plus ocean model time variables to output restart file.

      call dahead(icccri,icccro)

c     (4) output PSIB related terms
 
      plabel(1:45) = tpsib1
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)
     
      ibuf(1) = 4HGRID
      ibuf(4) = 0
      ibuf(5) = imc
      ibuf(6) = jmc
      ibuf(7) = 0
      ibuf(8) = 1

c---------------------------------------

      do 119 j = 1,jmt
         do 117 i = 1,imc
            datout(i,j) = p(i,j,2) 
  117    continue
  119 continue
 
      ibuf(2) = itt - 1
      ibuf(3) = 4HORPB

      call putfld2(icccro,datout,ibuf,maxx)

c-------------

      plabel(1:45) = tpsib2
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      do 129 j = 1,jmt
         do 127 i = 1,imc
            datout(i,j) = p(i,j,1) 
  127    continue
  129 continue
     
      ibuf(2) = itt
      call putfld2(icccro,datout,ibuf,maxx)

c---------------------------------------------

c     Deal with PTD, if odd, reorder

      mitt1 = mod(itt,2) + 1
      mitt2 = 3 - mitt1
      do 139 j = 1,jmt
         do 137 i = 1,imc
            datout(i,j) = ptd(i,j,mitt1) 
  137    continue
  139 continue
     
      plabel(1:45) = tptd1
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      ibuf(2) = itt-1 
      ibuf(3) = 4HORPD
      call putfld2(icccro,datout,ibuf,maxx)

c-------------

      do 149 j = 1,jmt
         do 147 i = 1,imc
            datout(i,j) = ptd(i,j,mitt2) 
  147    continue
  149 continue
     
      plabel(1:45) = tptd2
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      ibuf(2) = itt 
      call putfld2(icccro,datout,ibuf,maxx)

#if defined abiotic || defined biotic || defined bioticOCMIP2
      plabel(1:45) = tph
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      do j = 1,jmt
         do i = 1,imc
            datout(i,j) = phold(i,j)
         enddo
      enddo

      ibuf(2) = itt
      ibuf(3) = 4H  PH

      call putfld2(icccro,datout,ibuf,maxx)
#endif

c#ifdef solar_penetr   
# if !defined biotic 
 
c surface daily-mean k_t [1/cm] 
c 
      plabel(1:45) = tktday 
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1) 
      call fbufout(icccro,lbuf,10*machine+8,ktest) 
 
      do j = 1,jmt 
         do i = 1,imc 
            datout(i,j) = bkt_pdav(i,j) 
         enddo 
      enddo 
       
      ibuf(2) = itt 
      ibuf(3) = 4HOBKT 
      ibuf(4) = idepth(1) 
       
      call putfld2(icccro,datout,ibuf,maxx) 
       
# endif /* !biotic */ 
c#endif  /* solar_penetr */  



#ifdef biotic

c daily-mean k_t [1/cm]
c
      plabel(1:45) = tktday
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      do k=1,km
         do j = 1,jmt
            do i = 1,imc
               datout(i,j) = bkt_pdav(i,j,k)
            enddo
         enddo

         ibuf(2) = itt
         ibuf(3) = 4HOBKT
         ibuf(4) = idepth(k)

         call putfld2(icccro,datout,ibuf,maxx)

      enddo

c daily-mean temperature [degC]
c
      plabel(1:45) = ttsday
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      do j = 1,jmt
         do i = 1,imc
            datout(i,j) = bts_pdav(i,j)
         enddo
      enddo

      ibuf(2) = itt
      ibuf(3) = 4HOBTS
      ibuf(4) = idepth(1)

      call putfld2(icccro,datout,ibuf,maxx)

c daily-mean nitrogen [molN/m3]
c
      plabel(1:45) = tnsday
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      do j = 1,jmt
         do i = 1,imc
            datout(i,j) = bns_pdav(i,j)
         enddo
      enddo

      ibuf(2) = itt
      ibuf(3) = 4HOBNS
      ibuf(4) = idepth(1)

      call putfld2(icccro,datout,ibuf,maxx)

# ifdef bio_boxatm
c 
c daily pCO2_atm [ppmv]
c
      plabel(1:45) = tapcoday
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      ibuf(2) = itt
      ibuf(3) = 4HAPCO
      ibuf(4) = 0
      ibuf(5) = 1 
      ibuf(6) = 1 

      call putfld2(icccro,bpco2_cdav,ibuf,maxx)
# endif

# if defined bio_climate_concentrations || defined bio_climate_emissions
c 
c daily pCO2_atm [ppmv]
c


c Define time stamp for output files 
c NB this only applies if dtts = 1 day
c
      ppyear = floor(itt/365.0)
      ppday  = floor( ( (itt/365.0)-ppyear)*365.0 )
      if (ppday.eq.0) ppday = 365
      ppsec  = 0

      call ctm2etm(ppyear,ppday,ppsec, 
     $              pyear,pmon,pday,phour,pmin,psec) 

      timelabel = pyear*10000 + pmon*100 + pday 

      plabel(1:45) = tapcoday
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      ibuf(2) = timelabel
      ibuf(3) = 4HAPCO
      ibuf(4) = 0
      ibuf(5) = 1 
      ibuf(6) = 1 

      call putfld2(icccro,bpco2_cdav,ibuf,maxx)

# endif

#endif   /* biotic */



c - move CGS unit slab data into individual 4D records (by variable)
c   and convert units. Though these loops and the ones in outrec could
c   have been combined, it makes it clearer to keep these separate.
c   - we could change these later if we want to save a bit more CPU
c     and memory
c   WGL July 2003  -> we need to change these for carbon as more records
c                     are needed. Possibly go to F90 and pointers?

#ifdef slab_equiv
 
      do 900 ltau = 1, ntsdsk
         do 800 j = 1, jmt
            do 700 k = 1,km
               do 600 i = 1,imt
                  tow2(i,k,j,ltau) = slabda(i,k,1,ltau,j) 
                  sow2(i,k,j,ltau) = slabda(i,k,2,ltau,j)

c
# ifdef abiotic
                  diw2(i,k,j,ltau) = slabda(i,k,3,ltau,j) 
                  drw2(i,k,j,ltau) = slabda(i,k,4,ltau,j) 
                  uow2(i,k,j,ltau) = slabda(i,k,5,ltau,j) 
                  vow2(i,k,j,ltau) = slabda(i,k,6,ltau,j) 
# endif
c
# ifdef bioticOCMIP2
                  diw2(i,k,j,ltau) = slabda(i,k,3,ltau,j) 
                  alw2(i,k,j,ltau) = slabda(i,k,4,ltau,j) 
                  pow2(i,k,j,ltau) = slabda(i,k,5,ltau,j) 
                  dpw2(i,k,j,ltau) = slabda(i,k,6,ltau,j) 
                  bow2(i,k,j,ltau) = slabda(i,k,7,ltau,j) 
                  uow2(i,k,j,ltau) = slabda(i,k,8,ltau,j) 
                  vow2(i,k,j,ltau) = slabda(i,k,9,ltau,j)
# endif
c
# ifdef biotic
                  diw2(i,k,j,ltau) = slabda(i,k,3,ltau,j) 
                  alw2(i,k,j,ltau) = slabda(i,k,4,ltau,j) 
                  bnw2(i,k,j,ltau) = slabda(i,k,5,ltau,j) 
                  bpw2(i,k,j,ltau) = slabda(i,k,6,ltau,j) 
                  bzw2(i,k,j,ltau) = slabda(i,k,7,ltau,j) 
                  bdw2(i,k,j,ltau) = slabda(i,k,8,ltau,j) 
#  ifdef bio_varChlN
                  bcw2(i,k,j,ltau) = slabda(i,k,9,ltau,j) 
                  uow2(i,k,j,ltau) = slabda(i,k,10,ltau,j) 
                  vow2(i,k,j,ltau) = slabda(i,k,11,ltau,j)
#  else
                  uow2(i,k,j,ltau) = slabda(i,k,9,ltau,j) 
                  vow2(i,k,j,ltau) = slabda(i,k,10,ltau,j)
#  endif
# endif

#if !defined abiotic && !defined biotic && !defined bioticOCMIP2
                  uow2(i,k,j,ltau) = slabda(i,k,3,ltau,j) 
                  vow2(i,k,j,ltau) = slabda(i,k,4,ltau,j) 
# endif

  600          continue
  700       continue
  800    continue
  900 continue

#else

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
                  tow2(i,k,j,ltau) = sdisk (i+ind4a)
                  sow2(i,k,j,ltau) = sdisk (i+ind4b)
# ifdef abiotic
                  diw2(i,k,j,ltau) = sdisk (i+ind4c)
                  drw2(i,k,j,ltau) = sdisk (i+ind4d)
                  uow2(i,k,j,ltau) = sdisk (i+ind4e)
                  vow2(i,k,j,ltau) = sdisk (i+ind4f)
# endif
# ifdef bioticOCMIP2
                  diw2(i,k,j,ltau) = sdisk (i+ind4c)
                  alw2(i,k,j,ltau) = sdisk (i+ind4d)
                  pow2(i,k,j,ltau) = sdisk (i+ind4e)
                  dpw2(i,k,j,ltau) = sdisk (i+ind4f)
                  bow2(i,k,j,ltau) = sdisk (i+ind4g)
                  uow2(i,k,j,ltau) = sdisk (i+ind4h)
                  vow2(i,k,j,ltau) = sdisk (i+ind4i)
# endif
# ifdef biotic
                  diw2(i,k,j,ltau) = sdisk (i+ind4c)
                  alw2(i,k,j,ltau) = sdisk (i+ind4d)
                  bnw2(i,k,j,ltau) = sdisk (i+ind4e)
                  bpw2(i,k,j,ltau) = sdisk (i+ind4f)
                  bzw2(i,k,j,ltau) = sdisk (i+ind4g)
                  bdw2(i,k,j,ltau) = sdisk (i+ind4h)
#  ifdef bio_varChlN
                  bcw2(i,k,j,ltau) = sdisk (i+ind4i)
                  uow2(i,k,j,ltau) = sdisk (i+ind4j)
                  vow2(i,k,j,ltau) = sdisk (i+ind4k)
#  else
                  uow2(i,k,j,ltau) = sdisk (i+ind4i)
                  vow2(i,k,j,ltau) = sdisk (i+ind4j)
#  endif
# endif

#if !defined abiotic && !defined biotic && !defined bioticOCMIP2
                  uow2(i,k,j,ltau) = sdisk (i+ind4c)
                  vow2(i,k,j,ltau) = sdisk (i+ind4d)
# endif

  600          continue
  700       continue
  800    continue
  900 continue

#endif

c
c     (6) - output 2D level data by timestep, variable, level.
c           - separate variables by appropriate superlabels.

      nt1 = mod(itt,ntsdsk)   + 1
      nt2 = mod(itt+1,ntsdsk) + 1

      call outrec(itt-1,ttemp1,4HORTE,tow2,ntsdsk,nt1,idepth)
      call outrec(itt  ,ttemp2,4HORTE,tow2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tsalt1,4HORSA,sow2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tsalt2,4HORSA,sow2,ntsdsk,nt2,idepth)
c
#ifdef abiotic
      call outrec(itt-1,tdic1,4HODIC,diw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tdic2,4HODIC,diw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,trdc1,4HORDC,drw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,trdc2,4HORDC,drw2,ntsdsk,nt2,idepth)
#endif
c
#ifdef bioticOCMIP2
      call outrec(itt-1,tdic1,4HODIC,diw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tdic2,4HODIC,diw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,talk1,4HOALK,alw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,talk2,4HOALK,alw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tpo41,4HOPO4,pow2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tpo42,4HOPO4,pow2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tdop1,4HODOP,dpw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tdop2,4HODOP,dpw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tbo21,4HOBO2,bow2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tbo22,4HOBO2,bow2,ntsdsk,nt2,idepth)
#endif
c
#ifdef biotic
      call outrec(itt-1,tdic1,4HODIC,diw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tdic2,4HODIC,diw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,talk1,4HOALK,alw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,talk2,4HOALK,alw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tbni1,4HOBNI,bnw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tbni2,4HOBNI,bnw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tbph1,4HOBPH,bpw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tbph2,4HOBPH,bpw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tbzo1,4HOBZO,bzw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tbzo2,4HOBZO,bzw2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tbde1,4HOBDE,bdw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tbde2,4HOBDE,bdw2,ntsdsk,nt2,idepth)
#  ifdef bio_varChlN
      call outrec(itt-1,tbch1,4HOBCH,bcw2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tbch2,4HOBCH,bcw2,ntsdsk,nt2,idepth)
#  endif
#endif
c
      call outrec(itt-1,tuvel1,4HOR_U,uow2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tuvel2,4HOR_U,uow2,ntsdsk,nt2,idepth)
      call outrec(itt-1,tvvel1,4HOR_V,vow2,ntsdsk,nt1,idepth)
      call outrec(itt  ,tvvel2,4HOR_V,vow2,ntsdsk,nt2,idepth)

      
      if (stdout > 0) then
        write (stdout,*) 'Complete writing restart files at',
     $                 ' itt   = ', itt,
     $                 ' years = ', years
      endif

#include "fini.h"
      R_FINI_
      return
      end

c-----------------------------------------------------------------------

      subroutine outrec(itout,tlabel,iname,var,ntsdsk,n,idepth)
#include "top.h"

#include "param.h"
#include "iounit.h"
#include "cccma.h"

      real      var(imt,km,jmt,ntsdsk)
      integer   idepth(km)
      real      dout(imc,jmc)
      character*45  tlabel
      integer i, iname, itout, j, k, ktest, n, ntsdsk

      R_START_
#include "start.h"  /* This contains executable statements */
      plabel(31:55) = '                         '
      plabel(56:80) = '                         '
      call setlab(lbuf,4HLABL,0,4HLABL,0,10,1,0,1)

      plabel(1:45) = tlabel      
      call fbufout(icccro,lbuf,10*machine+8,ktest)

      ibuf(1) = 4HGRID
      ibuf(2) = itout
      ibuf(3) = iname 
      ibuf(5) = imc
      ibuf(6) = jmc
      ibuf(7) = 0
      ibuf(8) = 1

      do 300 k = 1,km
         ibuf(4) = idepth(k)
         do 200 j = 1,jmc
            do 100 i = 1,imc
               dout(i,j) = var(i,k,j,n)
  100       continue
  200    continue
         call putfld2(icccro,dout,ibuf,maxx)
  300 continue

#include "fini.h"
      R_FINI_
      return
      end
