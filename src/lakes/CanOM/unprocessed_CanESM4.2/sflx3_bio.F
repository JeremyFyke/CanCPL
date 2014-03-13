#include "CPP_I"
#include "CPP_I_ocean"

#ifdef biotic
# if defined coupler_cgcm && !defined coupler_sa
      subroutine sflx3_bio(tlev1,nupdat
     &                    ,cpl_xco2,cpl_xkw,cpl_qsol,cpl_p,cpl_sicn
#  ifdef bio_Fe_mask
     &                    ,nlev,cpl_blfe
#  endif
     &                    )
# else
      subroutine sflx3_bio(tlev1,nupdat)
# endif


#include "top.h"

c----------------------------------------------------------------------
c  Purpose:
c
c       This subroutine calculates the total surface flux of
c
c         I. co2, as a sum of
c
c (1) air-sea gas exchange flux, calculated using 
c     - 1-Fice, xKw and p/p0 data;
c
c (2) virtual flux, calculated using 
c     - the salinity flux computed previously in sflx_stf_restore
c
c        II. alk, as a 
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c       III. bni, as a
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c       IV. bph, as a 
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c        V. bzo, as a 
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c        V. bde, as a 
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c----------------------------------------------------------------------

 
#include "param.h"
c
#include "biotic.h"
#include "bioqsol.h"
#include "carbon_bio_diag_2D.h"
#include "carbon_ph.h"
#ifdef bio_co2_itfull
# include "co2calc.h"
#endif
#include "carbon_ice.h"
# ifdef bio_Fe_mask
#    include "biolfemap.h"
# endif
c
#if defined bio_boxatm || defined bio_climate_concentrations \
                       || defined bio_climate_emissions
# include "carbon_daily.h"
#endif
c
#include "accel.h"
#include "cregin.h"
#include "ctmngr.h"
#include "cvbc.h"
#include "grdvar.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"
#include "cshrbf.h"
#include "srfbcd.h"
#include "switch.h"
#include "coord.h"
#include "cccma.h"
c
#include "surface.h"

#ifdef coupler_sa
      include "mpif.h"
# include "coupling.h"
# include "taginfo.h"
#endif

c
c     WGL March 24/04 Test variable "nupdat", is equal to 1,
c         implies that new data should be read in
c
      integer nupdat


#ifdef coupler_cgcm
      REAL, DIMENSION(imc,jmc), INTENT(in) :: 
     &                         cpl_xco2,cpl_xkw,cpl_qsol,cpl_p,cpl_sicn
#endif

#ifdef bio_Fe_mask
      INTEGER, INTENT(in) :: nlev
      REAL, DIMENSION(imc,jmc,nlev), INTENT(in) :: cpl_blfe
#endif

#ifdef bio_climate_concentrations

      REAL YEARCO2(22),CO2S(22)

      DATA YEARCO2 /0.0,50.0,70.0,80.0,90.0,100.0,
     1            110.0,120.0,130.0,140.0,150.0,
     2            160.0,170.0,180.0,190.0,200.0,
     3            210.0,220.0,230.0,240.0,250.0,
     4            251.0/

# ifdef bio_preindustr

      DATA CO2S  /288.0, 288.0, 288.0,
     1            288.0, 288.0, 288.0,
     2            288.0, 288.0, 288.0,
     3            288.0, 288.0, 288.0,
     4            288.0, 288.0, 288.0,
     5            288.0, 288.0, 288.0,
     6            288.0, 288.0, 288.0,
     7            288.0/

# else

      DATA CO2S  /288.0, 296.0, 302.0,
     1            305.0, 308.0, 311.0,
     2            316.0, 325.0, 337.0,
     3            352.0, 367.0, 386.0,
     4            414.0, 444.0, 481.0,
     5            522.0, 568.0, 620.0,
     6            682.0, 754.0, 836.0,
     7            844.20/

# endif /* bio_preindustr */

      real yearr, yeardif, yearx, co2y
      integer nyear

#endif

#ifdef bio_climate_emissions

c12345678901234567890123456789012345678901234567890123456789012345678901

      real yearco2(162),eco2s(162)

      data yearco2 / 0.0,
     1        1.0,  2.0,  3.0,  4.0,  5.0,  6.0,  7.0,  8.0,  9.0, 10.0,
     2       11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, 
     3       21.0, 22.0, 23.0, 24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0, 
     4       31.0, 32.0, 33.0, 34.0, 35.0, 36.0, 37.0, 38.0, 39.0, 40.0, 
     5       41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0, 
     6       51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0, 
     7       61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0, 
     8       71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0, 78.0, 79.0, 80.0, 
     9       81.0, 82.0, 83.0, 84.0, 85.0, 86.0, 87.0, 88.0, 89.0, 90.0, 
     a       91.0, 92.0, 93.0, 94.0, 95.0, 96.0, 97.0, 98.0, 99.0,100.0, 
     b      101.0,102.0,103.0,104.0,105.0,106.0,107.0,108.0,109.0,110.0,
     c      111.0,112.0,113.0,114.0,115.0,116.0,117.0,118.0,119.0,120.0,
     d      121.0,122.0,123.0,124.0,125.0,126.0,127.0,128.0,129.0,130.0,
     e      131.0,132.0,133.0,134.0,135.0,136.0,137.0,138.0,139.0,140.0,
     f      141.0,142.0,143.0,144.0,145.0,146.0,147.0,148.0,149.0,150.0,
     g      151.0,161.0,171.0,181.0,191.0,201.0,211.0,221.0,231.0,241.0,
     h      251 /

c NB co2 emission are already in PgC/yr
c

# ifdef bio_preindustr

      data eco2s / 0.0,
     1     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     2     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     3     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     4     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     5     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     6     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     7     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     8     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     9     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     a     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     b     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     c     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     d     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     e     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     f     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     g     0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  
     h     0.0 /

# else

      data eco2s / 0.054,
     1     0.054,0.054,0.057,0.059,0.069,0.071,0.076,0.077,0.078,0.083,
     2     0.091,0.095,0.097,0.104,0.112,0.119,0.122,0.130,0.135,0.142,
     3     0.147,0.156,0.173,0.184,0.174,0.188,0.191,0.194,0.196,0.210,
     4     0.236,0.243,0.256,0.272,0.275,0.277,0.281,0.295,0.327,0.327,
     5     0.356,0.372,0.374,0.370,0.383,0.406,0.419,0.440,0.465,0.507,
     6     0.534,0.552,0.566,0.617,0.624,0.663,0.707,0.784,0.750,0.785,
     7     0.819,0.836,0.879,0.943,0.850,0.838,0.901,0.955,0.936,0.806,
     8     0.932,0.803,0.845,0.970,0.963,0.975,0.983,1.062,1.065,1.145,
     9     1.053,0.940,0.847,0.893,0.973,1.027,1.130,1.209,1.142,1.192,
     a     1.299,1.334,1.342,1.391,1.383,1.160,1.238,1.392,1.469,1.419,
     b     1.630,1.767,1.795,1.841,1.865,2.043,2.177,2.270,2.330,2.462,
     c     2.577,2.594,2.700,2.847,3.008,3.145,3.305,3.411,3.589,3.801,
     d     4.076,4.231,4.399,4.635,4.644,4.615,4.883,5.029,5.097,5.389,
     e     5.330,5.164,5.118,5.101,5.281,5.436,5.600,5.731,5.958,6.072,
     f     6.143,6.252,6.121,6.129,6.262,6.402,6.560,6.696,6.656,6.522,
     g     6.672,8.460,11.01,13.53,15.01,16.49,18.49,20.49,22.97,25.94,
     h     28.91 /

# endif /* bio_preindustr */ 


c12345678901234567890123456789012345678901234567890123456789012345678901

      real yearr, yeardif, yearx, co2y, eco2_cdav
      integer nyear

#endif /* bio_climate_emissions */


c Define local arrays
c
      real tsrfC(imt,jmt,ntsrfC), qsol(imt,jmt)

#ifdef bio_phbound_array
      real phbounda(imt,jmt)
#endif

c Define local variables
c23456789012345678901234567890123456789012345678901234567890123456789012
c
 
#if defined bio_boxatm || defined bio_climate_emissions
      real(16) fco2_int_sec
#endif

      integer i, j, k, itrcbt

      real ttt,ttt2,sss,dicc,alkc
#ifdef bio_phbound_array
     $,    phbound
#endif
#ifndef bio_phlohi_fixed
     $,    phlo,phhi
#endif 
     $,    fxice,fxxkw,fxpp0,scco2,kwco2
#if !defined  run_carbon_equil || defined coupler_cgcm
     $,    xco2
#endif
     $,    tk,tk100,tk1002,invtk,dlogtk,is,is2,sqrtis,s2,sqrts
     $,    s15,scl,ff,xh,xl,hSWS,ph,hSWS2
     $,    co2star,csat,dco2star,pco2surfc,dpco2c
#ifdef bio_phlohi_diag
     $,    phitt_offset,phppp
#endif


#ifdef bio_co2_noit
      real k12,k12p,k123p
      real k1,k2,kb,k1p,k2p,k3p,ksi,kw,ks,kf
#endif
#ifdef bio_co2_itfull
      real drtsafe
#ifndef bio_co2_SWS
      external ta_iter_1
#else
      external ta_iter_SWS
#endif
#endif

c===========================================================
c
c Read in fluxes
c

      R_START_
#include "start.h"  /* This contains executable statements */

#ifdef coupler_cgcm

c deal with FICE = 1 - SICN
c
      do j = 1,jmc
         do i=2,imc
            tsrfC(i,j,1) = 1.0 - cpl_sicn(i,j) 
            frice(i,j) = tsrfC(i,j,1)

#ifdef kzein
        write(6,*)'sflx3bio: sicn.. = ',
     $             itt,j,i, cpl_sicn(i,j),
     $             frice(i,j)
        call flush(6)
#endif

         enddo
         tsrfC(imt,j,1) = tsrfC(2,j,1)
         frice(imt,j)   = frice(2,j)
      enddo


c deal with XKW
c
      do j = 1,jmc
         do i=2,imc
            tsrfC(i,j,2) = cpl_xkw(i,j) 
         enddo
         tsrfC(imt,j,2) = tsrfC(2,j,2)
      enddo


c deal with P
c
      do j = 1,jmc
         do i=2,imc
           tsrfC(i,j,3) = cpl_p(i,j)
         enddo
         tsrfC(imt,j,3) = tsrfC(2,j,3)
      enddo


c deal with QSOL (as OFSG, not S)
c
      do j = 1,jmc
         do i=2,imc
           tsrfC(i,j,4) = cpl_qsol(i,j)
            qsol(i,j)    = tsrfC(i,j,4)
         enddo
         tsrfC(imt,j,4) = tsrfC(2,j,4)
         qsol(imt,j)   = qsol(2,j)
      enddo

c calculate open-ocean irradiance
c
      do j = 1,jmc
         do i=2,imc
c# ifdef solar_penetr_noice
c               Snoice(i,j) =  qsol(i,j)
c# elif defined solar_penetr_noice2
               Snoice(i,j) =  qsol(i,j)*frice(i,j)
c# else
c            if (frice(i,j).ne.0.0) then
c               Snoice(i,j) = qsol(i,j) / frice(i,j)
c            else
c               Snoice(i,j) =  0.0
c            endif
c# endif
         enddo
         Snoice(imt,j) = Snoice(    2,j)
         Snoice(  1,j) = Snoice(imtm1,j)
      enddo


#  ifdef bio_Fe_mask

c     Read in Lfe values (use surf values for first 2 levels only 
c     (100m eu zone)
c
      do k = 1,lev_eu
         do j=1,jmc
            do i=1,imc
               blfe(i,j,k) = cpl_blfe(i,j,k)
            enddo
            blfe(imt,j,k) = blfe(2,j,k)
         enddo
      enddo
     

c For now, do not allow Lfemap constraint beyond eu zone
c (100m for lev29 or 120m for lev33)
c
      do j=1,jmt
         do i=1,imt
            do k=lev_eu+1,km
               blfe(i,j,k) = 1.0
            enddo
         enddo
      enddo

#  endif /* bio_Fe_mask */

#else

c
c     WGL March 24/04 nupdat is a flag added to determine if
c         new values for relaxation and windstress should
c         be read in.
c
      if (nupdat.eq.1) then

c
c     Read in Fice values

      call getfld2(iuntsflx(3),ccctmp,4HGRID,-1,4HFICE,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errFICE',4)

      do 518 j = 1,jmc
 512     do 515 i=1,imc
            tsrfC(i,j,1) = 1.0 - ccctmp(i,j)

c save ice values to frice
c
            frice(i,j) = tsrfC(i,j,1)

 515     continue

         tsrfC(imt,j,1) = tsrfC(2,j,1)
         frice(imt,j)   = frice(2,j)

 518  continue
         
      itrcbt = ibuf(2)


c
c     Read in xKw values

      call getfld2(iuntsflx(4),ccctmp,4HGRID,-1,4H XKW,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errXKW',4)

      do 528 j = 1,jmc
 522     do 525 i=1,imc
            tsrfC(i,j,2) = ccctmp(i,j)
 525     continue
         tsrfC(imt,j,2) = tsrfC(2,j,2)
 528  continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_xkw',-5)

c
c     Read in atm Pressure values

      call getfld2(iuntsflx(5),ccctmp,4HGRID,-1,4H   P,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errP',4)

      do 538 j = 1,jmc
 532     do 535 i=1,imc
            tsrfC(i,j,3) = ccctmp(i,j)
 535     continue
         tsrfC(imt,j,3) = tsrfC(2,j,3)
 538  continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_ppo',-5)


c
c     Read in Qsol insolation values (in W/m^2)

      call getfld2(iuntsflx(6),ccctmp,4HGRID,-1,4HQSOL,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errQSOL',4)
      
      do 558 j = 1,jmc
 552     do 555 i=1,imc
            tsrfC(i,j,4) = ccctmp(i,j)
            qsol(i,j)    = tsrfC(i,j,4)
 555     continue
         tsrfC(imt,j,4) = tsrfC(2,j,4)
         qsol(imt,j)    = qsol(2,j)
 558  continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_qsol',-5)

c calculate open-ocean irradiance
c
      do j = 1,jmc
         do i=2,imc
c# ifdef solar_penetr_noice
c               Snoice(i,j) =  qsol(i,j)
c# elif defined solar_penetr_noice2
               Snoice(i,j) =  qsol(i,j)*frice(i,j)
c# else
c            if (frice(i,j).ne.0.0) then
c               Snoice(i,j) = qsol(i,j) / frice(i,j)
c            else
c               Snoice(i,j) =  0.0
c            endif
c# endif
         enddo
         Snoice(imt,j) = Snoice(    2,j)
         Snoice(  1,j) = Snoice(imtm1,j)
      enddo


#  ifdef bio_Fe_mask

c      write(6,*)'iuntsflx(7) = ',iuntsflx(7)


c     Read in Lfe values (use surf values for first 2 levels only 
c     (100m eu zone)
c
      call getfld2(iuntsflx(7),ccctmp,4HGRID,-1,4HBLFE,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errBLFE',4)

      do k = 1,lev_eu
         do j=1,jmc
            do i=1,imc
               blfe(i,j,k) = ccctmp(i,j)
            enddo
            blfe(imt,j,k) = blfe(2,j,k)
         enddo
      enddo

      rewind iuntsflx(7)

c For now, do not allow Lfemap constraint beyond eu zone 
c (100m for lev29 or 120m for lev33)
c
      do j=1,jmt
         do i=1,imt
            do k=lev_eu+1,km
               blfe(i,j,k) = 1.0
            enddo
         enddo
      enddo

#  endif /* bio_Fe_mask */

#  ifdef bio_phbound_array

c      write(6,*)'iuntsflx(8) = ',iuntsflx(8)


c     Read in pH bound values
c
      call getfld2(iuntsflx(8),ccctmp,4HGRID,-1,4HPHBA,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errPHBA',4)

      do j=1,jmt
         do i=1,imt
            phbounda(i,j) = ccctmp(i,j)
         enddo
      enddo

      rewind iuntsflx(8)

#   endif  /* bio_phbound_array */

#endif /* NOT coupler_cgcm */

#ifndef coupler_cgcm
      endif

c     WGL march 24/04 end of nupdat tested section
#endif

# ifdef bio_climate_concentrations

c CO2 CALCULATIONS... MAKE MODEL YEAR 1850 = CALENDAR YEAR 1850 (674885=1*365*1849)
c NBNB itt is not updated yet, so need to add 1
c
      YEARR = FLOAT(itt+1 - 674885)/365.0
      NYEAR = 1
 207  YEARDIF = YEARR - YEARCO2(NYEAR)

c*** find present year and interpolate between tabulated GHG amounts
c
      IF (YEARDIF.GT.0)THEN
         NYEAR = NYEAR + 1
         GOTO 207
      ELSE
         IF (NYEAR .EQ. 1) THEN
            bpco2_cdav = CO2S(1)
         ELSE 
            YEARX = YEARCO2(NYEAR) - YEARCO2(NYEAR - 1)            
            CO2Y  =  CO2S(NYEAR) -  CO2S(NYEAR - 1)
            bpco2_cdav = CO2S(NYEAR) + YEARDIF*CO2Y/YEARX
         ENDIF
         
         fxpco2atm  = bpco2_cdav 
         xco2       = fxpco2atm*permeg
         bpco2_pdav = bpco2_cdav 
         
      ENDIF


# endif

# ifdef bio_climate_emissions

c CO2 CALCULATIONS... MAKE MODEL YEAR 1850 = CALENDAR YEAR 1850 (674885=1*365*1849)
c NBNB itt is not updated yet, so need to add 1
c
      YEARR = FLOAT(itt+1 - 674885)/365.0
      NYEAR = 1
 207  YEARDIF = YEARR - YEARCO2(NYEAR)

c*** find present year and interpolate between tabulated GHG amounts
c (eco2_cdav is in PgC/yr)
c
      IF (YEARDIF.GT.0)THEN
         NYEAR = NYEAR + 1
         GOTO 207
      ELSE
         IF (NYEAR .EQ. 1) THEN
            eco2_cdav = ECO2S(1)
         ELSE 
            YEARX = YEARCO2(NYEAR) - YEARCO2(NYEAR - 1)            
            CO2Y  =  ECO2S(NYEAR) -  ECO2S(NYEAR - 1)
            eco2_cdav = ECO2S(NYEAR) + YEARDIF*CO2Y/YEARX
         ENDIF
                  
      ENDIF

# endif


#  ifdef run_carbon_equil
#   if defined bio_boxatm || defined bio_climate_emissions
c
c Reset fco2_int_sec variable
c
      fco2_int_sec = 0.0

#   endif
#  endif

c23456789012345678901234567890123456789012345678901234567890123456789012

#ifdef openmp

!$OMP PARALLEL DO

!$OMP+ private(i,ttt,ttt2,sss,dicc,alkc)

#ifdef bio_phbound_array
!$OMP+ private(phbound)
#endif

#ifndef bio_phlohi_fixed
!$OMP+ private(phlo,phhi)
#endif 

!$OMP+ private(fxice,fxxkw,fxpp0,scco2,kwco2)

#if !defined run_carbon_equil || defined coupler_cgcm
!$OMP+ private(xco2)
#endif
 
!$OMP+ private(tk,tk100,tk1002,invtk,dlogtk,is,is2,sqrtis,s2,sqrts)
!$OMP+ private(s15,scl,ff,xh,xl,hSWS,ph,hSWS2)
!$OMP+ private(co2star,csat,dco2star,pco2surfc,dpco2c)

#ifdef bio_phlohi_diag
!$OMP+ private(phitt_offset,phppp)
#endif

#if defined bio_boxatm || defined bio_climate_emissions
!$OMP+ reduction(+ : fco2_int_sec)
#endif

#else

c needto add parallelizing stuff hre when mpi

#endif   /* openmp */

      do 2000 j=1,jmt
         do 1990 i=2,imtm1


            if (mskocn(i,j).eq.1) then

c Set up quantities needed in co2calc subroutine (and elsewhere)
c

            ttt    = tlev1(i,j,1)
            ttt2   = ttt*ttt
            sss    = (tlev1(i,j,2) + 0.035)*c1000       ! in psu units now
            dicc   = tlev1(i,j,3)
            alkc   = tlev1(i,j,4)


#ifdef kzph
            if ( (j.eq.43).and.(i.eq.135) ) then
               write(6,*)'itt,T,S,DIC,ALK = ',
     $              itt,ttt,sss,dicc,alkc
               call flush(6)
            endif
#endif


#ifdef bio_phbound_array
            phbound = phbounda(i,j)
#endif

c
#ifdef bio_co2_noit
            phlo = phold(i,j) - phbound
            phhi = phold(i,j) + phbound
#endif

#ifdef bio_co2_itfull
# ifndef bio_phlohi_fixed
            phlo = phold(i,j) - phbound
            phhi = phold(i,j) + phbound
# endif
#endif



c Get values for forcing, interpolated to model timestep 
c
            fxice = tsrfC(i,j,1)
            fxxkw = tsrfC(i,j,2)
            fxpp0 = tsrfC(i,j,3)

#ifdef bio_icesalcheck
            if ((fxice.eq.0.0).or.(sss.lt.0.0)) then
               scco2 = 0.0
               kwco2 = 0.0
               pco2surf(i,j) = 0.0
               dpco2(i,j)    = 0.0
c     
               phold(i,j)    = 0.0
c     
               co2ex(i,j)    = 0.0
               co2tf(i,j)    = 0.0
c     
               co2ep(i,j)    = 0.0                            
               alkep(i,j)    = 0.0
c     
               bniep(i,j)    = 0.0
               bphep(i,j)    = 0.0
               bzoep(i,j)    = 0.0
               bdeep(i,j)    = 0.0
#ifdef bio_varChlN
               bchep(i,j)    = 0.0
#endif
               stft(i,j,3)   = 0.0
               stft(i,j,4)   = 0.0
               stft(i,j,5)   = 0.0
               stft(i,j,6)   = 0.0
               stft(i,j,7)   = 0.0
               stft(i,j,8)   = 0.0
#ifdef bio_varChlN
               stft(i,j,9)   = 0.0
#endif
               goto 2929

            endif

#endif /* bio_icesalcheck */

c Calculate the Schmidt number
c
            scco2  = 2073.1 - 125.62*ttt + 3.6276*ttt2
     &                                  - 0.043219*ttt2*ttt

c Compute kwco2, the piston velocity for co2
c
            kwco2 = fxice*fxxkw*sqroot660/sqrt(scco2)


#ifdef kzph
            if ( (j.eq.43).and.(i.eq.135) ) then
               write(6,*)'itt,1-ice,xkw,p,scco2,kwco2 = ',
     $              itt,fxice,fxxkw,fxpp0,scco2,kwco2
               call flush(6)
            endif
#endif


c Compute quantities needed for air-sea gas exchange fluxes
c
C INPUT
C       fxpp0     = atmospheric pressure in atmospheres (1 atm==1013.25mbar)
C       fxpco2atm = atmospheric mole fraction CO2 in dry air (ppmv) 
c
C       ttt       = temperature (degrees C)
C       sss       = salinity (PSU)
C       dicc      = total inorganic carbon (mol/m^3)
C       alkc      = total alkalinity (eq/m^3) 
C       po4_sref  = inorganic phosphate (mol/m^3)
C       sio2_sref = inorganic silicate (mol/m^3)
C       phlo      = lower limit of pH range
C       phhi      = upper limit of pH range
C
C       Note: arguments dicc, alkc, po4_sref, sio2_sref, and fxpco2atm are 
C             used to initialize variables dic, alk, pt, sit, and xco2.
C
C OUTPUT
c       ph       = pH
c       csat     = CO2*air   (mol/m^3)
C       co2star  = CO2*water (mol/m^3)
C       dco2star = delta CO2 (mol/m^3)
c       pco2surf = oceanic pCO2 (ppmv)
c       dpco2    = Delta pCO2, i.e, pCO2ocn - pCO2atm (ppmv)
C
C IMPORTANT: Some words about units - (JCO, 4/4/1999)
c     - Models carry tracers in mol/m^3 | micromol/cm^3 (on a per volume basis)
c     - Conversely, this routine, which was written by observationalists 
c       (C. Sabine and R. Key), passes input arguments in umol/kg  
c       (i.e., on a per mass basis)
c     - I have changed things slightly so that input arguments are in mol/m^3,
c     - Thus, all input concentrations 
c       should be given in mol/m^3; output arguments "co2star" and "dco2star"  
c       are likewise in mol/m^3.


c       ---------------------------------------------------------------------
C       Change units from the input of mol/m^3 -> mol/kg:
c       (1 mol/m^3)  x (1 m^3/ocn_ref_density kg)
c       where the ocean's mean surface density is 1025.0 kg/m^3
c       Note: mol/kg are actually what the body of this routine uses 
c       for calculations.  
c       ---------------------------------------------------------------------
c
            alk=alkc*permil
            dic=dicc*permil

c       ---------------------------------------------------------------------
C       Change units from uatm to atm. That is, atm is what the body of 
c       this routine uses for calculations.
c       ---------------------------------------------------------------------
c

#  ifndef run_carbon_equil
            xco2=fxpco2atm*permeg
#  endif
#  ifdef coupler_cgcm
c AGCM sends xco2 already in units of ppmv*1.e-6
c
            xco2=cpl_xco2(i,j)

#ifdef kzph
            if ( (j.eq.43).and.(i.eq.135) ) then
               write(6,*)'itt,dic,alk,xco2 = ',
     $              itt,dic,alk,xco2
               call flush(6)
            endif
#endif



#  endif
c
c       ---------------------------------------------------------------------
C
C*************************************************************************
C Calculate all constants needed to convert between various measured
C carbon species. References for each equation are noted in the code. 
c The original version of this
C code was based on the code by Dickson in Version 2 of "Handbook of Methods
C for the Analysis of the Various Parameters of the Carbon Dioxide System
C in Seawater", DOE, 1994 (SOP No. 3, p25-26). 
C
C Derive simple terms used more than once
C
            tk = 273.16 + ttt   ! changed from 273.15 to 273.16 for consistency
            tk100 = tk/100.0
            tk1002=tk100*tk100
            invtk=1.0/tk
            dlogtk=log(tk)
            is=19.924*sss/(1000.-1.005*sss)
            is2=is*is
            sqrtis=sqrt(is)
            s2=sss*sss
            sqrts=sqrt(sss)
            s15=sss**1.5
            scl=sss/1.80655


#ifndef bio_co2_SWS

C------------------------------------------------------------------------
C Calculate concentrations for borate, sulfate, and fluoride
C
C Uppstrom (1974)
            bt = 0.000232 * scl/10.811
C Morris & Riley (1966)
            st = 0.14 * scl/96.062
C Riley (1965)
            ft = 0.000067 * scl/18.9984

C
C f = k0(1-pH2O)*correction term for non-ideality
C
C Weiss & Price (1980, Mar. Chem., 8, 347-359; Eq 13 with table 6 values)
C
            ff = exp(-162.8301 + 218.2968/tk100  +
     &          90.9241*log(tk100) - 1.47696*tk1002 +
     &          sss * (.025695 - .025225*tk100 + 
     &          0.0049867*tk1002))


C k1 = [H][HCO3]/[H2CO3]
C k2 = [H][CO3]/[HCO3]
C
C Millero p.664 (1995) using Mehrbach et al. data on seawater scale 
C
            k1=10**(-1*(3670.7*invtk - 62.008 + 9.7944*dlogtk -
     &          0.0118 * sss + 0.000116*s2))

C
            k2=10**(-1*(1394.7*invtk + 4.777 - 
     &          0.0184*sss + 0.000118*s2))

C k1p = [H][H2PO4]/[H3PO4]
C
C DOE(1994) eq 7.2.20 with footnote using data from Millero (1974)
C
            k1p = exp(-4576.752*invtk + 115.525 - 18.453 * dlogtk +
     &          (-106.736*invtk + 0.69171) * sqrts +
     &          (-0.65643*invtk - 0.01844) * sss)

C k2p = [H][HPO4]/[H2PO4]
C
C DOE(1994) eq 7.2.23 with footnote using data from Millero (1974))
C
            k2p = exp(-8814.715*invtk + 172.0883 - 27.927 * dlogtk +
     &          (-160.340*invtk + 1.3566) * sqrts +
     &          (0.37335*invtk - 0.05778) * sss)

C------------------------------------------------------------------------
C k3p = [H][PO4]/[HPO4]
C
C DOE(1994) eq 7.2.26 with footnote using data from Millero (1974)
C
            k3p = exp(-3070.75*invtk - 18.141 + 
     &          (17.27039*invtk + 2.81197) *
     &          sqrts + (-44.99486*invtk - 0.09984) * sss)

C------------------------------------------------------------------------
C ksi = [H][SiO(OH)3]/[Si(OH)4]
C
C Millero p.671 (1995) using data from Yao and Millero (1995)
C
            ksi = exp(-8904.2*invtk + 117.385 - 19.334 * dlogtk +
     &          (-458.79*invtk + 3.5913) * sqrtis +
     &          (188.74*invtk - 1.5998) * is +
     &          (-12.1652*invtk + 0.07871) * is2 +
     &          log(1.0-0.001005*sss))

C------------------------------------------------------------------------
C kw = [H][OH]
C
C Millero p.670 (1995) using composite data
C
            kw = exp(-13847.26*invtk + 148.9652 - 23.6521 * dlogtk +
     &          (118.67*invtk - 5.977 + 1.0495 * dlogtk) *
     &          sqrts - 0.01615 * sss)

C------------------------------------------------------------------------
C ks = [H][SO4]/[HSO4]
C
C Dickson (1990, J. chem. Thermodynamics 22, 113)
C
            ks=exp(-4276.1*invtk + 141.328 - 23.093*dlogtk +
     &          (-13856*invtk + 324.57 - 47.986*dlogtk) * sqrtis +
     &          (35474*invtk - 771.54 + 114.723*dlogtk) * is -
     &          2698*invtk*is**1.5 + 1776*invtk*is2 +
     &          log(1.0 - 0.001005*sss))

C------------------------------------------------------------------------
C kf = [H][F]/[HF]
C
C Dickson and Riley (1979) -- change pH scale to total
C
            kf=exp(1590.2*invtk - 12.641 + 1.525*sqrtis +
     &          log(1.0 - 0.001005*sss) + 
     &          log(1.0 + (0.1400/96.062)*(scl)/ks))


C kb = [H][BO2]/[HBO2]
C
C Millero p.669 (1995) using data from Dickson (1990)
C
            kb=exp((-8966.90 - 2890.53*sqrts - 77.942*sss +
     &          1.728*s15 - 0.0996*s2)*invtk +
     &          (148.0248 + 137.1942*sqrts + 1.62142*sss) +
     &          (-24.4344 - 25.085*sqrts - 0.2474*sss) *
     &          dlogtk + 0.053105*sqrts*tk)

C*************************************************************************
C
C Calculate [H+] total when DIC and TA are known at T, S and 1 atm.
C
#else

C------------------------------------------------------------------------
C Calculate concentrations for borate, sulfate, and fluoride
C
C Uppstrom (1974)
            bt = 0.000232 * scl/10.811
C Morris & Riley (1966)
            st = 0.14 * scl/96.062
C Riley (1965)
            ft = 0.000067 * scl/18.9984

C
C f = k0(1-pH2O)*correction term for non-ideality
C
C Weiss & Price (1980, Mar. Chem., 8, 347-359; Eq 13 with table 6 values)
C
            ff = exp(-162.8301 + 218.2968/tk100  +
     &          90.9241*log(tk100) - 1.47696*tk1002 +
     &          sss * (.025695 - .025225*tk100 + 
     &          0.0049867*tk1002))


C k1 = [H][HCO3]/[H2CO3]      on hSWS
C k2 = [H][CO3]/[HCO3]        on hSWS
C
C Millero p.664 (1995) using Mehrbach et al. data on seawater scale 
C (Original reference: Dickson and Millero, DSR, 1987)
C
            k1=10**(-1*(3670.7*invtk - 62.008 + 9.7944*dlogtk -
     &          0.0118 * sss + 0.000116*s2))

C
            k2=10**(-1*(1394.7*invtk + 4.777 - 
     &          0.0184*sss + 0.000118*s2))

C k1p = [H][H2PO4]/[H3PO4]    on hSWS
C
C Millero p.670 (1995)
C
            k1p = exp(-4576.752*invtk + 115.540 - 18.453 * dlogtk +
     &          (-106.736*invtk + 0.69171) * sqrts +
     &          (-0.65643*invtk - 0.01844) * sss)

C k2p = [H][HPO4]/[H2PO4]    on hSWS
C
C Millero p.670 (1995)
C
            k2p = exp(-8814.715*invtk + 172.1033 - 27.927 * dlogtk +
     &          (-160.340*invtk + 1.3566) * sqrts +
     &          (0.37335*invtk - 0.05778) * sss)

C------------------------------------------------------------------------
C k3p = [H][PO4]/[HPO4]      on hSWS
C
C Millero p.670 (1995)
C
            k3p = exp(-3070.75*invtk - 18.126 + 
     &          (17.27039*invtk + 2.81197) *
     &          sqrts + (-44.99486*invtk - 0.09984) * sss)

C------------------------------------------------------------------------
C ksi = [H][SiO(OH)3]/[Si(OH)4] on hSWS
C
C Millero p.671 (1995) using data from Yao and Millero (1995)
C change to (mol/ kg soln)
C
            ksi = exp(-8904.2*invtk + 117.400 - 19.334 * dlogtk +
     &          (-458.79*invtk + 3.5913) * sqrtis +
     &          (188.74*invtk - 1.5998) * is +
     &          (-12.1652*invtk + 0.07871) * is2 +
     &          log(1.0-0.001005*sss))

C------------------------------------------------------------------------
C kw = [H][OH]      on hSWS
C
C Millero p.670 (1995) using composite data
C
            kw = exp(-13847.26*invtk + 148.9802 - 23.6521 * dlogtk +
     &          (118.67*invtk - 5.977 + 1.0495 * dlogtk) *
     &          sqrts - 0.01615 * sss)

C------------------------------------------------------------------------
C ks = [H][SO4]/[HSO4] on free H scale
C
C Dickson (1990, J. chem. Thermodynamics 22, 113)
C
            ks=exp(-4276.1*invtk + 141.328 - 23.093*dlogtk +
     &          (-13856*invtk + 324.57 - 47.986*dlogtk) * sqrtis +
     &          (35474*invtk - 771.54 + 114.723*dlogtk) * is -
     &          2698*invtk*is**1.5 + 1776*invtk*is2 +
     &          log(1.0 - 0.001005*sss))

C------------------------------------------------------------------------
C kf = [H][F]/[HF] on free H scale
C
C Dickson and Riley (1979)
C change to (mol/ kg soln)
C
            kf=exp(1590.2*invtk - 12.641 + 1.525*sqrtis +
     &          log(1.0 - 0.001005*sss))



C kb = [H][BO2]/[HBO2]      on hSWS
C
C Dickson p.673 (1990)
C change from htotal to hSWS
C
            kb=exp((-8966.90 - 2890.53*sqrts - 77.942*sss +
     &          1.728*s15 - 0.0996*s2)*invtk +
     &          (148.0248 + 137.1942*sqrts + 1.62142*sss) +
     &          (-24.4344 - 25.085*sqrts - 0.2474*sss) *
     &          dlogtk + 0.053105*sqrts*tk +
     &          log((1+(st/ks)+(ft/kf))/(1+(st/ks))) )



C*************************************************************************
C
C Calculate [H+] SWS when DIC and TA are known at T, S and 1 atm.
C
#endif  /* NO bio_co2_SWS */

#ifdef bio_co2_itfull
C The solution converges to err of xacc. The solution must be within
C the range x1 to x2.
C
C If DIC and TA are known then either a root finding or iterative method
C must be used to calculate htotal. In this case we use the Newton-Raphson
C "safe" method taken from "Numerical Recipes" (function "rtsafe.f" with
C error trapping removed).
C
C As currently set, this procedure iterates about 12 times. The x1 and x2
C values set below will accomodate ANY oceanographic values. If an initial
C guess of the pH is known, then the number of iterations can be reduced to
C about 5 by narrowing the gap between x1 and x2. It is recommended that
C the first few time steps be run with x1 and x2 set as below. After that,
C set x1 and x2 to the previous value of the pH +/- ~0.5. The current
C setting of xacc will result in co2star accurate to 3 significant figures
C (xx.y). Making xacc bigger will result in faster convergence also, but this
C is not recommended (xacc of 10**-9 drops precision to 2 significant figures).
#endif
c
            xh = 10.0**(-phhi)
#ifdef bio_co2_noit
            xh2= xh*xh
            xh3= xh2*xh
#endif
c
            xl = 10.0**(-phlo)
#ifdef bio_co2_noit
            xl2= xl*xl
            xl3= xl2*xl
#endif
c
c
#ifdef bio_co2_noit
            k12 = k1*k2
            k12p = k1p*k2p
            k123p = k12p*k3p
            stks = 1.0 + st/ks
c
c
            ahh = xh3 + k1p*xh2 + k12p*xh + k123p
            bhh = xh2 + k1*xh + k12
c
            all = xl3 + k1p*xl2 + k12p*xl + k123p
            bll = xl2 + k1*xl + k12

c
c
            fnh = k1*xh*dic/bhh +
     &           2.0*dic*k12/bhh +
     &           bt/(1.0 + xh/kb) +
     &           kw/xh +
     &           pt*k12p*xh/ahh +
     &           2.0*pt*k123p/ahh +
     &           sit/(1.0 + xh/ksi) -
     &           xh/stks -
     &           st/(1.0 + ks/xh/stks) -
     &           ft/(1.0 + kf/xh) -
     &           pt*xh3/ahh -
     &           alk
c
            fnl = k1*xl*dic/bll +
     &           2.0*dic*k12/bll +
     &           bt/(1.0 + xl/kb) +
     &           kw/xl +
     &           pt*k12p*xl/all +
     &           2.0*pt*k123p/all +
     &           sit/(1.0 + xl/ksi) -
     &           xl/stks -
     &           st/(1.0 + ks/xl/stks) -
     &           ft/(1.0 + kf/xl) -
     &           pt*xl3/all -
     &           alk

c
            ph = phlo - 
     &       (fnl*(phhi-phlo)/(fnh-fnl+1.e-20*msklnd(i,j)))*mskocn(i,j)
c     
            htotal = 10.0**(-ph)
c
#endif  /* bio_co2_noit */

#ifdef bio_co2_itfull

# ifndef bio_co2_SWS
            htotal = drtsafe(ta_iter_1,xh,xl,xacc)
            ph=-log10(htotal)
# else
            hSWS = drtsafe(ta_iter_SWS,xh,xl,xacc)
            ph=-log10(hSWS)

#ifdef kzph
            if ( (j.eq.43).and.(i.eq.135) ) then
               write(6,*)'itt,xh,xl,hSWS,ph = ',
     $              itt,xh,xl,hSWS,ph
               call flush(6)
            endif
#endif



# endif

#endif


C Calculate [CO2*] as defined in DOE Methods Handbook 1994 Ver.2, 
C ORNL/CDIAC-74, Dickson and Goyet, eds. (Ch 2 p 10, Eq A.49)
C

#ifndef bio_co2_SWS
            htotal2=htotal*htotal
            co2star=dic*htotal2/(htotal2 + k1*htotal + k1*k2)
#else
            hSWS2=hSWS*hSWS
            co2star=dic*hSWS2/(hSWS2 + k1*hSWS + k1*k2)
#endif

            csat=xco2*ff*fxpp0
            dco2star=csat-co2star


c ---------------------------------------------------------------
c      Add two output arguments for storing pCO2surf
c      Note: pCO2surf and dpCO2 are calculated in atm.
c      Convert pco2surf and dpco2 to uatm
c ---------------------------------------------------------------
c     
            pco2surfc = co2star / ff
            dpco2c    = pco2surfc - xco2*fxpp0
 
            pco2surfc = pco2surfc / permeg
            dpco2c    = dpco2c / permeg

C  Convert units 
c      Note: csat, co2star and dco2star are calculated in mol/kg.
c      Thus Convert now from mol/kg -> mol/m^3
c
            csat     = csat / permil
            co2star  = co2star / permil
            dco2star = dco2star / permil

c
            pco2surf(i,j) = pco2surfc
            dpco2(i,j)    = dpco2c
c


#ifdef kzph
            if ( (j.eq.43).and.(i.eq.135) ) then
               write(6,*)'itt,csat,co2st,dco2st,pco2,dpco2= ',
     $              itt,csat,co2star,dco2star,
     $              pco2surfc,dpco2c
               call flush(6)
            endif
#endif



#ifdef bio_phlohi_diag
c NB itt is not updated yet, thus need to add 1 to itt for the correct timestep number
c
            if (first) then
               phitt_offset = itt
               phdg(i,j,1) = ph-phold(i,j)
               phdg(i,j,2) = 1
            else
               phppp = ph-phold(i,j)
               if (abs(phppp).ge.abs(phdg(i,j,1))) then
                  phdg(i,j,1) = phppp 
                  phdg(i,j,2) = (itt + 1) - phitt_offset
               endif
            endif
#endif



            phold(i,j)    = ph

c Compute the gas exchange fluxes [in mol/m^3 * m/s]
c
            co2ex(i,j)    = kwco2*dco2star

#  ifdef run_carbon_equil
#   if defined bio_boxatm || defined bio_climate_emissions

            fco2_int_sec = fco2_int_sec
     $                          + co2ex(i,j) * box_area_t(i,j) * 1.e-4

#   endif
#  endif


c Compute the virtual fluxes [in mol/m^3 * m/s]
c
            co2ep(i,j)    = dic_s_sref*stft(i,j,2)*r100

c total C flux
            co2tf(i,j)    = co2ex(i,j) + co2ep(i,j)

            alkep(i,j)    = alk_s_sref*stft(i,j,2)*r100
c
            bniep(i,j)    = bni_s_sref*stft(i,j,2)*r100
            bphep(i,j)    = bph_s_sref*stft(i,j,2)*r100
            bzoep(i,j)    = bzo_s_sref*stft(i,j,2)*r100
            bdeep(i,j)    = bde_s_sref*stft(i,j,2)*r100
#ifdef bio_varChlN
            bchep(i,j)    = bch_s_sref*stft(i,j,2)*r100
#endif

#ifdef vf_off
            co2ep(i,j)    = 0.0
            alkep(i,j)    = 0.0
            bniep(i,j)    = 0.0
            bphep(i,j)    = 0.0
            bzoep(i,j)    = 0.0
            bdeep(i,j)    = 0.0
# ifdef bio_varChlN
            bchep(i,j)    = 0.0
# endif
#endif


c Finally, assemble total fluxes for dic,alk,bni,bph,bzo, and bde
c
c (these are converted to model units [micromol/cm^3 * cm/s])
c Note that mol/m^3 is the same as micromol/cm^3
c
            stft(i,j,3)   = co2tf(i,j)*c100
            stft(i,j,4)   = alkep(i,j)*c100
            stft(i,j,5)   = bniep(i,j)*c100
            stft(i,j,6)   = bphep(i,j)*c100
            stft(i,j,7)   = bzoep(i,j)*c100
            stft(i,j,8)   = bdeep(i,j)*c100
#ifdef bio_varChlN
            stft(i,j,9)   = bchep(i,j)*c100
#endif

            else    /* i.e. if not an ocean point*/

            pco2surf(i,j) = 0.0
            dpco2(i,j)    = 0.0
c                        
            phold(i,j)    = 0.0
c                        
            co2ex(i,j)    = 0.0
            co2tf(i,j)    = 0.0
c                        
            co2ep(i,j)    = 0.0                            
            alkep(i,j)    = 0.0
c                           
            bniep(i,j)    = 0.0
            bphep(i,j)    = 0.0
            bzoep(i,j)    = 0.0
            bdeep(i,j)    = 0.0
#ifdef bio_varChlN          
            bchep(i,j)    = 0.0
#endif                   
            stft(i,j,3)   = 0.0
            stft(i,j,4)   = 0.0
            stft(i,j,5)   = 0.0
            stft(i,j,6)   = 0.0
            stft(i,j,7)   = 0.0
            stft(i,j,8)   = 0.0
#ifdef bio_varChlN       
            stft(i,j,9)   = 0.0
#endif

            endif     /* if ocean point */

# ifdef bio_icesalcheck
 2929       continue
# endif

 1990    continue     /* i loop */

         pco2surf(1,j)   = pco2surf(imtm1,j)
         pco2surf(imt,j) = pco2surf(2,j)

         dpco2(1,j)    = dpco2(imtm1,j)   
         dpco2(imt,j)  = dpco2(2,j)   

         phold(1,j)    = phold(imtm1,j)   
         phold(imt,j)  = phold(2,j)   

         co2ex(1,j)    = co2ex(imtm1,j)   
         co2ex(imt,j)  = co2ex(2,j)   

         co2ep(1,j)    = co2ep(imtm1,j)                               
         co2ep(imt,j)  = co2ep(2,j)                               

         co2tf(1,j)    = co2tf(imtm1,j)   
         co2tf(imt,j)  = co2tf(2,j)   

         alkep(1,j)    = alkep(imtm1,j)   
         alkep(imt,j)  = alkep(2,j)   

         bniep(1,j)    = bniep(imtm1,j)   
         bniep(imt,j)  = bniep(2,j)   

         bphep(1,j)    = bphep(imtm1,j)   
         bphep(imt,j)  = bphep(2,j)   

         bzoep(1,j)    = bzoep(imtm1,j)   
         bzoep(imt,j)  = bzoep(2,j)   

         bdeep(1,j)    = bdeep(imtm1,j)   
         bdeep(imt,j)  = bdeep(2,j)   

#ifdef bio_varChlN     
         bchep(1,j)    = bchep(imtm1,j)   
         bchep(imt,j)  = bchep(2,j)   
#endif                                

 2000 continue        /* j loop */

#ifdef openmp
!$OMP END PARALLEL DO
#else

ac need to add parallelizing stuff here when mpi

#endif    /* openmp */

#  ifdef run_carbon_equil 
#   ifdef bio_boxatm

c negative sign because fco2_int_sec is positive when loss from atm.
c
c 2.124 PgC / 12g/mol <-> 1 ppmv pCO2 ==> factor = 1 / (2.124e15/12)
c
      bpco2_cdav = bpco2_pdav - fco2_int_sec  * 86400.0
     $                                             * 5.649717514e-15

c update fxpco2atm and xco2 for next day
c
      fxpco2atm  = bpco2_cdav 
      xco2       = fxpco2atm*permeg  
      
c update bpco2_pdav for next day
c
      bpco2_pdav = bpco2_cdav

#   endif


#   ifdef bio_climate_emissions
      
      bpco2_cdav = bpco2_pdav +
     $          (eco2_cdav/365.0) * (5.649717514/12) - 
     $     (fco2_int_sec*86400.0) * 5.649717514e-15 
 
c update fxpco2atm and xco2 for next day 
c 
      fxpco2atm  = bpco2_cdav  
      xco2       = fxpco2atm*permeg   
       
c update bpco2_pdav for next day 
c 
      bpco2_pdav = bpco2_cdav 

#   endif 

#  endif /* run_carbon_equil */
  
#include "fini.h"
      R_FINI_
      return
      end

#endif  /* biotic */


#ifdef bio_co2_itfull
c
      REAL FUNCTION DRTSAFE(FUNCD,X1,X2,XACC)
C
C       File taken from Numerical Recipes. Modified  R.M.Key 4/94
C

c Maximum number of iterations
c

#ifdef bio_kha
      maxit = 15
#else
      maxit = 10
#endif

c Get values for TA and dTA/dhtotal at htotal for phhi and phlo
c
      CALL FUNCD(X1,FL,DF)
      CALL FUNCD(X2,FH,DF)

c Orient the search so that TA(XL) < 0
c
      IF(FL .LT. 0.0) THEN
        XL=X1
        XH=X2
      ELSE
        XH=X1
        XL=X2
        SWAP=FL
        FL=FH
        FH=SWAP
      END IF

c Set drtsafe to middle of interval bounded by htotal(phlo) and htotal(phhi)
c
      DRTSAFE=.5*(X1+X2)
      DXOLD=ABS(X2-X1)
      DX=DXOLD

c Get values for TA and dTA/dhtotal for drtsafe
c
      CALL FUNCD(DRTSAFE,F,DF)

c Do the iterations
c
      DO 100, J=1,MAXIT
         IF(((DRTSAFE-XH)*DF-F)*((DRTSAFE-XL)*DF-F) .GE. 0.0 .OR.
     &        ABS(2.0*F) .GT. ABS(DXOLD*DF)) THEN
            DXOLD=DX
            DX=0.5*(XH-XL)
            DRTSAFE=XL+DX
            IF(XL .EQ. DRTSAFE)RETURN
         ELSE
            DXOLD=DX
            DX=F/DF
            TEMP=DRTSAFE
            DRTSAFE=DRTSAFE-DX
            IF(TEMP .EQ. DRTSAFE)RETURN
         END IF
         IF(ABS(DX) .LT. XACC)RETURN
         CALL FUNCD(DRTSAFE,F,DF)
         IF(F .LT. 0.0) THEN
            XL=DRTSAFE
            FL=F
         ELSE
            XH=DRTSAFE
            FH=F
         END IF
 100       CONTINUE
           RETURN
      END

#endif

#ifdef bio_co2_itfull

# ifndef bio_co2_SWS

      subroutine ta_iter_1(x,fn,df)

#include "param.h"
c
#include "biotic.h"
c
#include "co2calc.h"
c

      real k12,k12p,k123p
C
C This routine expresses TA as a function of DIC, htotal and constants.
C It also calculates the derivative of this function with respect to
C htotal. It is used in the iterative solution for htotal. In the call
C "x" is the input value for htotal, "fn" is the calculated value for TA
C and "df" is the value for dTA/dhtotal
C
      x2=x*x
      x3=x2*x
      k12 = k1*k2
      k12p = k1p*k2p
      k123p = k12p*k3p
      c = 1.0 + st/ks
      a = x3 + k1p*x2 + k12p*x + k123p
      a2=a*a
      da = 3.0*x2 + 2.0*k1p*x + k12p
      b = x2 + k1*x + k12
      b2=b*b
      db = 2.0*x + k1
C
C       fn = hco3+co3+borate+oh+hpo4+2*po4+silicate+hfree+hso4+hf+h3po4-alk
C
      fn = k1*x*dic/b +
     &       2.0*dic*k12/b +
     &       bt/(1.0 + x/kb) +
     &       kw/x +
     &       pt*k12p*x/a +
     &       2.0*pt*k123p/a +
     &       sit/(1.0 + x/ksi) -
     &       x/c -
     &       st/(1.0 + ks/x/c) -
     &       ft/(1.0 + kf/x) -
     &       pt*x3/a -
     &       alk
C
C       df = dfn/dx
C
      df = ((k1*dic*b) - k1*x*dic*db)/b2 -
     &       2.0*dic*k12*db/b2 -
     &       bt/kb/(1.0+x/kb)**2. -
     &       kw/x2 +
     &       (pt*k12p*(a - x*da))/a2 -
     &       2.0*pt*k123p*da/a2 -
     &       sit/ksi/(1.0+x/ksi)**2. -
     &       1.0/c -
     &       st*(1.0 + ks/x/c)**(-2.0)*(ks*c/x2) -
     &       ft*(1.0 + kf/x)**(-2.0)*kf/x2 -
     &       pt*x2*(3.0*a-x*da)/a2

      return
      end


# else

      subroutine ta_iter_SWS(x,fn,df)

#include "param.h"
c
#include "biotic.h"
c
#include "co2calc.h"
c

      real k12,k12p,k123p
C
C This routine expresses TA as a function of DIC, htotal and constants.
C It also calculates the derivative of this function with respect to
C htotal. It is used in the iterative solution for htotal. In the call
C "x" is the input value for htotal, "fn" is the calculated value for TA
C and "df" is the value for dTA/dhtotal
C
      x2=x*x
      x3=x2*x
      k12 = k1*k2
      k12p = k1p*k2p
      k123p = k12p*k3p
      c = 1.0 + st/ks + ft/kf
      a = x3 + k1p*x2 + k12p*x + k123p
      a2=a*a
      da = 3.0*x2 + 2.0*k1p*x + k12p
      b = x2 + k1*x + k12
      b2=b*b
      db = 2.0*x + k1
C
C       fn = hco3+co3+borate+oh+hpo4+2*po4+silicate+hfree+hso4+hf+h3po4-alk
C
      fn = k1*x*dic/b +
     &       2.0*dic*k12/b +
     &       bt/(1.0 + x/kb) +
     &       kw/x +
     &       pt*k12p*x/a +
     &       2.0*pt*k123p/a +
     &       sit/(1.0 + x/ksi) -
     &       x/c -
     &       st/(1.0 + ks/(x/c)) -
     &       ft/(1.0 + kf/(x/c)) -
     &       pt*x3/a -
     &       alk
C
C       df = dfn/dx
C
      df = ((k1*dic*b) - k1*x*dic*db)/b2 -
     &       2.0*dic*k12*db/b2 -
     &       bt/kb/(1.0+x/kb)**2. -
     &       kw/x2 +
     &       (pt*k12p*(a - x*da))/a2 -
     &       2.0*pt*k123p*da/a2 -
     &       sit/ksi/(1.0+x/ksi)**2. -
     &       1.0/c -
     &       st*(1.0 + ks/(x/c))**(-2.0)*(ks*c/x2) -
     &       ft*(1.0 + kf/(x/c))**(-2.0)*(kf*c/x2) -
     &       pt*x2*(3.0*a-x*da)/a2

      return
      end

# endif   /* NO bio_co2_SWS */

#endif  /* bio_co2_itfull */

      return
      end
