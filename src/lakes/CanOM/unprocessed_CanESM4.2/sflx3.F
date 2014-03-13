#include "CPP_I"
#include "CPP_I_ocean"

#if defined coupler_cgcm && !defined coupler_sa
      subroutine sflx3(tlev1,cpl_obea,cpl_obwa,cpl_oufs,cpl_ovfs
c# ifdef solar_penetr
     &                ,cpl_qsol,cpl_sicn,cpl_chl
c# endif
c#ifdef solar_penetr_noice2
     &                ,solicemsk
c#endif
     &                )
#else
c     subroutine sflx3(tlev1)
      subroutine sflx3(tlev1,nupdat)
#endif
#include "top.h"
c
c=======================================================================
 
#include "param.h"
#include "accel.h"
#include "cregin.h"
#include "ctmngr.h"
#include "cvbc.h"
#include "grdvar.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"
#include "srfbcd.h"
#include "switch.h"
#include "coord.h"
#include "cccma.h"
#include "surface.h"
c#ifdef solar_penetr
# if !defined biotic 
# include "solarpenetr.h"
#endif
#ifdef biotic
# include "biosource.h"
# include "bioqsol.h"
# include "carbon_ice.h"
#endif   

c
c     WGL March 24/04 Test variable "nupdat", is equal to 1,
c         implies that new data should be read in
c
      integer nupdat

c Define local variables
c
      real      momentum_factor
      real      fwflux_factor
      real      hflux_factor, salinity_factor


#ifdef coupler_sa
      include "mpif.h"
# include "coupling.h"
# include "taginfo.h"
#endif

#if defined coupler_cgcm && !defined coupler_sa
      REAL, DIMENSION(imc,jmc) ::  cpl_obea,cpl_obwa,cpl_oufs,cpl_ovfs
c# ifdef solar_penetr
     &                            ,cpl_qsol,cpl_sicn,cpl_chl
c# endif
c#ifdef solar_penetr_noice2
     &                            ,solicemsk
c#endif
#endif

c#ifdef solar_penetr
      real qsol(imt,jmt)
c#endif
      
      integer i, j, itrcbt
      real smfui1j, smfui1jm1, smfvi1j, smfvi1jm1, gamdz1, gamdz2

c
      fwflux_factor     = r10  / ocn_ref_density

      hflux_factor      = c100 / rho_cp_o

c *CanESM1 modification to salinity_factor removed by wjm 13aug09*
c     salinity_factor   = ocn_ref_salinity*fwflux_factor
      salinity_factor   = ocn_ref_salinity*r10000

      momentum_factor   = c10000 / ocn_ref_density

            
      R_START_
#include "start.h"  /* This contains executable statements */
c===========================================================
c
c#ifdef solar_penetr_noice2
c
c copy ice mask for solar penetrative heating to solicemskt
c
      do j=1,jmc
       do i=1,imc
         solicemskt(i,j)=solicemsk(i,j)
       enddo
      enddo
c#endif
c
c Read in fluxes
c
#ifdef coupler_cgcm
c -----------------------------------------------------------
c     Read in temperature fluxes

# ifdef coupler_sa
      call Recv_fld(ccctmp,ibuf,coupler,o_obea)
# endif
      
       do 120 j = 1,jmc
           do 115 i=2,imc
# ifdef coupler_sa
               stft(i,j,1) = ccctmp(i,j)
# else
               stft(i,j,1) = cpl_obea(i,j)
c#  ifdef solar_penetr
c#   ifdef solar_penetr_noice2
               sswt(i,j)   = cpl_qsol(i,j)*solicemsk(i,j)
c#   else
c               sswt(i,j)   = cpl_qsol(i,j)
c#   endif
c#  endif
# endif
 115        continue
 120     continue
       
c-----------------------------------------------------------
c     Read in moisture fluxes

# ifdef coupler_sa
         call Recv_fld(ccctmp,ibuf,coupler,o_obwa)
# endif
         
         do 140 j = 1,jmc
             do 135 i=2,imc
# ifdef coupler_sa
               stft(i,j,2) = ccctmp(i,j)
# else
               stft(i,j,2) = cpl_obwa(i,j)
# endif
 135        continue
 140     continue
      
c-----------------------------------------------------------
c    Units conversions
c
c        convert heat flux to temperature flux: 
c        -----------------------------------------------
c        heatflux   : (W/m2) = (J/s/m2)
c        temp. flux = heatflux / rho / cp
c                   = heatflux / rho_cp_o      (J/s/m2)/(J/m**3/C)
c                   =                          (C* m/s)
c                   = heatflux * c100/rho_cp_o (C*cm/s)        
c                   = heatflux * hflux_factor
c                   ==>          hflux_factor = c100/rho_cp_o  
c
c        convert net fresh water flux to salt flux (in model units):
c        ----------------------------------------------------------
c                   *   use ocean reference salinity (o/oo=psu) 
c                   *   use density of seawater      (kg/m3)
c        h2o  flux     (kg/s/m2) 
c        salt flux  = - h2oflux * ocean reference salinity / rho      
c                   = - h2oflux * ocn_ref_salinity * fwflux_factor
c                   = - h2oflux * salinity_factor
c                      (kg/s/m2)*(psu)*(m3/kg)*(100cm/m)*(1msu/1000psu) 
c                   = salt flux in units of (msu*cm/s)
c                   ==> salinity_factor = ocn_ref_salinity*fwflux_factor
c-----------------------------------------------------------------------


      do j=1,jmt
         do i=2,imtm1
            stft(i,j,1) =  stft(i,j,1) * hflux_factor
c# ifdef solar_penetr
            sswt(i,j)   =  sswt(i,j)   * hflux_factor
c# else
c            sswt(i,j)   =  c0
c# endif
            stft(i,j,2) = -stft(i,j,2) * salinity_factor

         enddo ! i
      enddo ! j

c# ifdef solar_penetr

c deal with FICE = 1 - SICN
c
      do j = 1,jmc
         do i=2,imc
            frice(i,j) = 1.0 - cpl_sicn(i,j)
         enddo
         frice(imt,j)   = frice(2,j)
      enddo

c deal with QSOL (as OFSG)
c
      do j = 1,jmc
         do i=2,imc
            qsol(i,j)    = cpl_qsol(i,j)
         enddo
         qsol(imt,j)   = qsol(2,j)
      enddo

c calculate open-ocean irradiance
c
      do j = 1,jmc
         do i=2,imc
c# ifdef solar_penetr_noice2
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

c deal with Chl
c
      do j = 1,jmc
         do i=2,imc
            Chl_clim(i,j)    = cpl_chl(i,j)/1000.0
         enddo
         Chl_clim(imt,j)   = Chl_clim(2,j)
      enddo

c# endif /* solar_penetr */

#else

c# ifdef solar_penetr

c     Read in Fice values

      call getfld2(iuntsflx(3),ccctmp,4HGRID,-1,4HFICE,-1,
     &                ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errFICE',4)

      do 518 j = 1,jmc
 512          do 515 i=1,imc
            frice(i,j) = 1.0 - ccctmp(i,j)
 515             continue

         frice(imt,j)   = frice(2,j)

 518       continue

      itrcbt = ibuf(2)

c
c     Read in Qsol insolation values (in W/m^2)

      call getfld2(iuntsflx(4),ccctmp,4HGRID,-1,4HQSOL,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errQSOL',4)

      do 558 j = 1,jmc
 552          do 555 i=1,imc
            qsol(i,j)    = ccctmp(i,j)
 555             continue
         qsol(imt,j)    = qsol(2,j)
 558       continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_qsol',-5)

c calculate open-ocean irradiance
c
      do j = 1,jmc
         do i=2,imc
c# ifdef solar_penetr_noice2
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

c     Read in Chl values (in mg Chl/m^3, then convert to gChl/m3)

      call getfld2(iuntsflx(5),ccctmp,4HGRID,-1,4HBCH ,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errBCH ',4)

      do 568 j = 1,jmc
 562          do 565 i=1,imc
            Chl_clim(i,j)    = ccctmp(i,j) / 1000.0
 565             continue
         Chl_clim(imt,j)    = Chl_clim(2,j)
 568       continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_chl',-5)

c# endif /* solar_penetr */

c
c     WGL March 24/04 nupdat is a flag added to determine if 
c         new values for relaxation and windstress should
c         be read in.
c 
      if (nupdat.eq.1) then

# if !defined bio_climate_concentrations && !defined bio_climate_emissions

c===========================================================
c     read in values and then convert to values usable for
c     relaxation forcing

c-----------------------------------------------------------
c     Read in available relaxation temperatures

      call getfld2(iuntsflx(1),ccctmp,4HGRID,-1,4HTEMP,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errTEMP',-4)

      do 120 j = 1,jmc
 112     do 115 i=1,imc
            tsrf(i,j,1) = ccctmp(i,j) - 273.16d0
 115     continue
         tsrf(imt,j,1) = tsrf(2,j,1)
 120  continue
         
      itrcbt = ibuf(2)

c-----------------------------------------------------------
c     Read in available relaxation salinities

      call getfld2(iuntsflx(2),ccctmp,4HGRID,-1,4HSALT,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errSALT',-4)

      do 140 j = 1,jmc
 132     do 135 i=1,imc
            tsrf(i,j,2) = ccctmp(i,j) - 0.035d0
 135     continue
         tsrf(imt,j,2) = tsrf(2,j,2)
 140  continue

      if (itrcbt.ne.ibuf(2)) call xit ('errSALT',-5)

# endif  /* NOT bio_climate_concentrations AND NOT bio_climate_emissions */

# if defined bio_climate_concentrations || defined bio_climate_emissions
c===========================================================
c     read in OBEF heat flux (no restoring)
c-----------------------------------------------------------
c

      call getfld2(iuntsflx(1),ccctmp,4HGRID,-1,4HOBEF,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errOBEF',-4)

      do j = 1,jmc
         do i=1,imc
            stft(i,j,1) = ccctmp(i,j)
         enddo
      enddo
      
      itrcbt = ibuf(2) 

c===========================================================
c     read in OBWA freshwater flux (no restoring)
c-----------------------------------------------------------
c

      call getfld2(iuntsflx(2),ccctmp,4HGRID,-1,4HOBWA,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errOBWA',-4)

      do j = 1,jmc
         do i=1,imc
            stft(i,j,2) = ccctmp(i,j)
            
         enddo
      enddo
      
# endif /* bio_climate_concentrations OR bio_climate_emissions */ 


#endif /* coupler_cgcm */

c-----------------------------------------------------------
c     Read in taux windstress
#ifdef coupler_cgcm
# ifdef coupler_sa
         call Recv_fld(ccctmp,ibuf,coupler,o_oufs)
# else
       do 311 j=1,jmc
        do 310 i=1,imc  
           ccctmp(i,j) = cpl_oufs(i,j)
 310    continue
 311   continue 
# endif
#else
      call getfld2(iunmsflx(1),ccctmp,4HGRID,-1,4HOUFS,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errOUFS',-4)
#endif
      
      do 320 j = 1,jmc
 312     do 315 i=1,imc
            wxsrf(i,j) = -1.0 * ccctmp(i,j)
 315     continue
         wxsrf(imt,j) = wxsrf(2,j)
 320  continue
         
#ifndef coupler_cgcm
      if (itrcbt.ne.ibuf(2)) call xit ('errtaux',-5)
#endif


c-----------------------------------------------------------
c     Read in tauy windstress
c
#ifdef coupler_cgcm
# ifdef coupler_sa
         call Recv_fld(ccctmp,ibuf,coupler,o_ovfs)
# else
       do 351 j=1,jmc
        do 350 i=1,imc
         ccctmp(i,j) = cpl_ovfs(i,j)
 350    continue
 351   continue
# endif
#else
      call getfld2(iunmsflx(2),ccctmp,4HGRID,-1,4HOVFS,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errOUFS',-4)
#endif
      
      do 360 j = 1,jmc
 352     do 355 i=1,imc
            wysrf(i,j) = -1.0 * ccctmp(i,j)
 355     continue
         wysrf(imt,j) = wysrf(2,j)
 360  continue
         
#ifndef coupler_cgcm
      if (itrcbt.ne.ibuf(2)) call xit ('errtauy',-5)
#endif

c-----------------------------------------------------------
c   deal with windstress conversion

      do 1000 j=1,jmt
       do 900 i=2,imtm1
c *CanESM1 modification to salinity_factor made default by wjm 13aug09*
         smfu(i,j,1) = wxsrf(i,j) * momentum_factor
         smfu(i,j,2) = wysrf(i,j) * momentum_factor
c         smfu(i,j,1) = wxsrf(i,j) * 10.0
c         smfu(i,j,2) = wysrf(i,j) * 10.0

  900  continue  
 1000 continue

c----------------------------------------------------------------------
c     Velocity flux = windstress / rho , where we assume rho = 1 (g/cm3)
c
c     The velocity fluxes are also needed on the "t-grid" for the
c     "kmix" vertical mixing scheme, because the vertical mixing 
c     coefficients are evaluated on the "t-grid".
c
c     velocity fluxes are computed by averaging the four surrounding
c     "u-grid" points, "t-grid" values at j=jmt are derived from 
c     averages of only two "u-grid" values at j=jmtm1.  values at j=1 
c     are not computed.
c     
c     note: windstress values along the coast (at land points on the 
c     "u-grid") are used to compute the averaged windstress values
c     on the "t-grid".
c----------------------------------------------------------------------
 
#ifdef kmix
 
      do 1100 i=3,imtm1
         do 1090 j=2,jmtm1
            smft(i,j,1) = p25*(smfu(i  ,j  ,1) + smfu(i-1,j  ,1)+
     $                         smfu(i  ,j-1,1) + smfu(i-1,j-1,1))
            smft(i,j,2) = p25*(smfu(i  ,j  ,2) + smfu(i-1,j  ,2)+
     $                         smfu(i  ,j-1,2) + smfu(i-1,j-1,2))
 1090    continue   
         j=jmt
            smft(i,j,1) = p5 *(smfu(i  ,j-1,1) + smfu(i-1,j-1,1))
            smft(i,j,2) = p5 *(smfu(i  ,j-1,2) + smfu(i-1,j-1,2))
 1100 continue
 
c----------------------------------------------------------------------
c     first point in the row
c----------------------------------------------------------------------
 
      do 1200 j=2,jmtm1
# ifdef cyclic
         i=imtm1
         smfui1j   = smfu(i,j  ,1)
         smfui1jm1 = smfu(i,j-1,1)
         smfvi1j   = smfu(i,j  ,2)
         smfvi1jm1 = smfu(i,j-1,2)
# endif
         
         smft(2,j,1) = p25*(smfu(2  ,j  ,1) + smfui1j  +
     $                      smfu(2  ,j-1,1) + smfui1jm1 )
         smft(2,j,2) = p25*(smfu(2  ,j  ,2) + smfvi1j  +
     $                      smfu(2  ,j-1,2) + smfvi1jm1 )
 1200 continue
 
      j=jmt
# ifdef cyclic
      i=imtm1
      smfui1jm1 = smfu(i,j-1,1)
      smfvi1jm1 = smfu(i,j-1,2)
# endif
      smft(2,j,1) = p5 *(smfu(2  ,j-1,1) + smfui1jm1)
      smft(2,j,2) = p5 *(smfu(2  ,j-1,2) + smfvi1jm1)

#endif

#ifndef coupler_cgcm
      endif

c     WGL march 24/04 end of nupdat tested section

# if !defined bio_climate_concentrations && !defined bio_climate_emissions

c----------------------------------------------------------------------
c    deal with relaxation part
c

      gamdz1 = rests1 * dzt(1)
      gamdz2 = rests2 * dzt(1)
 
      do 2000 j=1,jmt
         do 1990 i=2,imtm1
 
c----------------------------------------------------------------------
c           kinematic surface fluxes for temperature and salinity,
c           assuming that rho = 1 g/cm**3, cp = 1 cal/g/degC .
c----------------------------------------------------------------------
 
            stft(i,j,1) = gamdz1 * (tsrf(i,j,1) - tlev1(i,j,1))
            stft(i,j,2) = gamdz2 * (tsrf(i,j,2) - tlev1(i,j,2))
            sswt(i,j)   = c0

 1990    continue
 2000 continue

# endif /* NOT bio_climate_concentrations AND NOT bio_climate_emissions */

# if defined bio_climate_concentrations || defined bio_climate_emissions
c-----------------------------------------------------------
c    Units conversions for OBEF and OBWA
c-----------------------------------------------------------


      do j=1,jmt
         do i=2,imtm1
            stft(i,j,1) =  stft(i,j,1) * hflux_factor
            stft(i,j,2) = -stft(i,j,2) * salinity_factor
            sswt(i,j)   =  c0
         enddo 
      enddo

# endif /* bio_climate_concentrations OR bio_climate_emissions */ 


#endif  /* NOT coupler_cgcm */ 


#include "fini.h"
      R_FINI_
      return
      end
