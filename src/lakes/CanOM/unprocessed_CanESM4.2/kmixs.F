#include "CPP_I"
#include "CPP_I_ocean"
      subroutine kppmix(LRI   , LDD   ,
     $                  zgrid , hwide , kmtj  , Shsq   , dVsq  , 
     $                  ustar , Bo    , Bosol , alphaDT, betaDS,
c#ifdef solar_penetr   
# ifdef bio_cmoc_chl_solar_heating
     $                  Chl_cmoc_kg,
#else
     $                  Chl_clim_kg,
#endif
c#endif   
     $                  dbloc , Ritop , Coriol, 
     $                  visc  , difs  , dift  , ghats  , hbl 
c1d  $                                                 , kbl 
     $                                                      ) 
#include "top.h"
c
c-----------------------------------------------------------------------
c
c     Main driver subroutine for kpp vertical mixing scheme and 
c     interface to greater ocean model
c
c     Note: for 1d code, all "c1d" lines must be included
c
c     written  by: bill large,    june  6, 1994
c     modified by: jan morzel,    june 30, 1994
c                  bill large,  august 11, 1994
c                  bill large, january 25, 1995 : "dVsq" and 1d code
c
c-----------------------------------------------------------------------
c     
#include "param.h"
c#ifdef solar_penetr  
# if !defined biotic 
#include "solarpenetr.h"  
#endif 
c#endif  /* solar_penetr */ 
#ifdef biotic
# include "biosource.h"
#endif   
c
c1d   include 'parameter.inc'
c1d   parameter (km = NZ, kmp1 = nzp1, imt = NX*NY)
c
      integer, parameter :: mdiff = 3  ! number of diffusivities for local arrays
c
c input
      real zgrid(imt,0:kmp1) ! vertical grid (<= 0)            (m)
      real hwide(imt,0:kmp1) ! layer thicknesses               (m)
      integer kmtj(imt)      ! number of vertical layers on this row
      real Shsq(imt,km)      ! (local velocity shear)^2        (m/s)^2
      real dVsq(imt,km)      ! (velocity shear re sfc)^2       (m/s)^2
      real ustar(imt)        ! surface friction velocity       (m/s)
      real Bo(imt)           ! surface turbulent buoy. forcing (m^2/s^3)
      real Bosol(imt)        ! radiative buoyancy forcing      (m^2/s^3)
c#ifdef solar_penetr  
# ifdef bio_cmoc_chl_solar_heating
      real Chl_cmoc_kg(imt,km)! cmoc model chlorophyll         (mks)
#else
      real Chl_clim_kg(imt)  ! climatological chlorophyll      (mks)
#endif
c#endif   
      real alphaDT(imt,km)   ! alpha * DT  across interfaces   (kg/m^3)
      real betaDS(imt,km)    ! beta  * DS  across interfaces   (kg/m^3)
      real dbloc(imt,km)     ! local delta buoyancy            (m/s^2)
c                              across interfaces
      real Ritop(imt,km)     ! numerator of bulk Richardson 
c                              Number:                         (m/s)^2
c          Ritop = (-z - -zref)* delta buoyancy w/ respect to sfc
      real Coriol            ! Coriolis parameter              (1/s)
      logical LRI, LDD       ! mixing process switches
c
c output
      real visc(imt,0:kmp1)  ! vertical viscosity coefficient  (m^2/s)
      real difs(imt,0:kmp1)  ! vertical scalar diffusivity     (m^2/s)
      real dift(imt,0:kmp1)  ! vertical temperature diffusivity(m^2/s)
      real ghats(imt,km)     ! nonlocal transport              (s/m^2)
      real hbl(imt)          ! boundary layer depth (m)
c
c local
      real bfsfc(imt)        ! surface buoyancy forcing        (m^2/s^3)
      real ws(imt)           ! momentum velocity scale
      real wm(imt)           ! scalar   velocity scale 
      real caseA(imt)        ! = 1 in case A; =0 in case B
      real stable(imt)       ! = 1 in stable forcing; =0 in unstable
      real dkm1(imt,mdiff)   ! boundary layer difs at kbl-1 level
      real gat1(imt,mdiff)   ! shape function at sigma=1
      real dat1(imt,mdiff)   ! derivative of shape function at sigma=1
      real blmc(imt,km,mdiff)! boundary layer mixing coefficients
      real sigma(imt)        ! normalized depth (d / hbl)
      real Rib(imt,2)        ! bulk Richardson number
c1d                            output for 1d code:
      integer kbl(imt)       ! index of first grid level below hbl
      integer ki, i

      R_START_
#include "start.h"  /* This contains executable statements */

c
c zero the mixing coefficients 
c
      do 100 ki=0,km
         do 90 i =1,imt
            visc(i,ki) = 0.0
            difs(i,ki) = 0.0
            dift(i,ki) = 0.0
 90      continue
 100  continue
c
c-----------------------------------------------------------------------
c compute interior mixing coefficients everywhere, due to constant 
c internal wave activity, static instability, and local shear 
c instability.
c-----------------------------------------------------------------------
c
      call ri_iwmix ( km  , kmp1 , imt   , LRI ,
     $                Shsq, dbloc, zgrid ,
     $                visc, difs , dift  )
c
c-----------------------------------------------------------------------
c add double diffusion if desired
c-----------------------------------------------------------------------
c
      if (LDD) call ddmix    ( km  , kmp1 , imt   ,
     $                         alphaDT    , betaDS,
     &                         visc, difs , dift  )

c
c-----------------------------------------------------------------------
c set seafloor values to zero and fill extra "kmp1" coefficients 
c for blmix
c-----------------------------------------------------------------------
c
      do 200 i = 1,imt
         visc(i,kmtj(i)  ) = 0.0
         difs(i,kmtj(i)  ) = 0.0
         dift(i,kmtj(i)  ) = 0.0
         visc(i,kmtj(i)+1) = visc(i,kmtj(i))
         visc(i,kmp1     ) = visc(i,kmtj(i))
         difs(i,kmtj(i)+1) = difs(i,kmtj(i))
         difs(i,kmp1     ) = difs(i,kmtj(i))
         dift(i,kmtj(i)+1) = dift(i,kmtj(i))
         dift(i,kmp1     ) = dift(i,kmtj(i))
 200  continue

c 
c-----------------------------------------------------------------------
c compute boundary layer mixing coefficients:
c
c diagnose the new boundary layer depth
c-----------------------------------------------------------------------
c
      call bldepth (km   , kmp1 , imt   , zgrid, hwide, kmtj  , dVsq  ,
     $              dbloc, Ritop, ustar , Bo   , Bosol, Coriol, 
c#ifdef solar_penetr   
# ifdef bio_cmoc_chl_solar_heating
     $              Chl_cmoc_kg, a_par, bk_w, bk_chl,
#else
     $              Chl_clim_kg, a_par, bk_w, bk_chl,
#endif
c#endif   
     $              hbl  , bfsfc, stable, caseA, kbl  ,
     $              Rib  , sigma, wm    , ws   )
c 
c-----------------------------------------------------------------------
c compute boundary layer diffusivities
c-----------------------------------------------------------------------
c
      call blmix    (km   , kmp1 , imt  , mdiff , zgrid, hwide , 
     $               ustar, bfsfc, hbl  , stable, caseA, 
     $               visc , difs , dift , kbl   , 
     $               gat1 , dat1 , dkm1 , blmc  , ghats, 
     $               sigma, wm   , ws   )
c 
c-----------------------------------------------------------------------
c enhance diffusivity at interface kbl - 1
c-----------------------------------------------------------------------
c
      call enhance  (km   , kmp1 , imt  , mdiff , dkm1 , visc  ,
     $               difs , dift , hbl  , kbl   , zgrid, caseA ,
     $               blmc ,ghats )
c 
c-----------------------------------------------------------------------
c combine interior and boundary layer coefficients and nonlocal term
c-----------------------------------------------------------------------
c
      do 300 ki= 1,km
         do 290 i = 1,imt
            if(ki.lt.kbl(i)) then
               visc(i,ki)=blmc(i,ki,1)
               difs(i,ki)=blmc(i,ki,2)
               dift(i,ki)=blmc(i,ki,3)
            else
               ghats(i,ki)=0.
            endif
 290     continue   
 300  continue


#include "fini.h"
      R_FINI_
      return
      end

c *********************************************************************

      subroutine  bldepth (
     $               km   , kmp1 , imt   , zgrid, hwide, kmtj  , dVsq  ,
     $               dbloc, Ritop, ustar , Bo   , Bosol, Coriol, 
c#ifdef solar_penetr   
# ifdef bio_cmoc_chl_solar_heating
     $              Chl_cmoc_kg, a_par, bk_w, bk_chl,
#else
     $              Chl_clim_kg, a_par, bk_w, bk_chl,
#endif
c#endif   
     $               hbl  , bfsfc, stable, caseA, kbl  ,
     $               Rib  , sigma, wm    , ws   )

#ifdef kmix
#include "top.h"
 
c
c     the oceanic planetray boundary layer depth, hbl, is determined as
c     the shallowest depth where the bulk richardson number is
c     equal to the critical value, Ricr.
c
c     bulk richardson numbers are evaluated by computing velocity and
c     buoyancy differences between values at zgrid(kl) < 0 and surface
c     reference values.
c     in this configuration, the reference values are equal to the
c     values in the surface layer.  
c     when using a very fine vertical grid, these values should be 
c     computed as the vertical average of velocity and buoyancy from 
c     the surface down to epsilon*zgrid(kl).
c
c     when the bulk richardson number at k exceeds Ricr, hbl is
c     linearly interpolated between grid levels zgrid(k) and zgrid(k-1).
c
c     The water column and the surface forcing are diagnosed for 
c     stable/ustable forcing conditions, and where hbl is relative 
c     to grid points (caseA), so that conditional branches can be 
c     avoided in later subroutines.
c
# include "kmixcom.h"

c  model  
      integer km,kmp1        ! number of vertical levels
      integer imt            ! number of horizontal grid points
      real zgrid(imt,0:kmp1) ! vertical grid (<= 0)            (m)
      real hwide(imt,0:kmp1) ! layer thicknesses               (m)
c
c  input
      real dVsq(imt,km)    ! (velocity shear re sfc)^2         (m/s)^2
      real dbloc(imt,km)   ! local delta buoyancy              (m/s^2)
      real Ritop(imt,km)   ! numerator of bulk Richardson Number
c                            =(z-zref)*dbsfc, where dbsfc=delta 
c                            buoyancy with respect to surface  (m/s)^2
      real ustar(imt)      ! surface friction velocity         (m/s)
      real Bo(imt)         ! surface turbulent buoyancy forcing(m^2/s^3)
      real Bosol(imt)      ! radiative buoyancy forcing        (m^2/s^3)
c#ifdef solar_penetr  
# ifdef bio_cmoc_chl_solar_heating
      real Chl_cmoc_kg(imt,km)! cmoc model chlorophyll         (mks)
      real sarg               ! partial level argument for solar absorption
      integer kk,kl1
#else
      real Chl_clim_kg(imt)  ! climatological chlorophyll      (mks)
#endif
      real a_par, bk_w, bk_chl ! solar penetration params      (mks)
c#endif   
      real Coriol          ! Coriolis parameter                (1/s)
      integer kmtj(imt)    ! number of vertical layers
c
c  output
      real hbl(imt)        ! boundary layer depth              (m)
      real bfsfc(imt)      ! Bo+radiation absorbed to d=hbf*hbl(m^2/s^3)
      real stable(imt)     ! =1 in stable forcing; =0 unstable
      real caseA(imt)      ! =1 in case A, =0 in case B 
      integer kbl(imt)     ! index of first grid level below hbl 
c 
c  local
      real Rib(imt,2)      ! Bulk Richardson number
      real sigma(imt)      ! normalized depth (d/hbl)
      real wm(imt),ws(imt) ! turbulent velocity scales         (m/s)
      integer i, ka, kl, ksave, ku
      real bvsq, vtsq
c# ifdef solar_penetr
      real swfrac          ! fraction of incidint SW that penetrated below given depth
      real sfrac,zb        ! factor multiplying depth zb in swfrac calc
c# endif
c
c
c find bulk Richardson number at every grid level until > Ricr
c
c note: the reference depth is -epsilon/2.*zgrid(i,k), but the reference
c       u,v,t,s values are simply the surface layer values,
c       and not the averaged values from 0 to 2*ref.depth,
c       which is necessary for very fine grids(top layer < 2m thickness)
c note: max values when Ricr never satisfied are
c       kbl(i)=kmtj(i) and hbl(i)=-zgrid(i,kmtj(i))
c
      R_START_
#include "start.h"  /* This contains executable statements */
c
c     indices for array Rib(i,k), the bulk Richardson number.
c
      ka = 1
      ku = 2
c
c     initialize hbl and kbl to bottomed out values
c
      do 100 i = 1,imt
         Rib(i,ka) = 0.0
         kbl(i)    = MAX(kmtj(i),1)
         hbl(i)    = -zgrid(i,kbl(i))
 100  continue

      do 200 kl = 2,km
c
c        compute bfsfc = sw fraction at hbf * zgrid
c

         do 190 i = 1,imt
c
c           use caseA as temporary array
c
            caseA(i)  = -zgrid(i,kl)
c
c           compute bfsfc= Bo + radiative contribution down to hbf * hbl
c
c# ifdef solar_penetr
            zb=-hbf*zgrid(1,kl)
            if(zb.gt.200.)then
            swfrac=0.
            else
# ifdef bio_cmoc_chl_solar_heating
            sarg=0.
            do kk=1,kl-1
             sarg = sarg + (bk_w + bk_chl*Chl_cmoc_kg(i,kk))*hwide(1,kk)
            enddo
            sarg =sarg+(bk_w + bk_chl*Chl_cmoc_kg(i,kl))*0.5*hwide(1,kl)
            swfrac= a_par*exp(-sarg)
#else
            swfrac= a_par*exp(-(bk_w + bk_chl*Chl_clim_kg(i))*zb)
#endif
            endif

c#  endif
c# endif
            bfsfc(i)  = Bo(i) 
c# ifdef solar_penetr
     $                  + Bosol(i) * (1. - swfrac)
c# endif
            stable(i) = 0.5 + SIGN( 0.5, bfsfc(i) )
            sigma(i)  = stable(i) * 1. + (1.-stable(i)) * epsilon

  190    continue

c-----------------------------------------------------------------------
c        compute velocity scales at sigma, for hbl= caseA = -zgrid(i,kl)
c-----------------------------------------------------------------------

         call wscale(imt, sigma, caseA, ustar, bfsfc,   wm, ws)

         do 180 i = 1,imt
c
c-----------------------------------------------------------------------
c           compute the turbulent shear contribution to Rib
c-----------------------------------------------------------------------
c
            bvsq =0.5*
     $            ( dbloc(i,kl-1) / (zgrid(i,kl-1)-zgrid(i,kl  ))+
     $              dbloc(i,kl  ) / (zgrid(i,kl  )-zgrid(i,kl+1)) )
            Vtsq = - zgrid(i,kl) * ws(i) * sqrt(abs(bvsq)) * Vtc
c 
c           compute bulk Richardson number at new level, dunder
c           note: Ritop needs to be zero on land and ocean bottom
c           points so that the following if statement gets triggered
c           correctly. otherwise, hbl might get set to (big) negative
c           values, that might exceed the limit for the "exp" function
c           in "swfrac"
c
            Rib(i,ku) = Ritop(i,kl) / (dVsq(i,kl)+Vtsq+epsl)
            if((kbl(i).eq.kmtj(i)).and.(Rib(i,ku).gt.Ricr)) then
c
c              linearly interpolate to find hbl where Rib = Ricr
c
               hbl(i) = -zgrid(i,kl-1) + (zgrid(i,kl-1)-zgrid(i,kl)) *
     $                  (Ricr - Rib(i,ka)) / (Rib(i,ku)-Rib(i,ka))
               kbl(i) = kl
            endif
 180     continue

         ksave = ka
         ka    = ku
         ku    = ksave

 200  continue
c
c-----------------------------------------------------------------------
c find stability and buoyancy forcing for boundary layer
c-----------------------------------------------------------------------

      do 300 i = 1,imt
c# ifdef solar_penetr
            zb=hbl(i)
# ifdef bio_cmoc_chl_solar_heating
            sarg=0.
#endif
            if(zb.gt.200.)then
            swfrac=0.
            else
# ifdef bio_cmoc_chl_solar_heating
            kl1=1
            do kl = 1,km
              if(zb.ge.-zgrid(1,kl)+0.5*hwide(1,kl))then
              sarg = sarg + (bk_w + bk_chl*
     $                  Chl_cmoc_kg(i,kl))*hwide(1,kl)
              kl1=kl+1
              endif
            enddo
            sarg = sarg + (bk_w + bk_chl*
     $          Chl_cmoc_kg(i,kl1))*(zb - 
     $                 (-zgrid(1,kl1)-0.5*hwide(1,kl1)) )
            swfrac= a_par*exp(-sarg)
#else
            swfrac= a_par*exp(-(bk_w + bk_chl*Chl_clim_kg(i))*zb)
#endif
            endif

         bfsfc(i)  = Bo(i) 
     $               + Bosol(i) * (1. - swfrac)
         stable(i) = 0.5 + SIGN( 0.5, bfsfc(i) )
         bfsfc(i)  = bfsfc(i) + stable(i) * epsl !ensures bfsfc never=0
 300  continue
c
# ifdef kmixcheckekmo
c
c-----------------------------------------------------------------------
c check hbl limits for hekman or hmonob
c-----------------------------------------------------------------------
c

       do 400 i = 1,imt
          if(bfsfc(i).gt.0.0) then
             hekman = cekman * ustar(i) / (abs(Coriol)+epsl)
             hmonob = cmonob * ustar(i)*ustar(i)*ustar(i) 
     $                /vonk / (bfsfc(i)+epsl) 
             hlimit = stable(i)     * AMIN1(hekman,hmonob) +
     $                (stable(i)-1.) * zgrid(i,km)
             hbl(i) = AMIN1(hbl(i),hlimit)
             hbl(i) = AMAX1(hbl(i),-zgrid(i,1))
          endif
          kbl(i) = kmtj(i)
 400   continue
c
c-----------------------------------------------------------------------
c      find new kbl
c-----------------------------------------------------------------------
c
       do 405 kl=2,km
          do 415 i =1,imt
             if((kbl(i).eq.kmtj(i)).and.(-zgrid(i,kl).gt.hbl(i))) then
                kbl(i) = kl
             endif
 415      continue
 405   continue

c-----------------------------------------------------------------------
c      find stability and buoyancy forcing for final hbl values
c-----------------------------------------------------------------------

      do 500 i = 1,imt
c#  ifdef solar_penetr
            zb=hbl(i)
 # ifdef bio_cmoc_chl_solar_heating
            sarg=0.
# endif
            if(zb.gt.200.)then
            swfrac=0.
            else
 # ifdef bio_cmoc_chl_solar_heating
            kl1=1
            do kl = 1,km
              if(zb.ge.-zgrid(1,kl)+0.5*hwide(1,kl))then
              sarg = sarg + (bk_w + bk_chl*
     $                  Chl_cmoc_kg(i,kl))*hwide(1,kl)
              kl1=kl+1
              endif
            enddo
            sarg = sarg + (bk_w + bk_chl*
     $          Chl_cmoc_kg(i,kl1))*(zb - 
     $                 (-zgrid(1,kl1)-0.5*hwide(1,kl1)) )
            swfrac= a_par*exp(-sarg)
#else
            swfrac= a_par*exp(-(bk_w + bk_chl*Chl_clim_kg(i))*zb)
#endif
            endif
         bfsfc(i)  = Bo(i) 
     $               + Bosol(i) * (1. - swfrac)
         stable(i) = 0.5 + SIGN( 0.5, bfsfc(i) )
         bfsfc(i)  = bfsfc(i) + stable(i) * epsl 
 500  continue

# endif
c
c-----------------------------------------------------------------------
c determine caseA and caseB
c-----------------------------------------------------------------------
c
      do 600 i = 1,imt
         caseA(i)  = 0.5 + 
     $       SIGN( 0.5,-zgrid(i,kbl(i)) - 0.5*hwide(i,kbl(i)) - hbl(i) )
 600  continue

#include "fini.h"
      R_FINI_
#endif
 
      return
      end

c *********************************************************************

      subroutine wscale(imt, sigma, hbl, ustar, bfsfc,
     $                  wm , ws   )

#ifdef kmix
#include "top.h"
 
 
c
c     compute turbulent velocity scales.
c     use a 2D-lookup table for wm and ws as functions of ustar and
c     zetahat (=vonk*sigma*hbl*bfsfc).
c
c     note: the lookup table is only used for unstable conditions
c     (zehat.le.0), in the stable domain wm (=ws) gets computed
c     directly.
c
# include "kmixcom.h"

c  model
      integer imt          ! number of horizontal grid points

c  input
      real sigma(imt)      ! normalized depth (d/hbl)
      real hbl(imt)        ! boundary layer depth (m)
      real ustar(imt)      ! surface friction velocity         (m/s)
      real bfsfc(imt)      ! total surface buoyancy flux       (m^2/s^3)

c  output
      real wm(imt),ws(imt) ! turbulent velocity scales at sigma

c local
      real zehat           ! = zeta *  ustar**3
      integer i, iz, izp1, ju, jup1
      real    fzfrac, u3, udiff, ufrac, wam, was, wbm, wbs, zdiff, zfrac
c
c-----------------------------------------------------------------------
c use lookup table for zehat < zmax only; otherwise use
c stable formulae
c-----------------------------------------------------------------------
c
      R_START_
#include "start.h"  /* This contains executable statements */
      do 200 i = 1,imt
         zehat = vonk * sigma(i) * hbl(i) * bfsfc(i)

         if (zehat.le.zmax) then

            zdiff  = zehat-zmin
#ifdef deltaz_recip
            iz = int( zdiff*deltzr )
#else
            iz = int( zdiff/deltaz )
#endif
            iz = min( iz , nni )
            iz = max( iz , 0  )
            izp1=iz+1

            udiff  = ustar(i)-umin
#ifdef deltaz_recip
            ju = int( udiff*deltur)
#else
            ju = int( udiff/deltau)
#endif
            ju = min( ju , nnj )
            ju = max( ju , 0  )
            jup1=ju+1

#ifdef deltaz_recip
            zfrac = zdiff*deltzr - float(iz)
            ufrac = udiff*deltur - float(ju)
#else
            zfrac = zdiff/deltaz - float(iz)
            ufrac = udiff/deltau - float(ju)
#endif
            fzfrac= 1.-zfrac
            wam   = (fzfrac)  * wmt(iz,jup1) + zfrac*wmt(izp1,jup1)
            wbm   = (fzfrac)  * wmt(iz,ju  ) + zfrac*wmt(izp1,ju  )
            wm(i) = (1.-ufrac)* wbm          + ufrac*wam

            was   = (fzfrac)  * wst(iz,jup1) + zfrac*wst(izp1,jup1)
            wbs   = (fzfrac)  * wst(iz,ju  ) + zfrac*wst(izp1,ju  )
            ws(i) = (1.-ufrac)* wbs          + ufrac*was

         else

            u3    = ustar(i)*ustar(i)*ustar(i)
            wm(i) = vonk * ustar(i) * u3 / ( u3 + conc1*zehat )
            ws(i) = wm(i)

         endif

  200 continue

#include "fini.h"
      R_FINI_
#endif
      return
      end

c **********************************************************************
 
      subroutine ri_iwmix ( km  , kmp1 , imt   , LRI ,
     $                      Shsq, dbloc, zgrid ,
     $                      visc, difs , dift  )
#ifdef kmix
#include "top.h"

 
 
c
c     compute interior viscosity diffusivity coefficients due 
c     to shear instability (dependent on a local richardson number),
c     to background internal wave activity, and 
c     to static instability (local richardson number < 0).
c
# include "kmixcom.h"

c  input
      real Shsq(imt,km)      ! (local velocity shear)^2          (m/s)^2
      real dbloc(imt,km)     ! local delta buoyancy              (m/s^2)
      real zgrid(imt,0:kmp1) ! vertical grid (<= 0)              (m)
      integer km,kmp1        ! number of vertical levels
      integer imt            ! number of horizontal grid points
      logical LRI            ! logical switch for enhanced mixing
c                              due to shear instability 
 
c output
      real visc(imt,0:kmp1)  ! vertical viscosivity coefficient  (m^2/s)
      real difs(imt,0:kmp1)  ! vertical scalar diffusivity       (m^2/s)
      real dift(imt,0:kmp1)  ! vertical temperature diffusivity  (m^2/s)
 
c local variables
      real Rig,Rigg          ! local richardson number
      real fri,fcon          ! function of Rig
      integer i, ki
      real    ratio

      R_START_
#include "start.h"  /* This contains executable statements */
c
c-----------------------------------------------------------------------
c     compute interior gradient Ri at all interfaces, except surface
c-----------------------------------------------------------------------
c
      do 100 ki = 1, km
         do 90 i = 1,imt
         
            Rig = dbloc(i,ki) * (zgrid(i,ki)-zgrid(i,ki+1)) / 
     $                          ( Shsq(i,ki) + epsl)
c  
c-----------------------------------------------------------------------
c           evaluate function of Ri for shear instability
c-----------------------------------------------------------------------
c
            Rigg  = AMAX1( Rig , 0.0)
            ratio = AMIN1( Rigg/Riinfty , 1.0 )
            fri   = (1. - ratio*ratio)
            fri   = fri*fri*fri
c
c-----------------------------------------------------------------------
c           evaluate function of Ri for convection
c-----------------------------------------------------------------------
c
            fcon  = 0.5 * ( abs(Rig) - Rig )
            fcon  = fcon / (AMAX1(fcon,epsl))
c     
c-----------------------------------------------------------------------
c           mixing due to internal wave activity and static instability 
c-----------------------------------------------------------------------
c
            visc(i,ki) = difmiw + fcon * difmcon
            difs(i,ki) = difsiw + fcon * difscon
c
c-----------------------------------------------------------------------
c           add contrubution due to shear instability
c-----------------------------------------------------------------------
c
            if (LRI) then
               visc(i,ki) = visc(i,ki) + difm0 * fri
               difs(i,ki) = difs(i,ki) + difs0 * fri
            endif
            dift(i,ki) = difs(i,ki) 
 
 90      continue
 100  continue

#endif
 
 
#include "fini.h"
      R_FINI_
      return
      end

c *********************************************************************

      subroutine ddmix (km  , kmp1, imt   ,
     +                  alphaDT   , betaDS, 
     +                  visc, difs, dift  )
#ifdef kmix
#include "top.h"

 
c
c     Rrho dependent interior flux parameterization.
c     Add double-diffusion diffusivities to Ri-mix values at blending
c     interface and below.
c
# include "kmixcom.h"

c input       
      integer km, kmp1, imt
      real alphaDT(imt,km)   ! alpha * DT  across interfaces
      real betaDS(imt,km)    ! beta  * DS  across interfaces
c
c output
      real visc(imt,0:kmp1)  ! interior viscosity           (m^2/s)
      real dift(imt,0:kmp1)  ! interior thermal diffusivity (m^2/s)
      real difs(imt,0:kmp1)  ! interior scalar  diffusivity (m^2/s)
c
c local
      real diffdd            ! double diffusion diffusivity scale
      real prandtl           ! prandtl number
      integer i, ki
      real   rrho

      R_START_
#include "start.h"  /* This contains executable statements */

      do 100 ki= 1, km           

         do 90 i = 1,imt
c
c-----------------------------------------------------------------------
c           salt fingering case
c-----------------------------------------------------------------------
c
            if((alphaDT(i,ki).gt.betaDS(i,ki)).and.
     $         (betaDS (i,ki).gt.0.         )) then

               Rrho       = MIN(alphaDT(i,ki) / betaDS(i,ki) , Rrho0)
c              diffdd     = dsfmax*(1.0-((Rrho-1)/(Rrho0-1))**2)**pexp2
               diffdd     =         1.0-((Rrho-1)/(Rrho0-1))**2
               diffdd     = dsfmax*diffdd*diffdd*diffdd
               dift(i,ki) = dift(i,ki) + 0.7*diffdd
               difs(i,ki) = difs(i,ki) + diffdd
c
c-----------------------------------------------------------------------
c           diffusive convection
c-----------------------------------------------------------------------
c
            else if ((alphaDT(i,ki).lt.0.0).and.(betaDS(i,ki).lt.0.0)
     $               .and.(alphaDT(i,ki).lt.betaDS(i,ki)) ) then

               Rrho    = alphaDT(i,ki) / betaDS(i,ki) 
               diffdd  = 1.5e-6*9.0*0.101*exp(4.6*exp(-0.54*(1/Rrho-1)))
c
               prandtl = 0.15*Rrho
               if (Rrho.gt.0.5) prandtl = (1.85-0.85/Rrho)*Rrho
c
               dift(i,ki) = dift(i,ki) + diffdd
               difs(i,ki) = difs(i,ki) + prandtl*diffdd
c 
            endif
 90      continue
 100  continue

#include "fini.h"
      R_FINI_
#endif
      return
      end

c *********************************************************************

      subroutine blmix 
     $             (km   , kmp1 , imt , mdiff , zgrid, hwide , 
     $              ustar, bfsfc, hbl , stable, caseA, 
     $              visc , difs , dift, kbl   , 
     $              gat1 , dat1 , dkm1, blmc  , ghats, 
     $              sigma, wm   , ws  )
#ifdef kmix
#include "top.h"

 
 
c
c     mixing coefficients within boundary layer depend on surface
c     forcing and the magnitude and gradient of interior mixing below
c     the boundary layer ("matching").
c
c     caution: if mixing bottoms out at hbl = -zgrid(km) then
c     fictitious layer at kmp1 is needed with small but finite width 
c     hwide(kmp1) (eg. epsl = 1.e-20).
c
# include "kmixcom.h"

c model
      integer km,kmp1        ! number of vertical levels
      integer imt            ! number of horizontal grid points
      integer mdiff          ! number of viscosities + diffusivities
      real zgrid(imt,0:kmp1) ! vertical grid (<=0)               (m)
      real hwide(imt,0:kmp1) ! layer thicknesses                 (m)
c
c input
      real ustar(imt)        ! surface friction velocity         (m/s)
      real bfsfc(imt)        ! surface buoyancy forcing        (m^2/s^3)
      real hbl(imt)          ! boundary layer depth              (m)
      real stable(imt)       ! = 1 in stable forcing
      real caseA(imt)        ! = 1 in case A
      real visc(imt,0:kmp1)  ! vertical viscosity coefficient    (m^2/s)
      real difs(imt,0:kmp1)  ! vertical scalar diffusivity       (m^2/s)
      real dift(imt,0:kmp1)  ! vertical temperature diffusivity  (m^2/s)
      integer kbl(imt)       ! index of first grid level below hbl
c
c output
      real gat1(imt,mdiff)
      real dat1(imt,mdiff)
      real dkm1(imt,mdiff)   ! boundary layer difs at kbl-1 level
      real blmc(imt,km,mdiff)! boundary layer mixing coefficients(m^2/s)
      real ghats(imt,km)     ! nonlocal scalar transport
c
c  local
      real sigma(imt)        ! normalized depth (d / hbl)
      real ws(imt), wm(imt)  ! turbulent velocity scales         (m/s)
      real a1, a2, a3, delhat, difsh, difsp, difth, diftp, dvdzdn
      real dvdzup, f1, gm, gs, gt, r, sig, visch, viscp
      integer i, ki, kn

      R_START_
#include "start.h"  /* This contains executable statements */
c
c-----------------------------------------------------------------------
c compute velocity scales at hbl
c-----------------------------------------------------------------------
c
      do 100 i = 1,imt
         sigma(i) = stable(i) * 1.0 + (1.-stable(i)) * epsilon
 100  continue
c
      call wscale(imt, sigma, hbl, ustar, bfsfc,   wm, ws)
c 
      do 200 i = 1, imt 
         kn    = ifix(caseA(i)+epsl) *(kbl(i) -1) +
     $            (1-ifix(caseA(i)+epsl)) * kbl(i)
c
c-----------------------------------------------------------------------
c find the interior viscosities and derivatives at hbl(i) 
c-----------------------------------------------------------------------
c
         delhat = 0.5*hwide(i,kn) - zgrid(i,kn) - hbl(i)
         R      = 1.0 - delhat / hwide(i,kn)
         dvdzup = (visc(i,kn-1) - visc(i,kn)) / hwide(i,kn) 
         dvdzdn = (visc(i,kn)   - visc(i,kn+1)) / hwide(i,kn+1)
         viscp  = 0.5 * ( (1.-R) * (dvdzup + abs(dvdzup))+
     $                        R  * (dvdzdn + abs(dvdzdn)) )
c
         dvdzup = (difs(i,kn-1) - difs(i,kn)) / hwide(i,kn) 
         dvdzdn = (difs(i,kn)   - difs(i,kn+1)) / hwide(i,kn+1)
         difsp  = 0.5 * ( (1.-R) * (dvdzup + abs(dvdzup))+
     $                        R  * (dvdzdn + abs(dvdzdn)) )
c
         dvdzup = (dift(i,kn-1) - dift(i,kn)) / hwide(i,kn) 
         dvdzdn = (dift(i,kn)   - dift(i,kn+1)) / hwide(i,kn+1)
         diftp  = 0.5 * ( (1.-R) * (dvdzup + abs(dvdzup))+
     $                        R  * (dvdzdn + abs(dvdzdn)) )
c
         visch  = visc(i,kn) + viscp * delhat
         difsh  = difs(i,kn) + difsp * delhat
         difth  = dift(i,kn) + diftp * delhat
c
         f1 = stable(i) * conc1 * bfsfc(i) / (ustar(i)**4+epsl) 

         gat1(i,1) = visch / hbl(i) / (wm(i)+epsl)
         dat1(i,1) = -viscp / (wm(i)+epsl) + f1 * visch
         dat1(i,1) = min(dat1(i,1),0.) 

         gat1(i,2) = difsh  / hbl(i) / (ws(i)+epsl)
         dat1(i,2) = -difsp / (ws(i)+epsl) + f1 * difsh 
         dat1(i,2) = min(dat1(i,2),0.) 
  
         gat1(i,3) = difth /  hbl(i) / (ws(i)+epsl)
         dat1(i,3) = -diftp / (ws(i)+epsl) + f1 * difth 
         dat1(i,3) = min(dat1(i,3),0.) 

 200  continue
c
      do 300 ki = 1,km       
c
c-----------------------------------------------------------------------
c     compute turbulent velocity scales on the interfaces
c-----------------------------------------------------------------------
c
         do 290 i  = 1,imt
            sig     = (-zgrid(i,ki) + 0.5 * hwide(i,ki)) / hbl(i)
            sigma(i)= stable(i)*sig + (1.-stable(i))*AMIN1(sig,epsilon)
 290     continue
         call wscale(imt, sigma, hbl, ustar, bfsfc,   wm,  ws)
c
c-----------------------------------------------------------------------
c     compute the dimensionless shape functions at the interfaces
c-----------------------------------------------------------------------
c
         do 280 i = 1,imt
            sig = (-zgrid(i,ki) + 0.5 * hwide(i,ki)) / hbl(i)
            a1 = sig - 2.
            a2 = 3.-2.*sig
            a3 = sig - 1.
c
            Gm = a1 + a2 * gat1(i,1) + a3 * dat1(i,1) 
            Gs = a1 + a2 * gat1(i,2) + a3 * dat1(i,2)
            Gt = a1 + a2 * gat1(i,3) + a3 * dat1(i,3)
c
c-----------------------------------------------------------------------
c     compute boundary layer diffusivities at the interfaces
c-----------------------------------------------------------------------
c
            blmc(i,ki,1) = hbl(i) * wm(i) * sig * (1. + sig * Gm)
            blmc(i,ki,2) = hbl(i) * ws(i) * sig * (1. + sig * Gs)
            blmc(i,ki,3) = hbl(i) * ws(i) * sig * (1. + sig * Gt)
c
c-----------------------------------------------------------------------
c     nonlocal transport term = ghats * <ws>o
c-----------------------------------------------------------------------
c
            ghats(i,ki) = (1.-stable(i)) * cg / (ws(i) * hbl(i) +epsl)

 280     continue

 300  continue
c
c-----------------------------------------------------------------------
c find diffusivities at kbl-1 grid level 
c-----------------------------------------------------------------------
c
      do 400 i=1,imt
         sig      =  -zgrid(i,kbl(i)-1)  / hbl(i)
         sigma(i) =stable(i) * sig + (1.-stable(i)) * MIN(sig,epsilon)
 400  continue
c
      call wscale(imt, sigma, hbl, ustar, bfsfc,   wm, ws)
c
      do 500 i = 1,imt
         sig = -zgrid(i,kbl(i)-1) / hbl(i)
         a1= sig - 2.
         a2 = 3.-2.*sig
         a3 = sig - 1.
         Gm = a1 + a2 * gat1(i,1) + a3 * dat1(i,1)
         Gs = a1 + a2 * gat1(i,2) + a3 * dat1(i,2)
         Gt = a1 + a2 * gat1(i,3) + a3 * dat1(i,3)
         dkm1(i,1) = hbl(i) * wm(i) * sig * (1. + sig * Gm)
         dkm1(i,2) = hbl(i) * ws(i) * sig * (1. + sig * Gs)
         dkm1(i,3) = hbl(i) * ws(i) * sig * (1. + sig * Gt)
  500 continue
 
#include "fini.h"
      R_FINI_
#endif
      return
      end

c ******************************************************************

      subroutine enhance (km   , kmp1  , imt   , mdiff , dkm1  , visc ,
     &                    difs , dift  , hbl   , kbl   , zgrid , caseA,
     &                    blmc , ghats )
#include "top.h"

c
c enhance the diffusivity at the kbl-.5 interface
c
c input
      integer km,kmp1        ! number of vertical levels
      integer imt            ! number of horizontal grid points
      integer mdiff          ! number of viscosities + diffusivities
      integer kbl(imt)       ! grid above hbl
      real hbl(imt)          ! boundary layer depth             (m)
      real dkm1(imt,mdiff)   ! bl diffusivity at kbl-1 grid level
      real zgrid(imt,0:kmp1) ! vertical grid (<= 0)             (m)
      real visc(imt,0:kmp1)  ! enhanced viscosity               (m^2/s) 
      real difs(imt,0:kmp1)  ! enhanced thermal diffusivity     (m^2/s)
      real dift(imt,0:kmp1)  ! enhanced scalar  diffusivity     (m^2/s)
      real caseA(imt)        ! = 1 in caseA, = 0 in case B
c
c input/output
      real ghats(imt,km)     ! nonlocal transport               (s/m**2)
c                              modified ghats at kbl(i)-1 interface
c output
      real blmc(imt,km,mdiff)! enhanced bound. layer mixing coeff.
c
c local
      real delta             ! fraction hbl lies beteen zgrid neighbors
      integer i, ki
      real dkmp5, dstar
c
      R_START_
#include "start.h"  /* This contains executable statements */
      do 100 ki=1,km-1
        do 90 i = 1,imt

          if(ki .eq. (kbl(i) - 1) ) then

            delta = (hbl(i)+zgrid(i,ki)) / (zgrid(i,ki)-zgrid(i,ki+1))

            dkmp5 = caseA(i) * visc(i,ki) + (1.-caseA(i)) * blmc(i,ki,1)
            dstar = (1.-delta)**2 * dkm1(i,1) + delta**2 * dkmp5      
            blmc(i,ki,1) = (1.-delta) * visc(i,ki) + delta * dstar

            dkmp5 = caseA(i) * difs(i,ki) + (1.-caseA(i)) * blmc(i,ki,2)
            dstar = (1.-delta)**2 * dkm1(i,2) + delta**2 * dkmp5    
            blmc(i,ki,2) = (1.-delta) * difs(i,ki) + delta * dstar

            dkmp5 = caseA(i) * dift(i,ki) + (1.-caseA(i)) * blmc(i,ki,3)
            dstar = (1.-delta)**2 * dkm1(i,3) + delta**2 * dkmp5     
            blmc(i,ki,3) = (1.-delta) * dift(i,ki) + delta * dstar
            
            ghats(i,ki) = (1.-caseA(i)) * ghats(i,ki)

          endif

 90     continue
 100  continue

#include "fini.h"
      R_FINI_
      return
      end

c***********************************************************************

      subroutine kmixinit
c
c     initialize some constants for kmix subroutines, and initialize
c     for kmix subroutine "wscale" the 2D-lookup table for wm and ws 
c     as functions of ustar and zetahat (=vonk*sigma*hbl*bfsfc).
c
 
#ifdef kmix 
#include "top.h"
# include "param.h"
# include "cvmix.h"
# include "kmixcom.h"

c local
      real zehat                        ! = zeta *  ustar**3
      real zeta                         ! = stability parameter d/L
      integer i, j
      real usta

      R_START_
#include "start.h"  /* This contains executable statements */
c
c-----------------------------------------------------------------------
c define some non-dimensional constants and 
c the vertical mixing coefficients in m-k-s units
c-----------------------------------------------------------------------
c
      epsl    = epsln
      Vtc     = concv * sqrt(0.2/concs/epsilon) / vonk**2 / Ricr
      cg      = cstar * vonk * (concs * vonk * epsilon)**(1./3.)
c
      difm0   = vvcric / c10000 
      difs0   = vdcric / c10000
      difmiw  = fkpm   / c10000
      difsiw  = fkph   / c10000
      difmcon = vvclim / c10000
      difscon = vdclim / c10000
c
c-----------------------------------------------------------------------
c construct the wm and ws lookup tables
c-----------------------------------------------------------------------
c
      deltaz = (zmax-zmin)/(nni+1) 
      deltau = (umax-umin)/(nnj+1)
#ifdef deltaz_recip
      deltzr = 1.0d0/deltaz
      deltur = 1.0d0/deltau
#endif
      
      do 100 i=0,nni+1
         zehat = deltaz*(i) + zmin
         do 90 j=0,nnj+1
            usta = deltau*(j) + umin
            zeta = zehat/(usta**3+epsl)

            if(zehat.ge.0.) then
               wmt(i,j) = vonk*usta/(1.+conc1*zeta)
               wst(i,j) = wmt(i,j)
            else
               if(zeta.gt.zetam) then
                  wmt(i,j) = vonk* usta * (1.-conc2*zeta)**(1./4.)
               else
                  wmt(i,j) = vonk* (conam*usta**3-concm*zehat)**(1./3.)
               endif
               if(zeta.gt.zetas) then
                  wst(i,j) = vonk* usta * (1.-conc3*zeta)**(1./2.)
               else
                  wst(i,j) = vonk* (conas*usta**3-concs*zehat)**(1./3.)
               endif
            endif   
 90      continue   
 100  continue
c
 
#endif 
#include "fini.h"
      R_FINI_
      return
      end

c-----------------------------------------------------------------------
c    $Id: kmixs.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c-----------------------------------------------------------------------
