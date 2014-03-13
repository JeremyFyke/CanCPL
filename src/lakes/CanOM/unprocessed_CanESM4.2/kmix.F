#include "CPP_I"
#include "CPP_I_ocean"
      subroutine kvmix (j)
#include "top.h"

      integer j
      
#ifdef kmix
c=======================================================================
c
c     written  by  : jan morzel, august  11, 1994
c     modified by  : jan morzel, january 25, 1995 : "dVsq" and 1d code
c
c     compute vertical mixing coefficients based on the k-profile
c     and oceanic planetary boundary layer scheme by large & mcwilliams.
c
c     summary:
c     - compute interior mixing everywhere:
c       interior mixing gets computed at all interfaces due to constant
c       internal wave background activity ("fkpm" and "fkph"), which
c       is enhanced in places of static instability (local richardson
c       number < 0).
c       Additionally, mixing can be enhanced by adding contribution due
c       to shear instability which is a function of the local richardson
c       number (ifndef "kmixnori").
c     - double diffusivity:
c       interior mixing can be enhanced by double diffusion due to salt
c       fingering and diffusive convection (ifdef "kmixdd").
c     - kpp scheme in the boundary layer:
c 
c       a.boundary layer depth:
c         at every gridpoint the depth of the oceanic boundary layer 
c         ("hbl") gets computed by evaluating bulk richardson numbers.
c       b.boundary layer mixing:
c         within the boundary layer, above hbl, vertical mixing is 
c         determined by turbulent surface fluxes, and interior mixing at
c         the lower boundary, i.e. at hbl.
c     
c     this subroutine provides the interface between mom and the 
c     subroutine "kppmix", where boundary layer depth, vertical 
c     viscosity, vertical diffusivity, and counter gradient term (ghat)
c     are computed slabwise.
c     note: subroutine "kppmix" uses m-k-s units.
c
c     time level:
c     input tracer and velocity profiles are evaluated at time level 
c     tau, surface fluxes come from tau or tau-1.
c
c     grid option:
c     in this "1-grid" implementation, diffusivity and viscosity
c     profiles are computed on the "t-grid" (by using velocity shear
c     profiles averaged from the "u-grid" onto the "t-grid"; note, that
c     the averaging includes zero values on coastal and seafloor grid 
c     points).  viscosity on the "u-grid" is computed by averaging the 
c     "t-grid" viscosity values onto the "u-grid".
c
c     vertical grid:
c     mixing coefficients get evaluated at the bottom of the lowest 
c     layer, i.e. at depth zw(km).  these values are only useful when 
c     the model ocean domain does not include the entire ocean down to
c     the seafloor ("upperocean" setup) and allows flux through the
c     bottom of the domain.  for full-depth runs, these mixing 
c     cefficients are being zeroed out before leaving this subroutine.
c
c
c     local arrays:
c
c     zgrid (imt,0:kmp1)= vert.levels of tracers on jp (<=0)         (m)
c     hwide (imt,0:kmp1)= layer thicknesses on jp      (>=0)         (m)
c
c     ustar (imt)       = sfc friction velocity                    (m/s)
c     Bo    (imt)       = sfc turbulent buoyancy forcing         (m2/s3)
c     Bosol (imt)       = sfc radiative buoyancy forcing         (m2/s3)
c
c     Shsq  (imt,km)    = (local velocity shear)**2
c                                 at interfaces , for "ri_iwmix" (m2/s2)
c     dVsq  (imt,km)    = (velocity shear re sfc)**2
c                                 at grid levels, for "bldepth"  (m2/s2)
c     rho   (imt)       = density of surface layer               (kg/m3)
c     talpha(imt,kmp1)  = d(rho)/ d(potential temp.)           (kg/m3/C)
c     sbeta (imt,kmp1)  = d(rho)/ d(salinity)                (kg/m3/PSU)
c     alphaDT(imt,km)   = mean talpha * delta(temp.)
c                                 at interfaces , for "ddmix"    (kg/m3)
c     betaDS (imt,km)   = mean sbeta  * delta(salt)
c                                 at interfaces , for "ddmix"    (kg/m3)
c
c     dbloc (imt,km)    = local delta buoyancy at interfaces,
c                         for "ri_iwmix" & "bldepth"              (m/s2)
c     dbsfc (imt,km)    = delta buoyancy w/ respect to
c                         sfc, at grid levels, for Ritop          (m/s2)
c     Ritop (imt,km)    = numerator of bulk richardson 
c                         number  at grid levels, for "bldepth"    
c
c     vvcc  (imt,0:kmp1)= vertical viscosity on current row       (m2/s)
c     vvcp  (imt,0:kmp1)= vertical viscosity on next row          (m2/s)
c     vdctp (imt,0:kmp1)= vert. diff on next row for temperature  (m2/s)
c     vdcsp (imt,0:kmp1)= vert. diff on next row for salt&tracers (m2/s)
c     ghatp (imt,km)    = nonlocal transport coeff. on next row   (s/m2)
c
c     hbltp (imt)       = bdry lyr depth on "t-grid" on next row     (m)
c
c     LRI, LDD          = logical mixing process switches
c
c=======================================================================
c
c
# include "param.h"
# include "levind.h"
# include "coord.h"
# include "grdvar.h"
# include "emode.h"
# include "slabs.h"
# include "ctask.h"
# include "cvbc.h"
# include "scalar.h"       
# include "cvmix.h"
c
# include "ctmngr.h"
# include "switch.h"

c#ifdef solar_penetr   
# if !defined biotic 
# include "solarpenetr.h"  
#endif   
#ifdef biotic
# include "biosource.h"
#endif   
c
c-----------------------------------------------------------------------
c     local arrays
c-----------------------------------------------------------------------
c
      real zgrid(imt,0:kmp1),hwide(imt,0:kmp1),
     $     ustar(imt),bo(imt),bosol(imt),
c#ifdef solar_penetr   
# ifdef bio_cmoc_chl_solar_heating
     $     Chl_cmoc_kg(imt,km),
#else
     $     Chl_clim_kg(imt),
#endif
c#endif   
     $     Shsq(imt,km),dVsq(imt,km),
     $     rho(imt),talpha(imt,kmp1),sbeta(imt,kmp1),
# ifdef kmixdd
     $     alphaDT(imt,km),betaDS(imt,km),
# endif
     $     dbloc(imt,km),dbsfc(imt,km),Ritop(imt,km)
c

*PDIR TASKLOCAL (/kvmixc/)
      common /kvmixc/
     $              vvcc(imt,0:kmp1),vvcp(imt,0:kmp1),
     $              vdctp(imt,0:kmp1),vdcsp(imt,0:kmp1),
     $              ghatp(imt,km),hbltp(imt)
#ifdef openmp
!$OMP THREADPRIVATE (/kvmixc/)
#endif
      real
     $              vvcc,vvcp,
     $              vdctp,vdcsp,
     $              ghatp,hbltp
      integer i, im1, jp1, k, kmtijp1, kp1, m, mt2
      real    alphadt, avdv, avsh, avustar, betads, coriol, dbdz1
      real    dbdz2, gmax, grad, wu, zk1, zk2

      logical LRI, LDD ! mixing process switches

# ifndef kmixnori
      data LRI  /.true. /
# else
      data LRI  /.false./
# endif

# ifdef kmixdd
      data LDD  /.true. /
# else
      data LDD  /.false./
# endif

      R_START_
#include "start.h"  /* This contains executable statements */
c-----------------------------------------------------------------------
c     get output on current slab for diffusivity and boundary layer
c     depth from previous computation (units of (cm2/s) and (cm)).
c     zero out land values
c-----------------------------------------------------------------------

      if (j .gt. jsrow) then

         do 100 k=1,kmm1
            do 90 i=1,imt 
               vdc(i,k,1) = fm(i,k+1,jc)*vdctp(i,k)*c10000
               vdc(i,k,2) = fm(i,k+1,jc)*vdcsp(i,k)*c10000
  90        continue   
 100     continue

c
c        boundary layer depth
c
         do 400 i=1,imt
            hblt(i,j) = fm(i,1,jc) * hbltp(i) * c100
 400     continue
c
c-----------------------------------------------------------------------
c     add ghatp term from previous computation to right-hand-side 
c     "source" term on current row
c-----------------------------------------------------------------------
c
         do 500 m=1,nt
           mt2=min(m,2)

           k =1
             do 490 i=2,imtm1
               sourct(i,k,m) = sourct(i,k,m) + stft(i,j,m)/dzt(k)*r10000
     $                         *(-vdc(i,k  ,mt2)*ghatp(i,k) )
 490         continue

           do 480 k=2,km
             do 475 i=2,imtm1
               sourct(i,k,m) = sourct(i,k,m) + stft(i,j,m)/dzt(k)*r10000
     $                         *( vdc(i,k-1,mt2)*ghatp(i,k-1) 
     $                           -vdc(i,k  ,mt2)*ghatp(i,k  ) )
 475         continue  
 480       continue  
c
# ifdef cyclic
           do 470 k=1,km
              sourct(  1,k,m) = sourct(imtm1,k,m)
              sourct(imt,k,m) = sourct(    2,k,m)
 470       continue
# endif
 500     continue
c
c-----------------------------------------------------------------------
c     save viscosity on current slab from previous computation
c-----------------------------------------------------------------------
c
         do 900 k=0,kmp1
            do 890 i=1,imt 
               vvcc(i,k) = vvcp(i,k)
 890        continue
 900     continue   
c
      endif
c
c-----------------------------------------------------------------------
c     prepare input arrays for subroutine "kppmix" to compute 
c     viscosity and diffusivity and ghatp on next row.
c     all input arrays need to be in m-k-s units.
c
c     note: for the computation of the bulk richardson number in the
c     "bldepth" subroutine, gradients of velocity and buoyancy are 
c     required at every depth. in the case of very fine vertical grids
c     (thickness of top layer < 2m), the surface reference depth must
c     be set to zref=epsilon/2*zgrid(i,k), and the reference value
c     of velocity and buoyancy must be computed as vertical average 
c     between the surface and 2*zref.  in the case of coarse vertical 
c     grids zref is zgrid(i,1)/2., and the surface reference value is
c     simply the surface value at zgrid(i,1).
c-----------------------------------------------------------------------
c
      if (j .lt. jmt) then
         jp1 = j+1
c
c     vertical grid
c     -------------
c
         do 1000 k=1,km
            do 990 i=1,imt
               zgrid(i,k) = -  zt(k) * r100
               hwide(i,k) =   dzt(k) * r100
  990       continue
 1000    continue
c
         do 1100 i=1,imt
            zgrid(i,0)    = epsln
            hwide(i,0)    = epsln
            zgrid(i,kmp1) = -  zw(km) * r100 
            hwide(i,kmp1) = epsln  
 1100    continue
c
c     velocity shear
c     --------------
c     for next row, get velocity shear squared, averaged from "u-grid" 
c     onto "t-grid" (in (m/s)**2):
c     dVsq(k)=(Uref-U(k))**2+(Vref-V(k))**2      at grid levels
c     Shsq(k)=(U(k)-U(k+1))**2+(V(k)-V(k+1))**2  at interfaces  
c
c
c        for all rows, except the most northern
c
         if (j .lt. jmt-1) then
c
            do 1200 k=1,kmm1
               kp1 = k+1
               do 1190 i=2,imtm1
                  im1 = i-1
                  dVsq(i,k) = ((u(i  ,1,jp,nc)-u(i  ,k  ,jp,nc))**2
     $                        +(u(im1,1,jp,nc)-u(im1,k  ,jp,nc))**2
     $                        +(u(i  ,1,jc,nc)-u(i  ,k  ,jc,nc))**2
     $                        +(u(im1,1,jc,nc)-u(im1,k  ,jc,nc))**2
     $                        +(v(i  ,1,jp,nc)-v(i  ,k  ,jp,nc))**2
     $                        +(v(im1,1,jp,nc)-v(im1,k  ,jp,nc))**2
     $                        +(v(i  ,1,jc,nc)-v(i  ,k  ,jc,nc))**2
     $                        +(v(im1,1,jc,nc)-v(im1,k  ,jc,nc))**2)
     $                        * p25r1e4     
                  Shsq(i,k) = ((u(i  ,k,jp,nc)-u(i  ,kp1,jp,nc))**2
     $                        +(u(im1,k,jp,nc)-u(im1,kp1,jp,nc))**2
     $                        +(u(i  ,k,jc,nc)-u(i  ,kp1,jc,nc))**2
     $                        +(u(im1,k,jc,nc)-u(im1,kp1,jc,nc))**2
     $                        +(v(i  ,k,jp,nc)-v(i  ,kp1,jp,nc))**2
     $                        +(v(im1,k,jp,nc)-v(im1,kp1,jp,nc))**2
     $                        +(v(i  ,k,jc,nc)-v(i  ,kp1,jc,nc))**2
     $                        +(v(im1,k,jc,nc)-v(im1,kp1,jc,nc))**2)
     $                        * p25r1e4     
 1190          continue
 1200       continue
c
            k=km
c
            do 1250 i=2,imtm1
                  im1 = i-1
                  dVsq(i,k) = ((u(i  ,1,jp,nc)-u(i  ,k  ,jp,nc))**2
     $                        +(u(im1,1,jp,nc)-u(im1,k  ,jp,nc))**2
     $                        +(u(i  ,1,jc,nc)-u(i  ,k  ,jc,nc))**2
     $                        +(u(im1,1,jc,nc)-u(im1,k  ,jc,nc))**2
     $                        +(v(i  ,1,jp,nc)-v(i  ,k  ,jp,nc))**2
     $                        +(v(im1,1,jp,nc)-v(im1,k  ,jp,nc))**2
     $                        +(v(i  ,1,jc,nc)-v(i  ,k  ,jc,nc))**2
     $                        +(v(im1,1,jc,nc)-v(im1,k  ,jc,nc))**2)
     $                        * p25r1e4      
                  Shsq(i,k) = 0.0
c
 1250       continue
c
         else
c 
c           for the northernmost row
c
# ifdef northpole
c
c           compute zonal average for all northpole points from
c           jmt-1 "u-grid" row

            do 1300 k=1,kmm1
               kp1 = k+1
               avdV = 0.0
               avSh = 0.0
               do 1280 i=2,imtm1
                  avdV = avdV + (u(i,1,jc,nc)-u(i,k  ,jc,nc))**2
     $                        + (v(i,1,jc,nc)-v(i,k  ,jc,nc))**2
                  avSh = avSh + (u(i,k,jc,nc)-u(i,kp1,jc,nc))**2
     $                        + (v(i,k,jc,nc)-v(i,kp1,jc,nc))**2
 1280          continue
               avdV = avdV / float(imtm2) * r10000
               avSh = avSh / float(imtm2) * r10000
               do 1290 i=2,imtm1
                  dVsq(i,k) = avdV
                  Shsq(i,k) = avSh
 1290          continue   
 1300       continue
c
            k=km
c
            avdV = 0.
            avSh = 0.
            do 1350 i=2,imtm1
                  avdV = avdV + (u(i,1,jc,nc)-u(i,k  ,jc,nc))**2
     $                        + (v(i,1,jc,nc)-v(i,k  ,jc,nc))**2
 1350       continue
            avdV = avdV / float(imtm2) * r10000
            avSh = avSh / float(imtm2) * r10000
            do 1360 i=2,imtm1
               dVsq(i,k) = avdV
               Shsq(i,k) = avSh
 1360       continue   

# else

c           when northpole is a land point, set all values to zero

            do 1390 k=1,km
               do 1385 i=2,imtm1
                  dVsq(i,k) = 0.0
                  Shsq(i,k) = 0.0
 1385          continue
 1390       continue

# endif   
c
         endif
# ifdef cyclic
c
c        cyclic points
c 
         do 1400 k=1,km
            dVsq(1  ,k) = dVsq(imtm1,k)
            dVsq(imt,k) = dVsq(2    ,k)
            Shsq(1  ,k) = Shsq(imtm1,k)
            Shsq(imt,k) = Shsq(2    ,k)
 1400    continue

# endif
c
c
c-----------------------------------------------------------------------
c
c     density related quantities
c     --------------------------
c     based on mom equation of state, which computes normalized
c     density  drho{k,kr} for layer k with respect to reference layer
c     kr, i.e. drho{T(k),S(k), tr(kr), sr(kr), zt(kr)}, as the 
c     difference of drho=rho{k,kr}-rhor(kr):
c 
c     density of surface layer                                   (kg/m3)
c           rho   = drho{T(1),S(1),zt(1)} + 1000. + rhor(zt(1))
c     local buoyancy gradient at km interfaces:                   (m/s2)
c           dbloc = g/rho{k+1,k+1} * [ drho{k,k+1}-drho{k+1,k+1} ]
c     buoyancy difference with respect to "zref", i.e. the surface(m/s2)
c           dbsfc = g * [ drho{1,k}/rho{1,k} - drho{k,k}/rho{k,k} ]
c     thermal expansion coefficient without 1/rho factor       (kg/m3/C)
c           talpha= d(rho{k,k})/d(T(k))
c     salt expansion coefficient without 1/rho factor        (kg/m3/PSU)
c           sbeta = d(rho{k,k})/d(S(k))
c-----------------------------------------------------------------------
c
#ifdef new_eos
         call statek2( t(1,1,jp,nc,1), t(1,1,jp,nc,2),
     $                  rho,  dbloc,  dbsfc, talpha, sbeta  )
#else
         call statekpp( t(1,1,jp,nc,1), t(1,1,jp,nc,2), 
     $                  rho,  dbloc,  dbsfc, talpha, sbeta  )
#endif
c
c-----------------------------------------------------------------------
c        zero out dbloc over land points (so that the convective
c        part of the interior mixing can be diagnosed)
c-----------------------------------------------------------------------
c
         do 1401 k=1,kmm1
            do 1402 i=1,imt 
               dbloc(i,k) = fm(i,k+1,jp)*dbloc(i,k)
 1402       continue   
 1401    continue
c
c        alternatively, some other equation of state
c        alternatively, use abk80 to compute the desired quantities
c
c        call stateabk( t(1,1,jp,nc,1), t(1,1,jp,nc,2)*c1000+35.,
c    $                  zgrid      , jp1   ,
c    $                  rho,  dbloc,  dbsfc, talpha, sbeta )
c
c      
c     for double diffusion
c     --------------------
c     temperature and salt contributions of buoyancy gradients
c     on interfaces
c
# ifdef kmixdd

         do 1410 k=1,kmm1
            kp1 = k+1
            do 1405 i=1,imt
               alphaDT(i,k) = p5 * (talpha(i,k)    + talpha(i,kp1)   ) 
     $                           * (t(i,k,jp,nc,1) - t(i,kp1,jp,nc,1))
               betaDS (i,k) = p5 * (sbeta (i,k)    + sbeta(i,kp1)    ) 
     $                           *((t(i,k,jp,nc,2) - t(i,kp1,jp,nc,2))
     $                             *c1000)
 1405       continue
 1410    continue
c
         k = km
         kp1 = k + 1
            do 1407 i=1,imt

               alphaDT(i,k) = 0.0
               betaDS (i,k) = 0.0

 1407       continue

# endif
c
c     numerator of bulk richardson number on grid levels
c     --------------------------------------------------
c     note: land and ocean bottom values need to be set to zero
c     so that the subroutine "bldepth" works correctly
c
         do 1420 k=1,km
            do 1415 i=1,imt

               Ritop(i,k) = (zgrid(i,1)-zgrid(i,k)) * dbsfc(i,k) 
     $                      * fm(i,k,jp)
 
 1415       continue
 1420    continue   
c
c     kinematic surface fluxes on the "t-grid" in m-k-s units:
c     --------------------------------------------------------
c
c     wusfc = kinematic zonal velocity sfc flux on jp            (m2/s2)
c           = -smft(i,jp1,1)*r10000                 
c     wvsfc = kinematic merid.velocity ..                        (m2/s2)
c           = -smft(i,jp1,2)*r10000                
c     wtsfc = kinematic temperature    ..                        (C*m/s)
c           = -stft(i,jp1,1)*r100
c     wssfc = kinematic salinity       ..                      (PSU*m/s)
c           = -stft(i,jp1,2)*c10
c     wtsol = kinematic solar temp.    ..                        (C*m/s)
c           = -sswt(i,jp1)  *r100
c
c     friction velocity, turbulent and radiative sfc buoyancy forcing
c     ---------------------------------------------------------------
c
c     (note: g is gravity in m-k-s units)
c
c     ustar(i) = sqrt(sqrt(wusfc(i)**2 + wvsfc(i)**2))             (m/s)
c     Bo(i)    = -g*(talpha(i,1)*wtsfc(i)-sbeta(i,1)*wssfc(i))/rho(i)
c     Bosol(i) = -g*(talpha(i,1)*wtsol(i)                    )/rho(i)
c                                                                (m2/s3)
         do 1500 i=2,imtm1
c
            ustar(i) = sqrt(sqrt( smft(i,jp1,1)**2 + smft(i,jp1,2)**2 ))
     $                 * r100
c
c#ifdef solar_penetr  
# ifdef bio_cmoc_chl_solar_heating
            do k=1,km
            Chl_cmoc_kg(i,k) = t(i,k,jp,nm,9)*1000.
            enddo
#else
            Chl_clim_kg(i) = Chl_clim(i,jp1)*1000.
#endif
            Bo(i)    = grav*( talpha(i,1) *(stft(i,jp1,1)-sswt(i,jp1)) 
     $                                                    * r10000 
c#else
c            Bo(i)    = grav*( talpha(i,1) * stft(i,jp1,1) * r10000 
c#endif
     $                       -sbeta (i,1) * stft(i,jp1,2) * r10  )
     $                 / rho(i)
c
            Bosol(i) = grav*  talpha(i,1) * sswt(i,jp1)   * r10000 
     $                 / rho(i)
c
 1500    continue
c
# ifdef northpole

c        use average at northpole for ustar
         if(jp1.eq.jmt) then         
            avustar = 0.
            do 1550 i=2,imtm1
               avustar = avustar + ustar(i)
 1550       continue
            avustar = avustar/float(imt-2)
            do 1560 i=2,imtm1
               ustar(i) = avustar
 1560       continue
         endif
# endif

# ifdef cyclic
         ustar(  1)  = ustar(imtm1)
         Bo   (  1)  = Bo   (imtm1)
         Bosol(  1)  = Bosol(imtm1)
c#ifdef solar_penetr   
# ifdef bio_cmoc_chl_solar_heating
         do k=1,km
            Chl_cmoc_kg(  1,k) = Chl_cmoc_kg(imtm1,k)
         enddo
#else
         Chl_clim_kg(  1) = Chl_clim_kg(imtm1)
#endif
c#endif   
c
         ustar(imt)  = ustar(2)
         Bo   (imt)  = Bo   (2)
         Bosol(imt)  = Bosol(2)
c#ifdef solar_penetr   
# ifdef bio_cmoc_chl_solar_heating
         do k=1,km
            Chl_cmoc_kg(imt,k) = Chl_cmoc_kg(2,k)
         enddo
#else
         Chl_clim_kg(imt) = Chl_clim_kg(2)
#endif
c#endif   
# endif
c
c
c     coriolis parameter, fcor is defined on the "u-grid"
c
         Coriol = (fcor(j)+fcor(jp1)) * p5
c
c-----------------------------------------------------------------------
c     solve for viscosity, diffusivity, and ghat on next row j+1
c     of "t-grid"
c-----------------------------------------------------------------------
c
         call kppmix(LRI   , LDD   ,
     $               zgrid , hwide , kmt(1,jp1)     , Shsq  , dVsq , 
     $               ustar , Bo    , Bosol , alphaDT, betaDS,
c#ifdef solar_penetr   
# ifdef bio_cmoc_chl_solar_heating
     $               Chl_cmoc_kg,
#else
     $               Chl_clim_kg,
#endif
c#endif   
     $               dbloc , Ritop , Coriol, 
     $               vvcp  , vdcsp , vdctp , ghatp  , hbltp ) 
c1d  $               visc  , difs  , dift  , ghats  , hbl   , kbl) 


      endif ! if (j .lt. jmt) then

c
c-----------------------------------------------------------------------
c     compute viscosity on "u-grid" by averaging from "t-grid"
c     in units of (cm2/s).  zero out land values.
c-----------------------------------------------------------------------
c
      if (j .gt. jsrow .and. j .lt. jmt) then
c
         do 1700 k=1,kmm1
            do 1690 i=1,imtm1 
               vvc(i,k)=gm(i,k+1,jc)*p25*( vvcc(i,k)+vvcc(i+1,k)
     $                                    +vvcp(i,k)+vvcp(i+1,k))*c10000
 1690       continue   
 1700    continue
c
# ifdef cyclic
c
         do 1800 k=1,kmm1
            vvc(imt,k) = vvc(2,k)
 1800    continue
c
# endif
c
c
      endif
c
c-----------------------------------------------------------------------
c     zero out vvc, vdc and hblt on very first row, and
c     zero out vvc on very last row.
c-----------------------------------------------------------------------
c
      if (j .eq. 1) then
c
         do 2000 m=1,2
            do 1990 k=1,km
               do 1985 i=1,imt
                  vdc(i,k,m) = c0
 1985          continue
 1990       continue
 2000    continue
c
         do 2100 i=1,imt
            hblt(i,1) = c0
            hmxl(i,1) = c0 
 2100    continue
c
      endif
c
      if (j .eq. 1 .or. j .eq. jmt) then
c
         do 2200 k=1,km
            do 2190 i=1,imt
               vvc(i,k) = c0
 2190       continue
 2200    continue
      endif
c
c-----------------------------------------------------------------------
c     compute mixed layer depth (cm) as a function of buoyancy and depth 
c     use dbsfc, which is defined on zgrid levels
c-----------------------------------------------------------------------
 
 
      if(j .lt. jerow) then
 
         jp1 = j+1
 
         do 2405 i=1,imt
         kmtijp1 = kmt(i,jp1)
         if (kmtijp1   .gt. 0) then
 
         gmax = 0.0
         
         do k=2,kmtijp1
            grad = (dbsfc(i,k) - dbsfc(i,1)) / (-zgrid(i,k)*c100)
            gmax = max(grad, gmax)
         enddo
 
         if (gmax .gt. 0) then
 
             dbdz1 = 0.0
             zk1   = -0.5*zgrid(i,1)*c100
             do 2400 k=2,kmtijp1
                dbdz2 = ( dbsfc(i,k)-dbsfc(i,k-1))/
     1                  ((zgrid(i,k-1)-zgrid(i,k))*c100)
                zk2 = -0.5*c100*(zgrid(i,k)+zgrid(i,k-1))
                if (dbdz2 .ge. gmax) then
                    wu = (dbdz2-gmax)/(dbdz2-dbdz1)
                    hmxl(i,jp1)=(1.0-wu)*zk2 + wu*zk1
                    goto 2401
                endif
                dbdz1 = dbdz2
                zk1   = zk2
2400         continue
             hmxl(i,jp1) = -zgrid(i,kmtijp1)*c100
         else
             hmxl(i,jp1) = -zgrid(i,kmtijp1)*c100
         endif  ! (gmax .gt. 0)
2401     continue
 
         else
             hmxl(i,jp1) = c0
         endif ! (kmtijp1  .gt. 0)
2405  continue
      endif   ! (j .lt. jerow)
 
c-------------------------------------------------------------------- 
c     zero out on first land row
c-------------------------------------------------------------------- 
 
      if (j.eq.1) then
         do 2410 i=1,imt
            hmxl(i,1) = c0
 2410    continue
      endif

# ifdef convectout
c KZ 1999/06/22
c Adding hmxlacc code to accumulate ML depth for time-averaging later
c in ccc_time_average.F
c

      do 2430 i = 1,imt
         hmxlacc(i,j) = hmxlacc(i,j) + hmxl(i,j)
 2430 continue

# endif  /* convectout */
c   
c   
#endif
#include "fini.h"
      R_FINI_
      return
      end
c
c
c--------------------------------------------------------------------------
c    $Id: kmix.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
