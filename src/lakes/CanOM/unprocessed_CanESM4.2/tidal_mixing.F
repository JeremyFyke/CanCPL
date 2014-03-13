#include "CPP_I"
#include "CPP_I_ocean"
      subroutine tidalmixing (j)

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_12_2005_begin
c         LMGmod includes changes from Bill M's MCKmod (inserted into
c         LMDmod) to  deal with tidal mixing

cwjm13nov03begin tidal_mixing
#ifdef tidal_mixing
 
c=====================================================================
c
c     set up coefficients for vertical diffusion due to tidal mixing,
c     add to previously computed background & kpp vdc

c
c use vdc_tidal =  Gam*q*emix(i,j)*F(k)/(rho_0*N^2(i,j,k))  m^2/sec
c based on 
c     St. Laurent et al. (2002), Simmons et al. (2003)
c     Original dissipation data are from S. R. Jayne
c
c (Note rho_0 above cancels 1/rho_2 in N^2; hence don't need rho_0)
c
c     convert original mks calculation to cgs by (i) importing original
c     mks emix (ii) multiplying rho0N2 to convert to mks (iii) keeping 
c     as cgs length-like quantities zetar, hab, zw, etc. because they
c     appear only as ratios, except (iv) multiplying zetar by c100 where
c     it appears outside the exponential (v) multiplying vdc_tidal by
c     c10000 to convert to cgs at the end
c
c Based on outline provided oy O. Saenko 24sep03
c
c=====================================================================
c
#include "param.h"
#include "cvmix.h"
#include "levind.h"
#include "slabs.h"
#include "temp.h"
#include "coord.h"
#include "grdvar.h"
#include "scalar.h"

c-----------------------------------------------------------------------
c     set parameters
c-----------------------------------------------------------------------
c     WGL Dec 09, 2011 zetar changed to reflect 1000m vertical decay scale
c     zetar = 0.002e-2     ! (1/500 m) inverse vertical decay scale
      zetar = 0.001e-2     ! (1/1000 m) inverse vertical decay scale
      Gam   = 0.2          ! mixing efficiency (Osborn, 1980)
      q     = 0.3333333    ! local dissipation efficiency (St. Laurent & Garrett, 2002) 
      vdc_tidal_max=20.e-4 ! maximum allowed tidal diffusivity (m**2)             
c
c  Calculate rho0N2=rho_0*square of Brunt-Vaisala freq N for tidal mixing formula
c
c         ks=1: compare lev. 1 to 2; 3 to 4; etc.
c         ks=2: compare lev. 2 to 3; 4 to 5; etc.
c
          do 200 ks=1,2
c
c           find density for entire slab for stability determination
c
#ifdef new_eos
            call statec2(t(1,1,jc,nm,1), t(1,1,jc,nm,2), tempik(1,1,1)
     $,                 ks)
#else 
            call statec (t(1,1,jc,nm,1), t(1,1,jc,nm,2), tempik(1,1,1)
     $,                 ks)
#endif
c
c           set to large negative value in topmost land cell to insure instability there
c
                dense = 1.e15
                do 150 i=istart,iend
                  k = kmt(i,j) + 1
                  if (k .le. km) then
                    tempik(i,k,1) = -dense
                  endif
150            continue
c
c               if stable, calculate rho0N2, convert to mks
c                          calculate vdc_tidal, convert to cgs
c               hab = height above bottom
c
                  do 170 k=ks,kmm1,2
                    do 160 i=istart,iend
                      kb=kmt(i,j)
                      if(k.le.kb.and.
     $                  tempik(i,k+1,1).gt.tempik(i,k,1))then
                        rho0N2=-grav*(tempik(i,k,1)-tempik(i,k+1,1))
     $                             *dzwr(k)*c1000
                        hab = zw(k) - zw(kb)
                        zfac = c100*zetar*exp(hab*zetar) 
     $                         /(1.-exp(-zetar*zw(kb)))  
                        vdc_tidal = min(q*Gam*emix(i,j)*zfac/rho0N2,
     $                                  vdc_tidal_max)
# ifdef kmix
                        do 605 m=1,2
                          vdc(i,k,m) = vdc(i,k,m) + vdc_tidal*c10000
605                     continue
# else
                          vdc(i,k)   = vdc(i,k) + vdc_tidal*c10000
# endif
cWGLaug19/05 next line is for debug only
c                      tidal(i,j,k)=vdc_tidal

                      endif
160                continue
170              continue
c
200       continue
c
#endif 
cwjm13nov03end tidal_mixing
      return
      end

c     WGL Aug_12_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c--------------------------------------------------------------------------
c    $Id: tidal_mixing.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
