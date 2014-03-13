#include "CPP_I"
#include "CPP_I_ocean"
#ifndef new_eos

      subroutine state (t, s, rho)
#include "top.h"

c=======================================================================
c
c     state computes one row of normalized densities by using a 3rd
c     order polynomial fit to the knudsen formula, for each level
c     subtract normalizing constants from temperature and salinity
c     and compute polynomial approximation of knudsen density.
c
c     note.. for precision purposes, there is a depth dependent
c     constant subtracted from the density returned by this routine.
c     so... this routine should be used only for horizontal gradients
c     of density.
c
c     inputs:
c
c     t = the input row of temperatures
c     s = the input row of salinities (units: (ppt-35)/1000)
c
c     output:
c
c     rho = normalized densities
c
c=======================================================================

#include "param.h"

      real t(imt,km), s(imt,km), rho(imt,km)
      real temp(imt,km)
 
      common /cstate/ to(km), so(km), c(km,9)

c     kmix vertical mixing scheme requires reference sigma profile

#ifdef kmix
     $,               sigo(km)
#endif

      real            to,     so,     c
#ifdef kmix
     $,               sigo
#endif
      integer ind

c WGL March 12/03 moved to blkdta.F

c#if defined model192x96v5 || defined model192x96l29_3x3v2
c#  include "dncoef.192x96v5.h"
c#endif
c#ifdef model192x96l33v1
c#  include "dncoef.192x96l33v1.h"
c#endif

c-----------------------------------------------------------------------
c     statement function
c-----------------------------------------------------------------------

      real dens, tq, sq, tref, sref, beta, alpha, gravmks
      integer k, i, j, m, l
      dens (tq, sq, k) = (c(k,1) + (c(k,4) + c(k,7)*sq)*sq +
     $                   (c(k,3) + c(k,8)*sq + c(k,6)*tq)*tq)*tq +
     $                   (c(k,2) + (c(k,5) + c(k,9)*sq)*sq)*sq

c-----------------------------------------------------------------------
      R_START_
#include "start.h"  /* This contains executable statements */

c     because the Unesco equation of state is not valid below -2C, the
c     minimum temperature is set to -2C here for the first "ktchk"
c     vertical levels (see "param.h")

      do 50 k=1,ktchk
        do 40 i=1,imt
#ifdef mintemp_opt
          temp(i,k) = max(t(i,k),-2.0)
#else
          if (t(i,k).lt.-2.) then
            temp(i,k) = -2.
          else
            temp(i,k) = t(i,k)
          endif
#endif
  40    continue
  50  continue
      if (ktchk .lt. km) then
        do 70 k=ktchk+1,km
          do 60 i=1,imt
            temp(i,k) = t(i,k)
  60      continue
  70    continue
      endif
 
      do 100 k=1,km
        do 90 i=1,imt
          rho(i,k) = dens (temp(i,k)-to(k), s(i,k)-so(k), k)
90      continue
100   continue

#include "fini.h"
      R_FINI_
      return

      entry statec (t, s, rho, ind)

c=======================================================================
c
c     statec computes, for one row, the normalized densities by using
c     a 3rd order polynomial fit to the knudsen formula. For
c     purposes of checking vertical stability between adjacent
c     levels, the reference depth for pressure dependence in
c     the knudsen formula must be held constant. that level is
c     determined by "ind".
c
c     inputs:
c
c     t   = the input row of temperatures
c     s   = the input row of salinities (units: (ppt-35)/1000)
c     ind = 1 for comparing levels 1 to 2, 3 to 4, etc.
c           (coefficients for the lower of the 2 levels are used)
c           2 for comparing levels 2 to 3, 4 to 5, etc.
c           (coefficients for the lower of the 2 levels are used)
c
c     output:
c
c     rho = normalized densities
c
c=======================================================================

      if (ind .lt. 1 .or. ind .gt. 2) then
        if (stdout > 0) write (stderr,99)
        stop '1 statec'
      endif

c     because the Unesco equation of state is not valid below -2C, the
c     minimum temperature is set to -2C here for the first "ktchk"
c     vertical levels (see "param.h")

      do 150 k=1,ktchk
        do 140 i=1,imt
#ifdef mintemp_opt
          temp(i,k) = max(t(i,k),-2.0)
#else
          if (t(i,k).lt.-2.) then
            temp(i,k) = -2.
          else
            temp(i,k) = t(i,k)
          endif
#endif
 140    continue
 150  continue
      if (ktchk .lt. km) then
        do 170 k=ktchk+1,km
          do 160 i=1,imt
            temp(i,k) = t(i,k)
 160      continue
 170    continue
      endif

      do 200 l=1,km,2
        if (ind .eq. 1) then
          k = min(l+1,km)
        else
          k = l
        endif
        do 190 i=1,imt
          rho(i,l) = dens (temp(i,l)-to(k), s(i,l)-so(k), k)
190     continue
200   continue

      do 300 l=2,km,2
        if (ind .eq. 1) then
          k = l
        else
          k = min(l+1,km)
        endif
        do 290 i=1,imt
          rho(i,l) = dens (temp(i,l)-to(k), s(i,l)-so(k), k)
290     continue
300   continue
#include "fini.h"
      R_FINI_
      return
   99 format(/' error => bad "ind" in statec: ind =',i10)
      end


      subroutine statei (t,s,rho)
#include "top.h"

#ifdef isopycmix

c-----------------------------------------------------------------------
c     "statei" computes one row of normalized densities for each
c     isopycnal reference pressure level by using a 3rd order
c     polynomial fit to the equation of state. for each isopycnal
c     reference pressure level, the same reference potential temperature,
c     reference salinity and expansion coefficient values are used at
c     all of the vertical levels. this subroutine is used only if
c     "isopycmix" is defined.
c
c     inputs:
c      t  = the input row of temperatures
c      s  = the input row of salinities (units: (ppt-35)/1000)
c
c     output:
c      rho = normalized densities. the third dimension of "rho"
c            corresponds to the number of isopycnal reference pressure
c            levels, i.e., "nrpl".
c
c     written by: gokhan danabasoglu
c     date: may 28, 1993
c-----------------------------------------------------------------------

#include "param.h"
#include "cisop.h"

      real rho(imt,km,nrpl),s(imt,km),t(imt,km),temp(imt,km)

      common /cstate/ to(km), so(km), c(km,9)

c     kmix vertical mixing scheme requires reference sigma profile
#ifdef kmix
     $,               sigo(km)
#endif

      real to, so, c
#ifdef kmix
     $,               sigo
#endif
      real dens, tq, sq, tref, sref
      integer k, i, m
      
c     polynomial approximation function for density

      dens (tq,sq,k) = (c(k,1)+(c(k,4)+c(k,7)*sq)*sq +
     >                 (c(k,3)+c(k,8)*sq+c(k,6)*tq)*tq)*tq +
     >                 (c(k,2)+(c(k,5)+c(k,9)*sq)*sq)*sq

      R_START_
#include "start.h"  /* This contains executable statements */
c
c     because the Unesco equation of state is not valid below -2C, the
c     minimum temperature is set to -2C here for the first "ktchk"
c     vertical levels (see "param.h")
c
      do 50 k=1,ktchk
        do 40 i=1,imt
#ifdef mintemp_opt
          temp(i,k) = max(t(i,k),-2.0)
#else
          if (t(i,k).lt.-2.) then
            temp(i,k) = -2.
          else
            temp(i,k) = t(i,k)
          endif
#endif
  40    continue
  50  continue
      if (ktchk .lt. km) then
        do 70 k=ktchk+1,km
          do 60 i=1,imt
            temp(i,k) = t(i,k)
  60      continue
  70    continue
      endif

c     compute the densities for each isopycnal reference pressure level

      do 200 m=1,nrpl
        tref = to(krplin(m))
        sref = so(krplin(m))
        do 190 k=1,km
          do 180 i=1,imt
            rho(i,k,m) = dens (temp(i,k)-tref,s(i,k)-sref,krplin(m))
 180      continue
 190    continue
 200  continue

#endif

#include "fini.h"
      R_FINI_
      return
      end

      subroutine statekpp ( t  , s    , 
     $                      rho, dbloc, dbsfc, talpha, sbeta )

#ifdef kmix
#include "top.h"

c-----------------------------------------------------------------------
c     "statekpp" computes for one slab all necessary input arrays 
c     for the kpp mixing scheme based on the mom implementation of 
c     the equation of state ("z-model" version).
c
c     input:
c      t     = the input row of temperatures
c      s     = the input row of salinities  (model units: (ppt-35)/1000)
c
c     output:
c      rho   = potential density of surface layer               (kg/m^3)
c      dbloc = local delta buoyancy at interfaces                (m/s^2)
c      dbsfc = delta buoyancy with respect to surface            (m/s^2)
c      talpha= d(rho)/ d(potential temperature)               (kg/m^3/C)
c      sbeta = d(rho)/ d(salinity)                          (kg/m^3/PSU)
c         
c     related documentation: changes.density
c
c     written by: jan morzel
c     date:       february 10, 1995  (converted from "sigma" version)
c-----------------------------------------------------------------------

#include "param.h"
#include "scalar.h"

c input
      real t(imt,km),        ! potential temperature                 (C)
     $     s(imt,km)         ! salinity                    (model units)

c output
      real rho(imt),         ! potential density of sfc layer   (kg/m^3)
     $     talpha(imt,kmp1), ! d(rho)/ d(pot.temperature)     (kg/m^3/C)
     $     sbeta(imt,kmp1),  ! d(rho)/ d(salinity)          (kg/m^3/PSU)
     $     dbloc(imt,km),    ! local delta buoyancy at interfaces(m/s^2)
     $     dbsfc(imt,km)     ! delta buoyancy w/ respect to sfc  (m/s^2)
c                              note: 0. values at k=1 only needed 
c                              for mixed layer depth computation
c local
      real temp(imt,km),     ! temporary array for temperature       (C)
     $     rhok,             ! density of t(k  ) & s(k  ) at depth k
     $     rhokm1,           ! density of t(k-1) & s(k-1) at depth k
     $     rho1              ! density of t(1  ) & s(1  ) at depth k
c
      common /cstate/ to(km), so(km), c(km,9)
     $,               sigo(km)

      real to, so, c, sigo
      real dens, tq, sq, alpha, beta, gravmks
      integer k, i
c
c     polynomial approximation function for density (same as in "state")
c
      dens (tq, sq, k) = (c(k,1) + (c(k,4) + c(k,7)*sq)*sq +
     $                   (c(k,3) + c(k,8)*sq + c(k,6)*tq)*tq)*tq +
     $                   (c(k,2) + (c(k,5) + c(k,9)*sq)*sq)*sq
c
c     polynomial approximation for alpha 
c
      alpha(tq, sq, k) =  
     $          - c(k,1) - (c(k,4)+c(k,7)*sq)*sq 
     $          - (c2*c(k,3)+c3*c(k,6)*tq)*tq 
     $          - c2*c(k,8)*tq*sq
c
c     polynomial approximation for beta  
c
      beta (tq, sq, k) =
     $            c(k,2) + (c2*c(k,5)+c3*c(k,9)*sq)*sq 
     $          + (c(k,4)+c(k,8)*tq)*tq 
     $          + c2*c(k,7)*tq*sq
      R_START_
#include "start.h"  /* This contains executable statements */
c
c convert gravity from cgs to mks units
c
      gravmks = grav / c100
c
c     because the Unesco equation of state is not valid below -2C, the
c     minimum temperature is set to -2C here for the first "ktchk" 
c     vertical levels (see "param.h")
c
      do 50 k=1,ktchk
        do 40 i=1,imt
#ifdef mintemp_opt
          temp(i,k) = max(t(i,k),-2.0)
#else
          if (t(i,k).lt.-2.) then
            temp(i,k) = -2.
          else
            temp(i,k) = t(i,k)
          endif
#endif
  40    continue
  50  continue
      if (ktchk .lt. km) then
        do 70 k=ktchk+1,km
          do 60 i=1,imt
            temp(i,k) = t(i,k)
  60      continue
  70    continue
      endif
c
c calculate density, alpha, beta in surface layer, and set dbsfc to zero
c
      k=1
        do 100 i=1,imt
          rho(i)      = dens (temp(i,k)-to(k),s(i,k)-so(k), k)
     $                  * 1000. + sigo(k) + 1000.
          talpha(i,k) = alpha(temp(i,k)-to(k),s(i,k)-so(k), k)
     $                  * 1000.
          sbeta(i,k)  = beta (temp(i,k)-to(k),s(i,k)-so(k), k)

          dbsfc(i,k)  = c0
 100    continue
c
c calculate alpha, beta, and gradients in interior layers
c
      do 200 k=2,kmm1
        do 190 i=1,imt
          rhok        = dens (temp(i,k  )-to(k),s(i,k  )-so(k), k)
     $                  * 1000. + sigo(k) + 1000.
          rhokm1      = dens (temp(i,k-1)-to(k),s(i,k-1)-so(k), k)
     $                  * 1000. + sigo(k) + 1000.
          rho1        = dens (temp(i,1  )-to(k),s(i,1  )-so(k), k)
     $                  * 1000. + sigo(k) + 1000.
          talpha(i,k) = alpha(temp(i,k  )-to(k),s(i,k  )-so(k), k)
     $                  * 1000. 
          sbeta(i,k)  = beta (temp(i,k  )-to(k),s(i,k  )-so(k), k)

          dbloc(i,k-1)= gravmks * (1.-rhokm1/rhok)
          dbsfc(i,k  )= gravmks * (1.-rho1  /rhok)

 190    continue
 200  continue
c
c compute arrays for k=km and km+1
c
      do 300 k=km,km
        do 290 i=1,imt
          rhok        = dens (temp(i,k  )-to(k),s(i,k  )-so(k), k)
     $                  * 1000. + sigo(k) + 1000.
          rhokm1      = dens (temp(i,k-1)-to(k),s(i,k-1)-so(k), k)
     $                  * 1000. + sigo(k) + 1000.
          rho1        = dens (temp(i,1  )-to(k),s(i,1  )-so(k), k)
     $                  * 1000. + sigo(k) + 1000.
          talpha(i,k) = alpha(temp(i,k  )-to(k),s(i,k  )-so(k), k)
     $                  * 1000. 
          sbeta(i,k)  = beta (temp(i,k  )-to(k),s(i,k  )-so(k), k)

          dbloc(i,k-1)= gravmks * (1.-rhokm1/rhok)
          dbsfc(i,k  )= gravmks * (1.-rho1  /rhok)
c
c         for k=kmp1, i.e. bottom boundary: in the "z-model" version, 
c         i.e. in a full-depth ocean, these values are not needed  
c         because the mixing coefficients are set to zero at the 
c         sea floor.
c
          talpha(i,k+1) = talpha(i,k)
          sbeta(i,k+1)  = sbeta(i,k)
          dbloc(i,k)    = c0
c
 290    continue
 300  continue
c
#include "fini.h"
      R_FINI_
#endif  
      return
      end
#endif
c--------------------------------------------------------------------------
c    $Id: state.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
