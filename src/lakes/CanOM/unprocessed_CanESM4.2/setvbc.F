#include "CPP_I"
#include "CPP_I_ocean"

      subroutine setvbc (j)
#include "top.h"
c
c
c
c     get for each slab the vertical boundary conditions at the surface
c     and bottom for momentum and tracers, i.e. compute the kinematic
c     fluxes.
c
c     this is a new version of this subroutine, written for the flux 
c     forcing implementation.  to minimize code changes in mom, the slab
c     arrays for fluxes are preserved and receive in this subroutine the
c     proper values from the global flux arrays.
c
c     global kinematic surface fluxes are computed in "sflx.F" on "u"
c     and "t" grids.  in this subroutine, the slab arrays smf and stf 
c     are simply set to these values.  note, that smf and stf have the 
c     same sign and units as the global arrays.
 
c=======================================================================
c
c     compute vertical boundary conditions for clinic & tracer
c
c=======================================================================
c
#include "param.h"
#include "cvbc.h"
#include "levind.h"
#include "scalar.h"
#include "slabs.h"
      integer j, m, i, kz
      real uvmag

      R_START_
#include "start.h"  /* This contains executable statements */
c
c
c----------------------------------------------------------------------
c     Remove the MOM 1.1 code which determines star, because
c     surface data are already in srfbcd.h
c----------------------------------------------------------------------
c
c
c----------------------------------------------------------------------
c     set surface & bottom tracer fluxes
c----------------------------------------------------------------------
c
      do 100 m=1,nt
        do 90 i=2,imtm1
          stf(i,m)   = stft(i,j,m)
          btf(i,m)   = c0
  90    continue
#ifdef cyclic
          stf(  1,m) = stf(imtm1,m)
          stf(imt,m) = stf(    2,m)
          btf(  1,m) = btf(imtm1,m)
          btf(imt,m) = btf(    2,m)
#endif
 100  continue
c
c----------------------------------------------------------------------
c     set surface & bottom stresses
c----------------------------------------------------------------------
c
      do 200 i=2,imtm1
        kz = kmu(i,j)
          smf(i,1) = smfu(i,j,1)
          smf(i,2) = smfu(i,j,2)
c
        if (kz .ne. 0) then
          uvmag    = sqrt(u(i,kz,jc,nm)**2 +v(i,kz,jc,nm)**2)
          bmf(i,1) = cdbot*u(i,kz,jc,nm)*uvmag
          bmf(i,2) = cdbot*v(i,kz,jc,nm)*uvmag
        else
          bmf(i,1) = c0
          bmf(i,2) = c0
        endif
200   continue
c
#ifdef cyclic
c
      do 300 m=1,2
         smf(  1,m) = smf(imtm1,m)
         smf(imt,m) = smf(    2,m)
         bmf(  1,m) = bmf(imtm1,m)
         bmf(imt,m) = bmf(    2,m)
 300  continue
c
#endif
#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: setvbc.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
