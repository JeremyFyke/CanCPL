#include "CPP_I"
#include "CPP_I_ocean"

      subroutine diag2a
#include "top.h"

#ifdef diag_surf_press
c
c   WGL May 15/00 diag2a is used to calculate and sum diagnosed
c                 surface pressure gradients
c
c=======================================================================
c
c     calculate & print diagnostics outside parallel region
c
c=======================================================================
c
# include "param.h"
# ifdef testcfl
#  include "ccfl.h"
# endif
# include "ccc_time_avg.h"
# include "cdiag.h"
# include "chmix.h"
# include "coord.h"
# include "cprnts.h"
# include "cregin.h"
# include "ctmngr.h"
# include "cvbc.h"
# include "cvmix.h"
# include "docnam.h"
# include "emode.h"
# include "grdvar.h"
# include "iounit.h"
# include "levind.h"
# include "scalar.h"
# include "switch.h"
c
c     WGL April 8/02 temporary variables added for
c     averaging surface pressure gradient
      real dpsdx(imt,jmt), dpsdy(imt,jmt)

c     spx   = the x change (longitudinal) in surface pressure
c             spx(i,j) is defined midway between xu(i) & xu(i+1)
c     spy   = the y change (latitudinal) in surface pressure
c             spy(i,j) is defined midway between yu(j) & yu(j+1)
c     sperr = the closed line integral around a "t" grid box
c             it is a measure of the error in reconstructing the
c             surface pressure.
c
c             note: the actual surface pressure is not reconstructed
c                   here. it can be constructed by assuming an
c                   arbitrary value at some "u" point on the grid and
c                   and adding "spx" & "spy" along paths to build
c                   surface pressure values relative to the arbitrary
c                   starting value.
c                   using the congrad5pt option, the error is due to
c                   "crit" & truncation due to the 5 pt operator. 

      real scrx(imt), scry(imt)
      real spx(imt,jmt), spy(imt,jmt), sperr(imt,jmt)
      equivalence (spx,res), (spy,fdir), (sperr,gdir)

      integer i, j, kz
      real fxa, r2dtuv, f3, diag3, diag4, dubdt, dvbdt, surfpx, surfpy
      

c-----------------------------------------------------------------------
c     complete and print the integrals, transports & stream function
c
c     add in the external mode part of d/dt for the momentum balance
c     also add in the external mode part of the implicit coriolis term
c     and compute the surface pressure gradients
c-----------------------------------------------------------------------
      R_START_
#include "start.h" /* This contains executable statements */

c---------------------------------------------------
c       initialize surface pressure gradient fields
c---------------------------------------------------

        do 100 j=1,jmt
          do 90 i=1,imt
            spx(i,j)   = c0
            spy(i,j)   = c0
            dpsdx(i,j) = c0
            dpsdy(i,j) = c0
90        continue
100     continue

        fxa = c1

c-----------------------------------------------------------------------
c       on mixing time steps "ptd" has been multiplied by a factor of 2
c       and the time step has to be adjusted also.
c-----------------------------------------------------------------------

        if (mod(itt,nmix) .eq. 1) then
          fxa = p5
        endif
        r2dtuv = c1/c2dtuv

c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c       do 200 j=1,jmt-1
c         atosp = acor*c2*omega*sine(j)
c         f2    = atosp*c2dtuv
c         f3    = c2dtuv/c2dtsf
c         do 190 i=2,imtm1
c           kz = kmu(i,j)
c           if (kz .ne. 0) then
c             diag3 = fxa*(ptd(i+1,j+1,ldb)-ptd(i  ,j,ldb))
c             diag4 = fxa*(ptd(i  ,j+1,ldb)-ptd(i+1,j,ldb))
c             dubdt = (diag3+diag4)*dyu2r(j)*hr(i,j)
c             dvbdt = (diag3-diag4)*dxu2r(i)*hr(i,j)*csur(j)
c             surfpx   = r2dtuv*( dubdt + f3*zu(i,j) + f2*dvbdt)
c             surfpy   = r2dtuv*(-dvbdt + f3*zv(i,j) + f2*dubdt)
c             spx(i,j)   = surfpx
c             spy(i,j)   = surfpy
c    WGL April 8, 2002 Make a copy of the gradient terms for summing
c             dpsdx(i,j) = surfpx
c             dpsdy(i,j) = surfpy
c           endif
c190      continue
c200    continue

        f3 = c2dtuv/c2dtsf
        do 200 j=1,jmt-1
          do 190 i=2,imtm1
            kz = kmu(i,j)
            if (kz .ne. 0) then
              diag3 = fxa*(ptd(i+1,j+1,ldb)-ptd(i  ,j,ldb))
              diag4 = fxa*(ptd(i  ,j+1,ldb)-ptd(i+1,j,ldb))
              dubdt = (diag3+diag4)*dyu2r(j)*hr(i,j)
              dvbdt = (diag3-diag4)*dxu2r(i)*hr(i,j)*csur(j)
              surfpx   = r2dtuv*( dubdt + f3*zu(i,j))
              surfpy   = r2dtuv*(-dvbdt + f3*zv(i,j))
              spx(i,j)   = surfpx
              spy(i,j)   = surfpy
c    WGL April 8, 2002 Make a copy of the gradient terms for summing
              dpsdx(i,j) = surfpx
              dpsdy(i,j) = surfpy
            endif
190       continue
200     continue

c-----------------------------------------------------
c       construct spatial changes in surface pressure
c-----------------------------------------------------

        do 300 j=1,jmt-1
          do 280 i=2,imtm1
            scrx(i)  = p5*(spx(i,j) + spx(i+1,j))*csu(j)*dxt(i+1)
            scry(i)  = p5*(spy(i,j) + spy(i,j+1))*dyt(j+1)
280       continue
# ifdef cyclic
          scrx(1)   = scrx(imtm1)
          scrx(imt) = scrx(2)
          scry(1)   = scry(imtm1)
          scry(imt) = scry(2)
# else
          scrx(1)   = c0
          scrx(imt) = c0
          scry(1)   = c0
          scry(imt) = c0
# endif
          do 290 i=1,imt
            spx(i,j)   = scrx(i)
            sperr(i,j) = scry(i)
290       continue
300     continue

        do 320 j=1,jmt-1
          do 310 i=1,imt
            spy(i,j) = sperr(i,j)
310       continue
320     continue

        do 330 i=1,imt
            spy(i,jmt) = spy(i,jmt-1)
            spx(i,jmt) = spx(i,jmt-1)
330     continue

         do 420 j=1,jmt
            do 400 i=1,imt
               sfc_prx_avg(i,j) = sfc_prx_avg(i,j) + dpsdx(i,j)
               sfc_pry_avg(i,j) = sfc_pry_avg(i,j) + dpsdy(i,j)
  400       continue
  420    continue

#endif

#include "fini.h"
      R_FINI_
      return
      end
