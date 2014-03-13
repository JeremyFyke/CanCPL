#include "CPP_I"
#include "CPP_I_ocean"

      subroutine tmngr3(loop,nsteps)
#include "top.h"

#include "param.h"
#include "accel.h"
#include "ctmngr.h"    
#include "scalar.h"
#include "switch.h"

      integer loop, nsteps

      R_START_
#include "start.h"  /* This contains executable statements */
c     increment timestep counter and update timestamp(s)

      itt    = itt + 1

      ossc = ossc + dtts * dtxcel(1)
      obsc = obsc + dtts * dtxcel(km)

      call timeck(osyr,osdy,ossc,0)
      call timeck(obyr,obdy,obsc,0)

c     convert compact timestamp to expanded timestamp values
c     (for surface values only)

      call ctm2etm(osyr,osdy,ossc,
     1             eyear,emon,eday,ehour,emin,esec)

      years  = osyr + (osdy-1.0)/365.0 + ossc/86400.0/365.0

c--------------------------------------------------------------------
c     Is time-mixing (Euler backward step) to be done at this time step? 
c        * Test on nmix relative to itt
c--------------------------------------------------------------------
 
      if ( (mod(itt,nmix ).eq.1).OR.(nmix.eq.1) ) then
         mixts = .true. 
      else
         mixts = .false.
      endif

c--------------------------------------------------------------------
c     Is it time to stop yet ?
c--------------------------------------------------------------------
 
      if (loop .eq. nsteps) then
         last = .true.
      else
         last = .false.
      endif

#include "fini.h"
      R_FINI_
      return
      end
