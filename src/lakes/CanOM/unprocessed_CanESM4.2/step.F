#include "CPP_I"
#include "CPP_I_ocean"

      subroutine step (ntask)
#include "top.h"


c
c=======================================================================
c
c     step is called once per timestep. it initializes various
c     quantities and cycles data from tau & tau-1 discs into the memory
c     slab window a row at a time. after prognostic variables are
c     predicted for each row, it writes them out to the tau+1 disc.
c
c=======================================================================
c
c


#include "mpi_ocean.h"
#include "param.h"
#include "cdiag.h"
#include "cccma.h"
#ifdef isopycmix
# include "cisop.h"
#endif
#include "crelax.h"
#include "ctask.h"
#include "ctmngr.h"
#include "cvbc.h"
#include "cvmix.h"
#include "emode.h"
#include "grdvar.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"
#include "slabs.h"
#include "cccslab.h"
#include "switch.h"
#include "temp.h"
#ifdef convectout
# ifdef constvmix
#  include "nconh.h"
# endif /* constvmix */
#endif 

#include "timer.h"

      real ubar(imt), vbar(imt), wwrt(imt,km), wisowrt(imt,km)

      equivalence (w(1,1),wwrt)
#ifdef isopycmix
     >,           (wisop(1,1),wisowrt)
#endif

      integer jst(8), jend(8)
      integer ntask, j, k, i, m
      R_START_
#include "start.h"  /* This contains executable statements */
c
c-----------------------------------------------------------------------
c     set up the starting & ending j rows for this task
c-----------------------------------------------------------------------
c

      if (nnode > 1) then
        jd    = (js_mpi(mynode+1) - js_mpi(mynode))/ntasks
        jsrow = max(1,js_mpi(mynode) + jd*(ntask-1) - 1)
        jerow = js_mpi(mynode) + jd*ntask - 1
        if (ntask == ntasks) jerow = jf_mpi(mynode)
        if (jerow > jmtm1)   jerow = jmtm1
      else if (ntask .ne. 0) then
        jsrow =  jsrowb(ntask)
        jerow =  jerowb(ntask)
      else
        jsrow =  1
        jerow =  jmtm1
      endif

c
c-----------------------------------------------------------------------
c     queue up disk reads
c-----------------------------------------------------------------------
c
#ifdef upwind3
c
c-----------------------------------------------------------------------
c     read  row  "jsrow-1", "jsrow" & "jsrow+1" variables from disk into
c     the memory slab window. save internal modes, construct masks &
c     total velocity for tau & tau-1
c-----------------------------------------------------------------------
c
      jm  = mod(jsrow-1,nslabs) + 1
      jc  = mod(jsrow,  nslabs) + 1
      jp  = mod(jsrow+1,nslabs) + 1

      call getvar (max(1,jsrow-1),jm)
      call getvar (jsrow,  jc)
      call getvar (jsrow+1,jp)
#else
c
c-----------------------------------------------------------------------
c     read  row "jsrow" variables from disk into the memory slab window.
c     save internal modes, construct masks & total velocity for tau &
c     tau-1
c-----------------------------------------------------------------------
c
      jc = mod(jsrow,nslabs) + 1
c
      call getvar (jsrow, jc)
#endif
c
c
      
c=======================================================================
c
c     begin row-by-row computation of prognostic variables within task
c
c=======================================================================
c=======================================================================
c

      do 700 j=jsrow,jerow

c
c-----------------------------------------------------------------------
c       set the memory slab window pointers (indices)
c       jm = southern slab (row j-1, m stands for minus one)
c       jc = central slab  (row j)
c       jp = northern slab (row j+1, p stands for plus one)
c-----------------------------------------------------------------------
c
        jm = mod(j-1,nslabs) + 1
        jc = mod(j  ,nslabs) + 1
        jp = mod(j+1,nslabs) + 1

#ifdef upwind3
c
c-----------------------------------------------------------------------
c       set additional memory slab window pointer (index)
c       jpp = northern most slab (row j+2, p stands for plus one)
c       read row j+2 variables from disk into the memory slab window.
c       save internal modes, construct masks & total velocity for tau &
c       tau-1 then ... compute del**2 quantities for row "j+1"
c-----------------------------------------------------------------------
c
        jpp = mod(j+2,nslabs) + 1
c
        call getvar (j+2, jpp)
#else
c
c-----------------------------------------------------------------------
c       read row j+1 variables from disk into the memory slab window.
c       save internal modes, construct masks & total velocity for tau &
c       tau-1)
c-----------------------------------------------------------------------
c
        call getvar (j+1, jp)
#endif
c
c-----------------------------------------------------------------------
c       initiate writeout of newly computed data from previous row
c       should a copy of the data be saved for off line analysis also?
c-----------------------------------------------------------------------
c
        if (j .gt. jsrow + 1) then
c
          call oput2(ndiska, ta, j-1)
c
        endif
c
c-----------------------------------------------------------------------
c       set all source terms
c-----------------------------------------------------------------------
c
        if (j .ne. jsrow) then
          do 660 k=1,km
            do 650 i=1,imt
              sourcu(i,k) = c0
              sourcv(i,k) = c0
650         continue
660       continue
          do 690 m=1,nt
            do 680 k=1,km
              do 670 i=1,imt
                sourct(i,k,m) = c0
670           continue
680         continue
690       continue
        endif
c

c-----------------------------------------------------------------------
c       set vertical boundary conditions (surface & bottom)
c-----------------------------------------------------------------------
c
        if (j .ne. jsrow) call setvbc (j)
c
c-----------------------------------------------------------------------
c       set vertical mixing coefficients
c-----------------------------------------------------------------------
c
#if defined constvmix
        if (j .ne. jsrow) call cnvmix (j)
# ifdef convectout
c
#  ifndef fullconvect
c KZ 1999/06/14 
c     number of times "vdc" and "vvc" are set to the limit value is
c     collected in "nconxy" 
c
      if (eots) then
        if (j .ne. jsrow) then
          do 750 i=istart,iend
            do 760 k=1,kmt(i,j)
              if (vdc(i,k) .eq. vdclim) then
                nconxy(i,j,k) = nconxy(i,j,k)+1
              endif
 760        continue
 750      continue
        endif
      endif
c
#  endif /* NOT fullconvect */
# endif  /* convectout */
#endif   /* constvmix */

c
c-------------------------------------------------------------
c       vertical "kpp" mixing scheme for momentum and tracers
c-------------------------------------------------------------
c
#ifdef kmix
        call kvmix(j)
#endif   /* kmix */

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c
c     WGL Aug_12_2005_begin
c         LMGmod includes changes from Bill M's MCKmod (inserted into
c         LMDmod) to  deal with tidal mixing
c
cwjm10nov03begin tidal_mixing
#ifdef tidal_mixing
        if (j .ne. jsrow) call tidalmixing (j)
#endif   /* tidal_mixing */
cwjm10nov03end tidal_mixing
c
c     WGL Aug_12_2005_end
c
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c
c       
#ifdef isopycmix
c
c-----------------------------------------------------------------------
c       calculate slopes and set mixing coefficients
c       to orient diffusion of tracers along isopycnal surfaces
c-----------------------------------------------------------------------
c
        call isop0 (j)
c
c-----------------------------------------------------------------------
c     compute the isopycnal mixing velocities
c-----------------------------------------------------------------------
c
        call isop2 (j)
c
#endif
#ifdef testcfl
c
c-----------------------------------------------------------------------
c       monitor velocities at current time level "nc"
c-----------------------------------------------------------------------
c
        call cfl (j)
#endif
c
c     compute the advective coefficients for the "t" grid box. also,
c     calculate the vertical velocities for the "t" grid points.
c
        call hrzdiv (j)
c
c
c-----------------------------------------------------------------------
c       calculate internal mode velocities
c-----------------------------------------------------------------------

c-----------------------------------------------------------------------
c  call clinic for row jmtm1 with north pole
c-----------------------------------------------------------------------

#ifdef USE_TIMERS_jrow
        TMR_START(tmrA(iCLINIC))
#endif

#ifdef northpole
        call clinic (j)
#else
        if (j .ne. jmtm1) call clinic (j)
#endif

#ifdef USE_TIMERS_jrow
        TMR_END(tmrA(iCLINIC))
#endif

c-----------------------------------------------------------------------
c       calculate tracers
c-----------------------------------------------------------------------

#ifdef USE_TIMERS_jrow
        TMR_START(tmrA(iTRACER))
#endif

        call tracer (j)

#ifdef USE_TIMERS_jrow
        TMR_END(tmrA(iTRACER))
#endif

#ifdef holefilling_slab
        call holefill_slab (j)
#endif

c-----------------------------------------------------------------------
c       calculate & print diagnostics on diagnostic timesteps
c-----------------------------------------------------------------------
 
         if (eots .and. (j.ne.jsrow)) then
#ifdef USE_TIMERS_jrow
        TMR_START(tmrA(iTIMAV_SLAB))
#endif

            call time_average_slab (j)

#ifdef USE_TIMERS_jrow
        TMR_END(tmrA(iTIMAV_SLAB))
#endif
         endif

700   continue

c-----------------------------------------------------------------------
c     initiate writeout of newly computed data from row "jerow"
c     should a copy of the data be saved for off line analysis also?
c-----------------------------------------------------------------------

      call oput2(ndiska, ta, jerow)

#ifdef northpole
c
c     calculate new tracer values at north pole
c     first set source terms to zero
c
      if (jerow.eq.jmtm1) then
          do 790 m=1,nt
            do 780 k=1,km
              do 770 i=1,imt
                sourct(i,k,m) = c0
770           continue
780         continue
790       continue

c
c         set the memory slab window pointers (indices)
c
          jm = mod(jmtm1,nslabs) + 1
          jc = mod(jmt  ,nslabs) + 1
c
c         calculate surface boundary conditions
c
          call setvbc (jmt)
c
c
c         set vertical mixing coefficients
c
#ifdef constvmix
          call cnvmix (jmt)
#endif
c
#ifdef kmix
          call kvmix (jmt)
#endif


c-----------------------------------------------------------------------
c         calculate new tracer values at the pole
c-----------------------------------------------------------------------

#ifdef USE_TIMERS_jrow
        TMR_START(tmrA(iTRACERP))
#endif

        call tracerp (jmt)

#ifdef USE_TIMERS_jrow
        TMR_END(tmrA(iTRACERP))
#endif

#ifdef holefilling_slab
        call holefill_slab (jmt)
#endif
c         output to disk

          call oput2(ndiska, ta, jmt)

        if (eots) then
#ifdef USE_TIMERS_jrow
        TMR_START(tmrA(iTIMAV_SLAB))
#endif

           call time_average_slab (jmt)

#ifdef USE_TIMERS_jrow
        TMR_END(tmrA(iTIMAV_SLAB))
#endif
        endif

      endif
#endif

#include "fini.h"
      R_FINI_
      return
920   format (/1x,a47,i3,', ts = ',i7,1x, a32/)
      end
c
c***********************************************************************
c
      subroutine getvar (jrowt, jptr)
#include "top.h"
c
c=======================================================================
c
c     read prognostic variables from row "jrowt" on disk into the
c     memory slab window at position "jptr". set the masks for "jrowt" &
c     save a copy of the internal modes before constructing the full
c     velocity.
c
c=======================================================================
c
#include "param.h"
#include "ctask.h"
#include "emode.h"
#include "grdvar.h"
#include "iounit.h"
#include "levind.h"
#include "slabs.h"
#include "switch.h"
#include "cccslab.h"
#include "mpi_ocean.h"
c
      real ubar(imt), vbar(imt)
      integer jrowt, jptr, jrow, k, i, jpt, m, n
      real diag1, diag0

      R_START_
#include "start.h"  /* This contains executable statements */
c
c     limit size of jrow
c
      jrow = min(jrowt,jmt)
c
c-----------------------------------------------------------------------
c     read slabs from row "jrow" on disk into the memory slab window
c     at row "jptr"
c-----------------------------------------------------------------------
c
c
#ifndef northpole
      if (jrow .lt. jmt) then
#endif
c

c   WGL April 24/02 Cray only code removed

        if (mixts) then
          call oget2(ndisk, bufsl, jrow)
        else
          call oget2(ndiskb, bufsl, jrow)
        endif
        call xfer (bufsl, t(1,1,jptr,nm,1))
        call oget2(ndisk, bufsl, jrow)
        call xfer (bufsl, t(1,1,jptr,nc,1))

c
#ifndef northpole
      endif
#endif
c
c
c-----------------------------------------------------------------------
c     set masks for row "jrow"
c-----------------------------------------------------------------------

      do 100 k=1,km
        do 90 i=1,imt
#ifdef precalc_fm_gm
            fm(i,k,jptr) = fm_arr(i,k,jrow)
            gm(i,k,jptr) = gm_arr(i,k,jrow)
#else
          if (kmt(i,jrow) .ge. k) then
            fm(i,k,jptr) = c1
          else
            fm(i,k,jptr) = c0
          endif
          if (kmu(i,jrow) .ge. k) then
            gm(i,k,jptr) = c1
          else
            gm(i,k,jptr) = c0
          endif
#endif
90      continue
100   continue

c-----------------------------------------------------------------------
c     set pointers (indices) to cycle internal modes
c-----------------------------------------------------------------------

      jpt1 = mod (jrowt+1,numjpt) + 1
      jpt2 = mod (jrowt+2,numjpt) + 1
      jpt  = jpt2
#ifdef upwind3
      jpt3 = mod (jrowt+3,numjpt) + 1
      jpt  = jpt3
#endif
c
c-----------------------------------------------------------------------
c     save a copy of the internal mode velocity from row "jrow"
c     for use
c     in constructing "fvsu" in clinic and diagnostic caluclations
c-----------------------------------------------------------------------
c
      do 200 k=1,km
        do 190 i=1,imt
          uclin(i,k,jpt) = u(i,k,jptr,nc)
          vclin(i,k,jpt) = v(i,k,jptr,nc)
190     continue
200   continue
c
c-----------------------------------------------------------------------
c     add external mode velocity to internal mode velocity for row
c     row "jsrow" (tau & tau-1)
c-----------------------------------------------------------------------
c
      if (jrow .le. jmtm1) then
        do 300 m=1,2
          if (m .eq. 1) then
            n = nc
          else
            n = nm
          endif
          do 270 i=1,imtm1
            diag1   = p(i+1,jrow+1,m) - p(i  ,jrow,m)
            diag0   = p(i  ,jrow+1,m) - p(i+1,jrow,m)
            ubar(i) = -(diag1+diag0)*dyu2r(jrow)*hr(i,jrow)
            vbar(i) =  (diag1-diag0)*dxu2r(i)*hr(i,jrow)*csur(jrow)
270       continue
#ifdef cyclic
c
c         set cyclic boundary conditions
c
          ubar(imt) = ubar(2)
          vbar(imt) = vbar(2)
#endif

          do 290 k=1,km
            do 280 i=1,imu
              u(i,k,jptr,n) = (u(i,k,jptr,n) + ubar(i))*gm(i,k,jptr)
              v(i,k,jptr,n) = (v(i,k,jptr,n) + vbar(i))*gm(i,k,jptr)
280         continue
290       continue
300     continue
      endif
c
#include "fini.h"
      R_FINI_
      return
      end


c--------------------------------------------------------------------------
c    $Id: step.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
