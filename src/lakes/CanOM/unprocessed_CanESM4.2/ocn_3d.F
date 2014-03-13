#include "CPP_I"
#include "CPP_I_ocean"
      subroutine ocean_3d(iaver,nsteps)
#include "top.h"
#include "ocean.h"
#include "mpi_ocean.h"
#include "surface.h"
#include "timer.h"

c#ifdef solar_penetr   
# if !defined biotic 
#include "solarpenetr.h"   
#endif 
 
#ifdef biotic
#include "bioqsol.h"           /* dayl, [tod, dawn]  */
#include "biosource.h"         /* radtohr            */
c
#include "carbon_daily.h"
c
#endif


      integer iaver, nsteps
      integer loop, i, j, ndiskx

c#ifdef solar_penetr   
# if !defined biotic 
      real    gd, gd2, gd3, argdayl, argdayla  
      integer k  
# ifdef solar_penetr_diel_phys   
      real    tod0  
      integer nn  
# endif    
# endif /* !biotic */ 
c#endif  /* solar_penetr */  
 
#ifdef biotic
      real    gd, gd2, gd3, argdayl, argdayla
      integer k
# ifdef bio_job_53tsteps
      integer nend
# endif
# ifdef bio_diel_dt
      real    tod0
      integer nn
# endif
#endif

      R_START_
#include "start.h"  /* This contains executable statements */
c      write(6,*) 'start coupler_time_average_initialize'

#ifdef coupler_cgcm
c-----------------------------------------------------------------------
c      initialize time average fields when running in MPI mode
c-----------------------------------------------------------------------
       call coupler_time_average_initialize
#endif

c      write(6,*) 'finish coupler_time_average_initialize'
 
c#ifdef solar_penetr   
# if !defined biotic 
 
# ifdef solar_penetr_diel_phys 
c----------------------------------------------------------------------- 
c      calculate array of local time for all timesteps 
c                                             within a coupling interval 
c----------------------------------------------------------------------- 
 
 
        do nn = 1,nsteps 
 
c time of day in GMT time 
c 
           tod0 = real(nn) * (24.0/nsteps) 
 
           do i=1,imtm2  
 
c local time of day  
c 
              tod(i,nn) = mod( xt(i)*(24.0/360.0) + tod0 , 24.0 )  
 
           enddo 
 
#  ifdef cyclic 
           tod(imtm1,nn) = tod(1,nn) 
           tod(imt  ,nn) = tod(2,nn) 
#  endif 
        enddo 
 
c nstepsday is numbers of timestes per day 
c 
        nstepsday = nsteps 
 
# endif  /* solar_penetr_diel_phys */ 
 
 
c reset arrays for current-day daily means 
c 
        do j=1,jmt 
           do i=1,imt 
              bkt_cdav(i,j) = c0 
           enddo 
        enddo 
 
#endif /* !biotic */ 
c#endif  /* solar_penetr */  


#ifdef biotic

# ifdef bio_diel_dt
c-----------------------------------------------------------------------
c      calculate array of local time for all timesteps
c                                             within a coupling interval
c-----------------------------------------------------------------------

        do nn = 1,nsteps

c time of day in GMT time
c
           tod0 = real(nn) * (24.0/nsteps)

           do i=1,imtm2

c local time of day
c
              tod(i,nn) = mod( xt(i)*(24.0/360.0) + tod0 , 24.0 )

           enddo
#  ifdef cyclic
           tod(imtm1,nn) = tod(1,nn)
           tod(imt  ,nn) = tod(2,nn)
#  endif
        enddo

c nstepsday is numbers of timestes per day
c
        nstepsday = nsteps

# endif  /* bio_diel_dt */


c reset arrays for current-day daily means
c
        do j=1,jmt
           do i=1,imt

              bts_cdav(i,j) = c0
              bns_cdav(i,j) = c0

#ifdef kzday
              if ((i.eq.96).and.(j.eq.48)) then
                 write(*,*)'ocn3dr bts: i96j48   = '
     $             ,itt,nsteps,bts_cdav(96,48),  bts_pdav(96,48)
                 write(*,*)'ocn3dr bns: i96j48   = '
     $             ,itt,nsteps,bns_cdav(96,48),  bns_pdav(96,48)
              endif
#endif

              do k=1,km

                 bkt_cdav(i,j,k) = c0
                 bkt_cdavo(i,j,k) = c0
#ifdef kzday
                 if ((i.eq.96).and.(j.eq.48).and.(k.eq.1)) then
                    write(*,*)'ocn3dr bkt: i96j48k1 = '
     $                ,itt,nsteps,bkt_cdav(96,48,1),bkt_pdav(96,48,1)
                 endif
#endif

              enddo
           enddo
        enddo

#endif   /* biotic */

c-----------------------------------------------------------------------
c     start the time step loop
c-----------------------------------------------------------------------

      do 3400 loop=1,nsteps 

c     write(6,*) 'ocn_3d loops', loop
c     call flush (6)
c-----------------------------------------------------------------------
c       update timestep counter, set corresponding model time, and set
c       all time dependent logical switches to determine program flow
c-----------------------------------------------------------------------

        call tmngr3(loop,nsteps)
c     write(6,*) 'ocn_3d after tmngr3'


c-----------------------------------------------------------------------
c       adjust various quantities for normal/mixing timesteps
c-----------------------------------------------------------------------

        mxpas2 = .false.
        eots   = .true.
        if (mixts) then
          if (eb) eots = .false.
          c2dtts = dtts
          c2dtuv = dtuv
          c2dtsf = dtsf
          do 2700 j=1,jmt
            do 2690 i=1,imt
              p(i,j,2) = p(i,j,1)
2690        continue
2700      continue
        else
          c2dtts = c2*dtts
          c2dtuv = c2*dtuv
          c2dtsf = c2*dtsf
        endif
c
c-----------------------------------------------------------------------
c       update  pointers (indices) to tau-1, tau, & tau+1 discs
c-----------------------------------------------------------------------

        ndiskb = mod(itt+2,ntlev) + 1
        ndisk  = mod(itt  ,ntlev) + 1
        ndiska = mod(itt+1,ntlev) + 1

 2800   continue

c       WGL  this is where the code re-continues after EB step

c-----------------------------------------------------------------------
c       the memory slab window is "ntau" time levels deep.
c       set time pointers (indices) for the memory slab window.
c       (note: these pointers (indices) are distinct from the disc
c        pointers (indices) .)
c       nc = current tau, np = tau + 1, nm = tau - 1
c       note: np is currently not used since tau+1 data is stored in
c       the buffer slab "ta, ua, va"
c-----------------------------------------------------------------------

        nm = mod(itt+1,ntau) + 1
        nc = mod(itt  ,ntau) + 1
        np = mod(itt+2,ntau) + 1
        

c-----------------------------------------------------------------------
c       compute surface kinematic momentum and tracer fluxes 
c                               for the entire ocean surface on
c       "u-" and "t-" grids. note that the fluxes are kept the same
c       for the second pass of a mixed time step.
c-----------------------------------------------------------------------
        
c       if (.not.mxpas2)  call sflx2      
c       call sflx2


c#ifdef solar_penetr 
# if !defined biotic 
 
c KZ 2005 calculate solar declination decl then compute  
c           dayl - daylength 
# ifdef solar_penetr_diel_phys 
c           dawn - local time of sunrise 
# endif 
 
 
c calculate solar declination for the day 
c 
        gd  = (osdy-1.0) * (2.0*pic/365.0) 
        gd2 = 2.0*gd 
        gd3 = 3.0*gd 
 
c declination in radians 
c 
        decl = 0.006918 - 0.399912*cos(gd)  + 0.070257*sin(gd) 
     $                  - 0.006758*cos(gd2) + 0.000907*sin(gd2) 
     $                  - 0.002697*cos(gd3) + 0.001480*sin(gd3) 
         
 
# ifdef solar_penetr_diel_phys 
 
c ntod is current timestep within the day 
c 
        ntod = loop 
 
# endif 
 
c calculate daylength ================================================== 
 
        do j=1,jmtm1 
 
           argdayl = -tan(yt(j)/radian) * tan(decl) 
 
c make sure argdayl is between -1.0 and 1.0 
c 
           argdayla = sign(1.0,argdayl) * min(1.0,abs(argdayl)) 
 
           dayl(j) = radtohr * acos( argdayla ) 
 
# ifdef solar_penetr_diel_phys 
           dawn(j) = (24.0 - dayl(j)) * 0.5 
# endif 
 
        enddo 
 
c now for the north pole: adjust yt from 90.00 to 89.99 for this calculation 
c 
        argdayl = -tan((yt(jmt)-0.01)/radian) * tan(decl) 
 
c make sure argdayl is between -1.0 and 1.0 
c 
        argdayla = sign(1.0,argdayl) * min(1.0,abs(argdayl)) 
 
        dayl(jmt) = radtohr * acos( argdayla ) 
 
# ifdef solar_penetr_diel_phys 
        dawn(jmt) = (24.0 - dayl(jmt)) * 0.5 
# endif 
         
# endif /* !biotic */ 
c#endif  /* solar_penetr */  


#ifdef biotic

c KZ 2005 calculate solar declination decl then compute
c           dayl - daylength
# ifdef bio_diel_dt
c           dawn - local time of sunrise
# endif

c calculate solar declination for the day
c
        gd  = (osdy-1.0) * (2.0*pic/365.0)
        gd2 = 2.0*gd
        gd3 = 3.0*gd

c declination in radians
c
        decl = 0.006918 - 0.399912*cos(gd)  + 0.070257*sin(gd)
     $                  - 0.006758*cos(gd2) + 0.000907*sin(gd2)
     $                  - 0.002697*cos(gd3) + 0.001480*sin(gd3)


# ifdef bio_diel_dt

c ntod is current timestep within the day
c
        ntod = loop

# endif

c calculate daylength ==================================================

        do j=1,jmtm1

           argdayl = -tan(yt(j)/radian) * tan(decl)

c make sure argdayl is between -1.0 and 1.0
c
           argdayla = sign(1.0,argdayl) * min(1.0,abs(argdayl))

           dayl(j) = radtohr * acos( argdayla )

# ifdef bio_diel_dt
           dawn(j) = (24.0 - dayl(j)) * 0.5
# endif
        enddo

c now for the north pole: adjust yt from 90.00 to 89.99 for this calculation
c
           argdayl = -tan((yt(jmt)-0.01)/radian) * tan(decl)

c make sure argdayl is between -1.0 and 1.0
c
           argdayla = sign(1.0,argdayl) * min(1.0,abs(argdayl))

           dayl(jmt) = radtohr * acos( argdayla )

# ifdef bio_diel_dt
           dawn(jmt) = (24.0 - dayl(jmt)) * 0.5
# endif


#endif  /* biotic */

c-----------------------------------------------------------------------
c     WGL May 14, 2002 initialize diagnostic quantities calls used to be here
 
c-----------------------------------------------------------------------
c       cycle chunks of slabs from disk into the memory slab window.
c       perform calculations then cycle chunks back to disk. on tracer
c       averaging or diagnostic time steps, allow only one chunk of
c       "jmt-2" slabs ... otherwise arbitrary chunk sizes are allowed.
c-----------------------------------------------------------------------
 
        TMR_START(tmrA(iPSTEP))
c       write(6,*) 'ocn_3d before call p_step'
        call p_step
c       write(6,*) 'ocn_3d after call p_step'
        TMR_END(tmrA(iPSTEP))

#ifdef prnt_scans
        if (eots .and. stdout > 0) then
           write(stdout,966) itt,mscan
  966      format(' At timestep ',i8,' congr5 took ',i5,' scans')
        endif
#endif

c-----------------------------------------------------------------------
c       construct the vorticity
c-----------------------------------------------------------------------

c       write(6,*) 'ocn_3d before vort'
 
        TMR_START(tmrA(iVORT))
           call vort
        TMR_END(tmrA(iVORT))

c-----------------------------------------------------------------------
c       solve for stream function using 5pt conjugate gradient solver
c-----------------------------------------------------------------------


        
        TMR_START(tmrA(iCG))
           call congr5
        TMR_END(tmrA(iCG))

#if defined biotic || defined bioticOCMIP2 || defined cfc1112
# ifdef holefilling_global
        TMR_START(tmrA(iHOLEFILL))
           call holefill_glob
        TMR_END(tmrA(iHOLEFILL))
# endif
#endif  /* biotic OR bioticOCMIP2 OR cfc1112 */

c-----------------------------------------------------------------------
c       calculate the remaining diagnostics outside the parallel
c-----------------------------------------------------------------------

#ifdef diag_surf_press

        if (eots) call diag2a
#endif

# ifdef topostress
        if (restts .ne. 0.0) then

c       relax streamfunction toward the solution given by topographic
c       stress

          gamma = secday*c2dtsf/restts
          do 3240 j=1,jmt
            do 3241 i=1,imt
              p(i,j,1) = p(i,j,1) + gamma * (tsp(i,j) - p(i,j,2))
3241        continue
3240      continue

        endif

# endif

c-----------------------------------------------------------------------
c       accumulate barotropic stream function and compute time averages
c       at selected timesteps         
c-----------------------------------------------------------------------
 
c       write(6,*) 'ocn_3d before eots timavenomult'
        if (eots) then
        TMR_START(tmrA(iTIMAV_NOMLT))
           call time_average_no_mult
        TMR_END(tmrA(iTIMAV_NOMLT))
        endif

c-----------------------------------------------------------------------
c       if this is the end of the 1st pass of an euler backward timestep
c       set the input disc units so that the proper levels are fetched
c       on the next pass. the output for the 2nd pass will be placed on
c       the "ndiska" unit. return to the top to do the 2nd pass.
c-----------------------------------------------------------------------

        if (mixts .and. eb) then
           eots   = .true.
           mixts  = .false.
           mxpas2 = .true.
           ndiskx = ndiskb
           ndiskb = ndisk
           ndisk  = ndiska
           ndiska = ndiskx
           go to 2800
        endif

c-----------------------------------------------------------------------
c       if this is the end of the 2nd pass of an euler backward timestep
c       transfer data which was temporarily written to "ndiskx" to its
c       final destination (the original "ndiska")
c-----------------------------------------------------------------------

        if (mxpas2) then
          ndiska = ndisk
          ndisk  = ndiskb
c
          do 3300 j=1,jmt 
            call oget2(ndiskx, buffer, j)
            call oput2(ndiska, buffer, j)
3300      continue
        endif

c-----------------------------------------------------------------------
c       after everything is complete for this time step, update the
c       stream functions & control block on disk. also, set "first"
c       to .false.
c-----------------------------------------------------------------------

        if (loop .eq. 1) first = .false.
 

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_18_2005_begin
c     output diagnostic to examine tidal mixing problems
cwjm14nov03begin tidal_mixing
c      do k=1,km
c        do j=1,jmt
c          do i=1,imc
c            if(tidal(i,j,k).gt.0)write(63,*)i,j,k,tidal(i,j,k)
c          enddo
c        enddo
c      enddo
c      stop
cwjm14nov03end tidal_mixing
c     WGL Aug_18_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG


3400  continue

c     write(6,*) 'exit loop 3400'
c     call flush (6)

c#ifdef solar_penetr 
# if !defined biotic 
       
c arrays for previous-day daily means are ready 
c 
      do j=1,jmt 
         do i=1,imt 
            bkt_pdav(i,j) = bkt_cdav(i,j) / nsteps 
         enddo 
      enddo 
 
# endif /* !biotic */ 
c#endif  /* solar_penetr */  


#ifdef biotic

c arrays for previous-day daily means are ready
c
        do j=1,jmt
           do i=1,imt

              bts_pdav(i,j) = bts_cdav(i,j) / nsteps
              bns_pdav(i,j) = bns_cdav(i,j) / nsteps

# ifdef kzday
              if ((i.eq.96).and.(j.eq.48)) then
                 write(*,*)'ocn3di bts: i96j48   = '
     $             ,itt,nsteps,bts_cdav(96,48),  bts_pdav(96,48)
                 write(*,*)'ocn3di bns: i96j48   = '
     $             ,itt,nsteps,bns_cdav(96,48),  bns_pdav(96,48)
              endif
# endif
              do k=1,km

                 bkt_pdav(i,j,k) = bkt_cdav(i,j,k) / nsteps
                 bkt_pdavo(i,j,k) = bkt_cdavo(i,j,k) / nsteps
# ifdef kzday
                 if ((i.eq.96).and.(j.eq.48).and.(k.eq.1)) then
                    write(*,*)'ocn3di bkt: i96j48k1 = '
     $                ,itt,nsteps,bkt_cdav(96,48,1),bkt_pdav(96,48,1)
                 endif
# endif

              enddo
           enddo
        enddo

#endif  /* biotic */

#ifdef kzday
        write(*,*)'ocn3d bkt: i96j48k1 = '
     $       ,itt,nsteps,bkt_cdav(96,48,1),bkt_pdav(96,48,1)
        write(*,*)'ocn3d bts: i96j48   = '
     $       ,itt,nsteps,bts_cdav(96,48),  bts_pdav(96,48)
        write(*,*)'ocn3d bns: i96j48   = '
     $       ,itt,nsteps,bns_cdav(96,48),  bns_pdav(96,48)
#endif

c     write(6,*) ' end of ocn_3d'

#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: ocn_3d.F,v 1.2 2009/06/30 21:32:28 acrngcm Exp $
c--------------------------------------------------------------------------
