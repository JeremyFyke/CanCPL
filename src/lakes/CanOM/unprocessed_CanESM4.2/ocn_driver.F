#include "CPP_I"
#include "CPP_I_ocean"
#if !defined coupler_cgcm || defined coupler_sa
      program ocn_driver

c=======================================================================
c
c                CCCMA  Ocean Model (OGCM 3.1) October 2002
c                ==========================================
c
c             A primitive-equation ocean model created by the
c
c             CCCMA CGCM  Model Working Group
c             Canadian Centre for Climate Modelling and Analysis
c             Meteorological Service of Canada
c             c/o  University of Victoria, P.O. Box 1700, STN CSC,
c                  Victoria, B.C., CANADA  V8W 2Y2.
c
c       This model is based upon earlier work (NCOM1.3) from NCAR, which
c       was originally based on work done at GFDL (MOM1.1). For further 
c       historical notes, credits and disclaimers see ocn_init1.F
c
c=======================================================================
#include "top.h"
#include "ocean.h"
#include "surface.h"

#include "timer.h"
#include "mpi_ocean.h"

# ifdef coupler_sa
c
c-------------------------------------------------------------------
c  Add MPI include files and local variable declarations.
c-------------------------------------------------------------------
c
 
#include "coupling.h"
#include "taginfo.h"
 
      integer msg(8)
      integer icount
# endif
      integer iprnt, iaver, iyears, loop, nsteps, ierr, i
      real t1, t2, w1, w2
      character(10) big_ben(3)
      integer date_time(8)
      real elapsed, timef
c
c-----------------------------------------------------------------------
c     initialize the MPI protocol: Always call even when not using mpi
c-----------------------------------------------------------------------
      mynode = 0
      m_top  = 0
c-----------------------------------------------------------------------
c     initialize ocean model with the first part of the initialization
c     that does not rely on parameter/restart info
c-----------------------------------------------------------------------

      R_START_      
#include "start.h"


      call initialize_mpi
      call oinit1

      if (stdout > 0) write(stdout, *) "MPI Ocean: my proc id is: ",
     &     mynode, ' the range of possible id is 0 ->  ', nnode - 1

c     iprnt   -  Turns on/off (1/0) additional printout diagnostics
c     iaver   -  Turns on/off (1/0) averaging code 
c                (The ability to turn averaging off is a future option WL)

# ifdef USE_TIMERS 
      tmrNames(iOCEAN)      = "OCEAN            "
      tmrNames(iALLGATHER)  = "ZTD AllGather    "
      tmrNames(iORD2)       = "ORD2 routine     "
      tmrNames(iBCAST)      = "ORD2 BCAST       "
      tmrNames(iBNDXCHG)    = "Boundary Exchange"
      tmrNames(iJOIN)       = "Join             "
      tmrNames(iOWRT)       = "OWRT             "
      tmrNames(iCG)         = "congr5           "
      tmrNames(iPSTEP)      = "p_step           "
      tmrNames(iTIME_AVE)   = "time average     "
      tmrNames(iVORT)       = "vort             "
      tmrNames(iTIMAV_NOMLT)= "timeavg no_mult  "
#  ifdef biotic
      tmrNames(iSFLX_BIO)   = "sflx3_bio CO2flux"
      tmrNames(iHOLEFILL)   = "holefill_glob    "
#  endif
#  ifdef USE_TIMERS_jrow
      tmrNames(iCLINIC)     = "clinic           "
      tmrNames(iTRACER)     = "tracer           "
      tmrNames(iTRACERP)    = "tracerp          "
      tmrNames(iTIMAV_SLAB) = "timeavg_slab     "
#  endif

      do i = 1,nTimers
        tmrA(i) = TimerDatumCtor(tmrNames(i))
      enddo
# endif

      TMR_START(tmrA(iOCEAN))

      call date_and_time (big_ben(1), big_ben(2), big_ben(3), date_time)
      if (mynode == 0) call convert2wall(date_time, w1)
      call cpu_time(t1)
      iprnt = 0
      iaver = 1

c-----------------------------------------------------------------------
c     input data description, parameters and other restart variables
c-----------------------------------------------------------------------


      call parami
      TMR_START(tmrA(iORD2))
      call ord2
      TMR_END(tmrA(iORD2))
      call timestamp('Reading model parameters and restart')

c-----------------------------------------------------------------------
c     initialize ocean model with the second part of the initialization
c     that requires parameter/restart info
c-----------------------------------------------------------------------

      call oinit2(iprnt)
c-----------------------------------------------------------------------
c     initialize the time averaging fields
c-----------------------------------------------------------------------

      call time_average_initialize

      if (stdout > 0) write(stdout,1042) ntasks
 1042 format("Ocean: reserving", i3, " processors.")


c      WGL June 29/06
c      This code option allows for automatically determining
c      how many iterations is needed in a couple day (nsteps),
c      or leaving it hardwired as in previous OGCMs. Automatic
c      iteration count determination is only available for
c      the coupled model options.                                                                                         
#ifdef coupler_mode 
      nsteps = int((86400./dtts)+0.5)
#else
      nsteps = 1
#endif

# ifdef coupler_sa
      
c-----------------------------------------------------------------------
c     initialize the MPI protocol for coupler
c-----------------------------------------------------------------------

      call coupler_sa_mpi_initialize
      
c   start coupling loop
      
      DO ICOUNT = 1, 999999999

      call Recv_fld (msg, ibuf, coupler, d_msg)
      
      if (msg(1) .ne. 1) go to 999
         ! if break signal is sent from coupler, exit
# endif

c-----------------------------------------------------------------------
c     run the 3D ocean model
c-----------------------------------------------------------------------

*pdir  reserve=ntasks

# ifdef coupler_sa
                  
         call sflx3(tlev1)

#  ifdef abiotic
         call sflx3_abio(tlev1)
#  endif
#  ifdef bioticOCMIP2
         call sflx3_bioOCMIP2(tlev1)
#  endif
#  ifdef biotic
         call sflx3_bio(tlev1)
#  endif

         call ocean_3d(iaver,nsteps)
         call coupler_time_average_gather
         call mpi_out(nsteps)

# endif

# ifndef bio_diag_monthly

#  ifndef coupler_sa


#   ifdef bio_job_50yr
      do 200 iyears=1,50
#   elif defined bio_job_20yr
      do 200 iyears=1,20
#   elif defined bio_job_01yr
      do 200 iyears=1,1
#   else
      do 200 iyears=1,1
#   endif


         rewind 61
         rewind 62
         rewind 71
         rewind 72

#   if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
         rewind 73
         rewind 74
         rewind 75
#   endif
#   ifdef biotic
         rewind 76
#   endif
#   ifdef bioticOCMIP2
         rewind 76
#   endif

#   ifdef  bio_job_01day

         do 100 loop = 1,1

#   elif defined bio_job_02day

         do 100 loop = 1,2

#   elif defined bio_job_53tsteps

         do 100 loop = 1,3

#   elif defined bio_job_05day

         do 100 loop = 1,5

#   elif defined bio_job_01mon

         do 100 loop = 1,31

#   else

         do 100 loop = 1,365

#   endif

            call getsrf(tlev1)
            call sflx3(tlev1,1)

#   ifdef abiotic
            call sflx3_abio(tlev1,1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1,1)
#   endif
#   ifdef biotic
      TMR_START(tmrA(iSFLX_BIO))
            call sflx3_bio(tlev1,1)
      TMR_END(tmrA(iSFLX_BIO))
#   endif
            call ocean_3d(iaver,nsteps)

#   if defined model256x192l29
c     If the T63 L29 stand-alone is run, then since the timesteps are
c     twice a day, run the next timestep without resetting daily forcing.
            call getsrf(tlev1)
            call sflx3(tlev1,0)
            call ocean_3d(iaver,nsteps)
#   endif

#   if defined model256x192l33v1 || defined model256x192l40v1 || defined model256x192l45v1
c     If the T63 L33, L40 or L45 stand-alone is run, and since the timesteps are 4
c     times a day, run the next 3 timesteps without resetting daily forcing.
            call getsrf(tlev1)
            call sflx3(tlev1,0)
            call ocean_3d(iaver,nsteps)
            call getsrf(tlev1)
            call sflx3(tlev1,0)
            call ocean_3d(iaver,nsteps)
            call getsrf(tlev1)
            call sflx3(tlev1,0)
            call ocean_3d(iaver,nsteps)
#   endif

  100    continue

  200 continue
      
#  endif /* NOT coupler_sa */

#  ifdef coupler_sa
      end do   ! icount
      
999   continue
         ! this is the continuation statement accessed from the ICOUNT
         ! loop upon receiving the 5HBREAK message from the coupler.
         
      if (stdout > 0) write(6,*) "MPI Ocean: Exiting "
      
#  endif /* coupler_sa */

c-----------------------------------------------------------------------
c     finish up diagnostics
c-----------------------------------------------------------------------

      call time_average_dump

# endif   /* NO bio_diag_monthly */

# ifdef bio_diag_monthly

#  ifndef mpimode

#   ifdef bio_job_01yr
      do 200 iyears=1,1
#   endif            

#   ifdef bio_job_20yr
         stop'model should run for 1 year only!'
c      do 200 iyears=1,20
#   endif

#   ifdef bio_job_50yr
         stop'model should run for 1 year only!'
c      do 200 iyears=1,50
#   endif

         rewind 61
         rewind 62
         rewind 71
         rewind 72

#   if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
         rewind 73
         rewind 74
         rewind 75
#   endif
#   ifdef biotic
         rewind 76
#   endif
#   ifdef bioticOCMIP2
         rewind 76
#   endif

c BEGIN monthly average loops
c

c JANUARY
c
         do 101 loop = 1,31
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 101     continue


         call time_average_dump
         call time_average_initialize


c FEBRUARY
c
         do 102 loop = 32,59
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 102     continue

         call time_average_dump
         call time_average_initialize


c MARCH
c
         do 103 loop = 60,90
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 103     continue

         call time_average_dump
         call time_average_initialize


c APRIL
c
         do 104 loop = 91,120
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 104     continue

         call time_average_dump
         call time_average_initialize


c MAY
c
         do 105 loop = 121,151
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 105     continue

         call time_average_dump
         call time_average_initialize


c JUNE
c
         do 106 loop = 152,181
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 106     continue

         call time_average_dump
         call time_average_initialize


c JULY
c
         do 107 loop = 182,212
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 107     continue

         call time_average_dump
         call time_average_initialize


c AUGUST
c
         do 108 loop = 213,243
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 108     continue

         call time_average_dump
         call time_average_initialize


c SEPTEMBER
c
         do 109 loop = 244,273
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 109     continue

         call time_average_dump
         call time_average_initialize


c OCTOBER
c
         do 110 loop = 274,304
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 110     continue

         call time_average_dump
         call time_average_initialize


c NOVEMBER
c
         do 111 loop = 305,334
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 111     continue

      call time_average_dump
      call time_average_initialize


c DECEMBER
c
         do 112 loop = 335,365
            nsteps = 1
            call getsrf(tlev1)
            call sflx3(tlev1)
#   ifdef abiotic
            call sflx3_abio(tlev1)
#   endif
#   ifdef bioticOCMIP2
            call sflx3_bioOCMIP2(tlev1)
#   endif
#   ifdef biotic
            call sflx3_bio(tlev1)
#   endif
            call ocean_3d(iaver,nsteps)
 112     continue

      call time_average_dump

 200  continue

#  endif /* NOT mpimode */

#  ifdef mpimode
      end do   ! icount


999   continue
         ! this is the continuation statement accessed from the ICOUNT
         ! loop upon receiving the 5HBREAK message from the coupler.

      write(6,*) "MPI Ocean: Exiting                     "

#  endif

# endif /* bio_diag_monthly */


c-----------------------------------------------------------------------
c     output restart file
c-----------------------------------------------------------------------

      call timestamp('Writing Restart file')
      TMR_START(tmrA(iOWRT))
      call owrt2
      TMR_END(tmrA(iOWRT))

c-----------------------------------------------------------------------
c     documentation info at end of run
c-----------------------------------------------------------------------

      call docmnt (stdout, .true., .true., .true., .true., iprnt)

      if (stdout > 0) write (stdout,23) itt,years
 23   format('finish at itt = ',i10,2x,' years = ', f12.6,/)

      call cpu_time(t2)
      call date_and_time (big_ben(1), big_ben(2), big_ben(3), date_time)
      if (stdout > 0) then
         call convert2wall(date_time,w2)
         write(stdout,'(1x,''Cpu Time in ocean: '',f12.6)') t2 - t1
         write(stdout,'(1x,''Wall Time in ocean: '',f12.6)') w2 - w1
      endif

      if (stdout > 0) write (stdout,'(/,1x,a16)') 'OCEAN MODEL DONE'

      TMR_END(tmrA(iOCEAN))
      if (stdout > 0) then
        TMR_PRINT(stdout)
      endif

      if (stdout > 0) close (unit=stdout,status='keep')

*pdir release

# ifdef coupler_sa
      close(icccri)
      if (mynode == 0) then
        close(icccro)
        close(iunccco)
      endif  
# endif
      
# ifdef using_mpi
      call MPI_Finalize(ierr)
# endif
#include "fini.h"
      R_FINI_
      stop
      end

#endif
