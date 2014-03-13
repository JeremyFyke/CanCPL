#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
c
c=======================================================================
c
      subroutine coupler_mpi_initialize

#include "top.h"

# ifdef mpi_ocean
#     include "mpi_ocean.h"
#     include "pconst.h"
# endif

#     include "coupling.h"


      R_START_
#include "start.h"  /* This contains executable statements */

c-----------------------------------------------------------------------
c     initialize the MPI protocol
c-----------------------------------------------------------------------


c     Who am I and how many processes

      call MPI_Comm_rank ( MPI_COMM_WORLD, me, ierr )
      call MPI_Comm_size ( MPI_COMM_WORLD, mpiproc, ierr )

      atm_rank_min = mpiproc
      atm_rank_max = 0
      ocn_rank_min = mpiproc
      ocn_rank_max = 0
      cpl_rank_min = mpiproc
      cpl_rank_max = 0

      !***
      !*** each processor broadcasts its model to all the processors
      !*** in the coupled domain
      !***

      do proc=0,mpiproc-1
        if (proc.eq.me) then
          cmodel = 'cpl'
          icolor = 1
          ikey = 2
        else
          cmodel = 'unk'
        endif

        call MPI_BCAST(cmodel, 3_4, MPI_CHARACTER, proc,
     &                 MPI_COMM_WORLD, ierr)


        select case(cmodel)
        case ('atm')
          atm_rank_min = min(atm_rank_min, proc)
          atm_rank_max = max(atm_rank_max, proc)
        case ('ocn')
          ocn_rank_min = min(ocn_rank_min, proc)
          ocn_rank_max = max(ocn_rank_max, proc)
        case ('cpl')
          cpl_rank_min = min(cpl_rank_min, proc)
          cpl_rank_max = max(cpl_rank_max, proc)
        case default
          if (stdout > 0) then
            write(stdout,*) 'Unknown model '
     &,                      cmodel,' in coupled model domain'
            write(stdout,*) 'Model must be atm, cpl, ocn'
          endif
          call                                    xit('cpl_mpi_init',-1)
        end select

      end do


c
c  Define tasks for point-to-point communications.  Assume the first processor
c  in each modules is the task that will communicate model messages
c

      coupler=cpl_rank_min
      atmos=atm_rank_min
      ocean=ocn_rank_min

      if (me.eq.coupler) ikey = 1
      
c
c Give a model label to all the processors
c
      member(:) = ' '
      member(:) = 'unknown '
      do proc=0,mpiproc-1
       if ((proc.le.cpl_rank_max).and.(proc.ge.cpl_rank_min))
     +         member(proc)='coupler '
       if ((proc.le.atm_rank_max).and.(proc.ge.atm_rank_min))
     +         member(proc)='atmos   '
       if ((proc.le.ocn_rank_max).and.(proc.ge.ocn_rank_min))
     +         member(proc)='ocean   '
      enddo

      call MPI_COMM_SPLIT(MPI_COMM_WORLD,icolor,ikey,
     &                    OCN_COMMWRLD,IERR)

           
#include "fini.h"
      R_FINI_
      return
      end
#endif
