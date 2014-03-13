#include "CPP_I"
#include "CPP_I_ocean"

c
c=======================================================================
c
      subroutine mpi_cccprn(datain,ib2,ib3,ib4,ib8,o_tag)

#ifdef coupler_sa
#include "top.h"

c
c     note ocean.data.out is packed!
c
#     include "param.h"
#     include "coord.h"
#     include "cccma.h"
#     include "iounit.h"
      include 'mpif.h'
#     include "coupling.h"
#     include "taginfo.h"
c
      real datain
      integer ib2,ib3,ib4, ib8
      integer  o_tag
c
      real datain(imt,jmt),datout(imc,jmc)
c
      R_START_
#include "start.h"  /* This contains executable statements */

      ibuf(1) = nc4to8("GRID")
      ibuf(2) = ib2
      ibuf(3) = o_tag(2)
      ibuf(4) = ib4
      ibuf(5) = imc
      ibuf(6) = jmc
      ibuf(7) = 0
      ibuf(8) = 1
                                                      
c
      do 130 i = 1,imc
         do 120 j = 1,jmc
            datout(i,j) = datain(i,j)
  120    continue
  130 continue
c
      call Send_fld(datout,ibuf,coupler,o_tag)
c

#include "fini.h"
      R_FINI_
#endif
      return
      end

c
c=======================================================================
c
      subroutine mpi_cc3prn(data3d,ib2,ib3,ib8)
#ifdef coupler_sa
#include "top.h"
c
#     include "param.h"
#     include "coord.h"
      include 'mpif.h'
#     include "coupling.h"
#     include "taginfo.h"
c
      real datain
      integer ib2,ib3,ib4, ib8
      integer   msg(8)
      integer   ibuf(8)
c
      real data3d(imt,jmt,km), datain(imt,jmt)
      R_START_
#include "start.h"  /* This contains executable statements */
c
c      * * * * * *    ib4 is in decimeters!
c
      ibuf(1) = nc4to8("DATA")
      ibuf(2) = 1
      ibuf(3) = 200
      ibuf(4) = 1
      ibuf(5) = 8
      ibuf(6) = 1
      ibuf(7) = 0
      ibuf(8) = 1
c
      msg(1) = km
c
      call Send_fld(msg,ibuf,coupler,d_msg)
c
      do 130 k = 1,km
         ib4 = nint(zt(k) / 10.0+0.1)
         do 120 j = 1,jmt
            do 110 i = 1,imt
               datain(i,j) = data3d(i,j,k)
  110       continue
  120    continue
c
         call mpi_cccprn(datain,ib2,ib3,ib4,ib8,o_data)
c
  130 continue
c
#include "fini.h"
      R_FINI_
#endif
      return
      end



c
c=======================================================================
c
      subroutine coupler_sa_mpi_initialize
#include "top.h"


#ifdef coupler_sa

      include 'mpif.h'
#     include "mpi_ocean.h"
#     include "coupling.h"
#     include "pconst.h"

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
          cmodel = 'ocn'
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
          stop
        end select

      end do


c
c  Define tasks for point-to-point communications.  Assume the first processor
c  in each modules is the task that will communicate model messages
c

      coupler=cpl_rank_min
      atmos=atm_rank_min
      ocean=ocn_rank_min

c
c Give a model label to all the processors
c
      do proc=0,mpiproc-1
       if ((proc.le.cpl_rank_max).and.(proc.ge.cpl_rank_min))
     +         member(proc)='coupler '
       if ((proc.le.atm_rank_max).and.(proc.ge.atm_rank_min))
     +         member(proc)='atmos   '
       if ((proc.le.ocn_rank_max).and.(proc.ge.ocn_rank_min))
     +         member(proc)='ocean   '
      enddo


c     create subroup and communicators for each models internal 
c     communications, note that MPI_COMM_CREATE must be called by
c     all processes in MPI_COMM_WORLD so this must be done by all
c     models consistently and in the same order.


      call MPI_COMM_GROUP(MPI_COMM_WORLD, MPI_GROUP_WORLD, ierr)

C  Adjustments in case we have missing mpi modules
      if (atm_rank_min.gt.atm_rank_max) atm_rank_min=atm_rank_max
      if (ocn_rank_min.gt.ocn_rank_max) ocn_rank_min=ocn_rank_max
      if (cpl_rank_min.gt.cpl_rank_max) cpl_rank_min=cpl_rank_max

      range(3) = 1


      range(1) = atm_rank_min
      range(2) = atm_rank_max
      call MPI_GROUP_RANGE_INCL(MPI_GROUP_WORLD, 1_4, range, 
     &                          MPI_GROUP_ATM, ierr)

      range(1) = ocn_rank_min
      range(2) = ocn_rank_max
      call MPI_GROUP_RANGE_INCL(MPI_GROUP_WORLD, 1_4, range, 
     &                          MPI_GROUP_OCN, ierr)

      range(1) = cpl_rank_min
      range(2) = cpl_rank_max
      call MPI_GROUP_RANGE_INCL(MPI_GROUP_WORLD, 1_4, range, 
     &                          MPI_GROUP_CPL, ierr)


      call MPI_COMM_CREATE (MPI_COMM_WORLD, MPI_GROUP_ATM, 
     &                      MPI_COMM_ATM, ierr)
 
      call MPI_COMM_CREATE (MPI_COMM_WORLD, MPI_GROUP_OCN, 
     &                      MPI_COMM_OCN, ierr)
 
      call MPI_COMM_CREATE (MPI_COMM_WORLD, MPI_GROUP_CPL, 
     &                      MPI_COMM_CPL, ierr)


#endif

#include "fini.h"
      R_FINI_
      return
      end

