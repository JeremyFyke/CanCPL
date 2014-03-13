#include "CPP_I"
#include "CPP_I_ocean"

      subroutine initialize_mpi
#ifdef use_cancpl
      use com_cpl
#endif
#include "top.h"

!       This routine initializes number of nodes and so on.
!     It must be called even when not doing MPI as it sets
!     mynode to zero and nnode to one in the non-MPI case.

#     include "mpi_ocean.h"
#     include "param.h"
#ifdef using_mpi
#     include "cccma.h"      
#     include "cccslab.h"
#     include "mpi_xfer.h"

# ifdef coupler_cgcm
#     include "coupling.h"
# else
      integer*4 ierr
# endif
      integer*4 inode
      integer*4 ilat
      integer   idummy
      integer   ME32o64, INTEFLT

      call MPI_Init(ierr)

#ifdef use_cancpl
# ifdef coupler_cgcm
      call define_group('ocn', ocn_commwrld, group_member=member)
      coupler = cpl_master
      !--- Set atmos to cpl_master so that fields that were previously sent
      !--- from the ocean (previoulsy known as coupler) to the atm will now
      !--- be sent fromthe ocean to the coupler
      atmos   = cpl_master
      ocean   = ocn_master
# endif
#else
# ifdef coupler_cgcm
      call coupler_mpi_initialize
# endif
#endif

c     Who am I and how many processes

#ifndef use_cancpl
# ifndef coupler_cgcm
      OCN_COMMWRLD = MPI_COMM_WORLD
# endif
#endif

      call MPI_Comm_rank ( OCN_COMMWRLD, mynode, ierr )
      m_top = mynode
      call MPI_Comm_size ( OCN_COMMWRLD, nnode, ierr )
      MACHINE = ME32o64(IDUMMY)
      INTSIZE = INTEFLT(IDUMMY)
      my_real_type  = MPI_DOUBLE_PRECISION
      if (MACHINE .ne. INTSIZE) then
         my_real_type  = MPI_REAL
      ENDIF
                                      
      R_START_
#include "start.h"  /* This contains executable statements */
      
      if (nnode > MAXNODES) call xit("MPI", -1)

      ilat      = jmt/nnode
      js_mpi(0) = 1

      do inode = 0, nnode-1
        js_mpi(inode+1) = js_mpi(inode)   + ilat
        jf_mpi(inode)   = js_mpi(inode+1) - 1 
      enddo

      nNbrs = 0
      if (mynode > 0) then 
        ! build southern neighbor
        nNbrs = nNbrs + 1
        inode                     = mynode - 1
        sendlistA(nNbrs) % inode  = inode
        sendlistA(nNbrs) % j1Snd  = js_mpi(mynode)
        sendlistA(nNbrs) % j2Snd  = js_mpi(mynode) + 1
        sendlistA(nNbrs) % j1Rcv  = js_mpi(mynode) - 2
        sendlistA(nNbrs) % j2Rcv  = js_mpi(mynode) - 1
        sendlistA(nNbrs) % rcvTag = (inode  + 2)*1000+46
        sendlistA(nNbrs) % sndTag = (mynode + 2)*1000+46
      endif
      
      if (mynode < nnode - 1) then 
        ! build northern neighbor
        nNbrs = nNbrs + 1
        inode                     = mynode + 1
        sendlistA(nNbrs) % inode  = inode
        sendlistA(nNbrs) % j1Snd  = jf_mpi(mynode) - 1
        sendlistA(nNbrs) % j2Snd  = jf_mpi(mynode) 
        sendlistA(nNbrs) % j1Rcv  = jf_mpi(mynode) + 1
        sendlistA(nNbrs) % j2Rcv  = jf_mpi(mynode) + 2
        sendlistA(nNbrs) % rcvTag = (inode  + 2)*1000+46
        sendlistA(nNbrs) % sndTag = (mynode + 2)*1000+46
      endif
      
#else
      mynode = 0
      m_top = mynode
      R_START_
#include "start.h"  /* This contains executable statements */
      nnode  = 1
      js_mpi(0) = 1
      js_mpi(1) = jmt+1
      jf_mpi(0) = jmt
#endif
#include "fini.h"
      R_FINI_
      return
      end

************************************************************************
      subroutine ord2
!       This routine forces the reading of all the data
!     into node 0, then broadcasts it out to all others. 

#include "top.h"
#     include "param.h"      
#     include "timer.h"
#     include "mpi_ocean.h"
#     include "cccslab.h"
      integer*4 sz, ierr, master

      R_START_
#include "start.h"  /* This contains executable statements */
      if (mynode == 0) call ord2_node0
      if (nnode  == 1) return
      
      TMR_START(tmrA(iBCAST))
#ifdef using_mpi
      sz     = ntb
      master = 0
      call mpi_bcast(sdisk, sz, MY_REAL_TYPE, master,
     &               OCN_COMMWRLD, ierr)
#endif 
      !!!RTM
      !if (js_mpi(mynode) > 1) then
      !  slabda(:,:,:,:,1:js_mpi(mynode)-3) = 1.e200
      !endif
      !if (jf_mpi(mynode) < jmt) then
      !  slabda(:,:,:,:,jf_mpi(mynode)+3:jmt) = 1.e200
      !endif
      !!!RTM
      TMR_END(tmrA(iBCAST))
#include "fini.h"
      R_FINI_
      return
      end

      subroutine join
#include "top.h"

!       This routine joins the data from all the other processors
!     to node 0.

#ifdef using_mpi
#     include "mpi_ocean.h"
#     include "param.h"      
#     include "timelv.h"
#     define slab_equiv
#     include "cccslab.h"
#     undef  slab_equiv

      integer(4)    :: szA(0:nnode-1)   ! size of a slab on the nodes
      integer(4)    :: inode            ! counter over nodes
      integer(4)    :: displs(0:nnode)  ! the displacements. Note having
                                        ! nnode instead of nnode-1 avoids
                                        ! and if test in the calculation of
                                        ! displs
      integer       :: blk              ! the size of a single slab
      integer(4)    :: ierr             ! mpi error return
      integer(4)    :: master           ! node 0
      integer(4)    :: izero            ! An integer*4 zero
      integer(4)    :: sz
      integer       :: lat(2)           ! range of the latitudes on this node
      integer       :: j1,j2,jd,j
      real          :: tmpSlab(imt,km,nvar,ntsdsk,jmt)


      R_START_
#include "start.h"  /* This contains executable statements */
      blk    = imt*km*nvar*ntsdsk
      master = 0
      izero  = 0
    
      displs(0) = 0
      do inode = 0, nnode-1
        szA(inode)      = (js_mpi(inode+1) - js_mpi(inode))*blk
        displs(inode+1) = displs(inode) + szA(inode)
      enddo

      j1 = js_mpi(mynode); j2 = jf_mpi(mynode); jd = j2 - j1 + 1
      sz = szA(mynode)

      tmpSlab(:,:,:,:,1:jd) = slabda(:,:,:,:,j1:j2)
      call mpi_gatherv(tmpSlab, sz,          my_real_type,
     &                 slabda, szA, displs,  my_real_type,
     &                 master, OCN_COMMWRLD, ierr)
#include "fini.h"
      R_FINI_
#endif
      return
      end

#ifdef using_mpi
      subroutine join_time_data(blk,avg,work)
!        This routine combines the time average data.

#include "top.h"

#     include "mpi_ocean.h"
#     include "param.h"

      integer       :: blk
      real          :: avg(blk,jmt)     ! time data
      integer(4)    :: szA(0:nnode-1)   ! size of the time data on the nodes
      integer(4)    :: inode            ! counter over nodes
      integer(4)    :: displs(0:nnode)  ! the displacements. Note having
                                        ! nnode instead of nnode-1 avoids
                                        ! and if test in the calculation of
                                        ! displs
      integer(4)    :: ierr             ! mpi error return
      integer(4)    :: master           ! node 0
      integer(4)    :: izero            ! An integer*4 zero
      integer(4)    :: sz
      integer       :: j1,j2,jd
      real          :: work(blk,jmt)

      R_START_
#include "start.h"  /* This contains executable statements */
      master = 0

      displs(0) = 0
      do inode = 0, nnode-1
        szA(inode)      = (js_mpi(inode+1) - js_mpi(inode))*blk
        displs(inode+1) = displs(inode) + szA(inode)
      enddo

      
      j1 = js_mpi(mynode); j2 = jf_mpi(mynode); jd = j2 - j1 + 1
      work(:,1:jd) = avg(:,j1:j2)
      sz = szA(mynode)
      call mpi_gatherv(work,           sz,           my_real_type,
     &                 avg,            szA, displs,  my_real_type,
     &                 master, OCN_COMMWRLD, ierr)
#include "fini.h"
      R_FINI_
      return
      end
#endif
      subroutine allgather(a)
      ! This routine does the work of gathering the partially computed
      ! 2-D array and making it available on all processors.

      #include "top.h"
      #include "mpi_ocean.h"
      #include "param.h"
      #include "timer.h"
      integer(4)    :: izero            ! i4 zero
      integer(4)    :: sz               ! size of slab on this node.
      integer(4)    :: szA(0:nnode-1)   ! size of a slab on the nodes
      integer(4)    :: inode            ! counter over nodes
      integer(4)    :: displs(0:nnode)  ! the displacements. Note having
                                        ! nnode instead of nnode-1 avoids
                                        ! and if test in the calculation of
                                        ! displs
      integer(4)    :: ierr, js, jf, jd

      real a(imt,jmt)                   ! Array to be "Allgather"ed.
      real buf(imt,jmt)                 ! buffer

      R_START_
#include "start.h"  /* This contains executable statements */
#ifdef using_mpi      
      TMR_START(tmrA(iALLGATHER))
      izero     = 0
      displs(0) = 0
      do inode = 0, nnode - 1
        szA(inode)      = imt*(js_mpi(inode+1) - js_mpi(inode))
        displs(inode+1) = displs(inode) + szA(inode)
      enddo

      js = js_mpi(mynode)
      jf = jf_mpi(mynode)
      buf = a(:, js:jf)

      sz = szA(mynode)
      call MPI_ALLGATHERV(buf,        sz,          my_real_type,
     &                      a,        szA, displs, my_real_type,
     &                    OCN_COMMWRLD, ierr)
      TMR_END(tmrA(iALLGATHER))
#endif
#include "fini.h"
      R_FINI_
      return
      end

      subroutine here(lun, file,line)
      #include "top.h"

      ! Print out the current file and line number with the node number
      ! to "lun" then flush the output.

      integer lun, line
      character*(*) file
      if (lun > 0) then
        write(lun,1000) m_top, file, line
        call flush(lun)
      endif
      return
 1000 format(1x,'AT (',i3,') ',a,':',i6)
      end
      
