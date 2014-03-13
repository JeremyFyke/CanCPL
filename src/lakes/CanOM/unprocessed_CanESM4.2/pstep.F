#include "CPP_I"
#include "CPP_I_ocean"

      subroutine p_step
#include "top.h"
#include "timer.h"

#include "param.h"
#include "mpi_ocean.h"
#define slab_equiv
#include "cccslab.h"
#undef  slab_equiv
#include "mpi_xfer.h"
#include "accel.h"
#include "cdiag.h"
#include "chmix.h"
#ifdef isopycmix
# include "cisop.h"
#endif
#include "coord.h"
#ifdef fourfil 
# include "cpolar.h"
#endif
#include "cprnts.h"
#include "cregin.h"
#include "crelax.h"
#include "ctask.h"
#include "ctmngr.h"
#include "cvbc.h"
#include "cvmix.h"
#include "emode.h"
#include "grdvar.h"
#include "index.h"
#include "iounit.h"
#include "levind.h"
#ifdef readchunk
# include "rdchunk.h"
#endif
#include "scalar.h"
#include "timelv.h"
#include "switch.h"
#include "temp.h"
#ifdef upwind3
# include "upwnd.h"
#endif
#include "versno.h"
#ifdef fourfil
# include "cfiltr.h"
#endif
#ifdef kmix
# include "kmixcom.h"
#endif

cWGL May 29/03 add in KZs pwpmix and biotic options
c KZ 1999/07/03
c
#ifdef pwpmix
# include "pwpmixcom.h"
#endif
c
#ifdef biotic
# include "biotic.h"
# include "biosource.h"
#endif
c

#include "nconh.h"
#include "srfbcd.h"
#include "ccc_time_avg.h"

      integer ntask, nreq, ireq
      integer kmz(imt,jmt), j, j1, j2
      real    engin(8)

#ifdef using_mpi
      type (TransferBuf_T), pointer :: xfer
      type (SendList_T),    pointer :: sendlist
      integer(4)       :: ierr, request(6), tag, sz, inode
      integer(4)       :: status(MPI_STATUS_SIZE,6)
      integer(4), save :: izero = 0, idummy
      integer,    save :: toggle = 1
      integer          :: iNbr
#endif

#ifdef openmp

# ifdef prnt_omp_thread
      integer omp_get_thread_num
      integer omp_get_num_threads
      integer omp_get_num_procs
# endif

!$OMP PARALLEL
      R_START_
#include "start.h"  /* This contains executable statements */

# ifdef prnt_omp_thread
      nproc = omp_get_num_procs()
      ntmax = omp_get_num_threads()
    
      if (stdout > 0) write(stdout,10) nproc, ntmax
  10  format(/,'Maximum number of processors: ',i3,
     &       /,'Maximum number of threads:    ',i3,/)
# endif


!$OMP DO SCHEDULE(DYNAMIC), PRIVATE(ntask)
#else
*pdir pardo for
#endif
      do 3000 ntask=1,nchunk

#ifdef openmp
# ifdef prnt_omp_thread
         nthrd = OMP_GET_THREAD_NUM()
  
         if (stdout > 0) write(stdout,20) ntask, nthrd, nchunk
  20     format('Ntask value=',i4, '  Thread:', i4,' nchunk=',i4)
# endif
#endif

         call step (ntask)
3000  continue

#ifdef openmp
!$OMP END DO 
!$OMP END PARALLEL
#endif
#ifdef using_mpi
      toggle = IAND(NOT(toggle),1)  ! switch between 0 and 1
      #ifdef PSTEP_EXC_DBG
        !!!RTM
        write(mynode+50,*) 'zu(170:175,47:50):'
        do j = 47,50
          write(mynode+50,*) j,  zu(170:175,j)
        enddo
        !!!RTM
      #endif
      if (nnode > 1) then
        call allgather(zu)      ! make zu available everywhere
        call allgather(zv)      ! make zv available everywhere
      endif 
      #ifdef PSTEP_EXC_DBG
        !!!RTM
        write(mynode+50,*) 'zu(170:175,47:50):'
        do j = 47,50
          write(mynode+50,*) j,  zu(170:175,j)
        enddo
        write(mynode+50,*) 
        write(mynode+50,*) "(1)   slabda(170:175,1,3,ndiska,47:50):"
        do j = 47,50
          write(mynode+50,*)   j, slabda(170:175,1,3,ndiska,j)
        enddo
        !!!RTM
      #endif

      TMR_START(tmrA(iBNDXCHG))
      
      !=========================================================
      ! For each neighbor: Post receive buffer
      nreq = 0
      sz   = imt*km*nvar*ntsdsk*2
      do iNbr = 1, nNbrs
        xfer     => transBufA(toggle,iNbr)
        sendlist => sendlistA(iNbr)
        nreq     = nreq + 1
        #ifdef PSTEP_EXC_DBG
          !!!RTM
          write(mynode+50,*) "Recv from ", sendlist % inode,
     &                       "with tag ",  sendlist % rcvTag
          !!!RTM
        #endif

        call MPI_IRECV(xfer % rbuf, sz, MY_REAL_TYPE, sendlist % inode, 
     &            sendlist % rcvTag, OCN_COMMWRLD, request(nreq), ierr)
        nreq     = nreq + 1
        call MPI_ISEND(izero, izero, MPI_INTEGER, sendlist % inode,
     &           sendlist % rcvTag-1, OCN_COMMWRLD, request(nreq), ierr)
      enddo

      !=========================================================
      ! For each neighbor: wait for zero byte sync.
      ! This guarantees that the receive buffer is posted before
      ! the send.
      do iNbr = 1, nNbrs
        xfer     => transBufA(toggle,iNbr)
        sendlist => sendlistA(iNbr)
        call MPI_RECV(idummy, izero, MPI_INTEGER, sendlist % inode,
     &                sendlist % rcvTag-1, OCN_COMMWRLD, status, ierr)
      enddo

      !=========================================================
      ! For each neighbor: send 2 latitudes
      do iNbr = 1, nNbrs
        xfer     => transBufA(toggle,iNbr)
        sendlist => sendlistA(iNbr)
        j1 = sendlist % j1Snd;  j2 = sendlist % j2Snd; 
        xfer % sbuf = slabda(:,:,:,:,j1:j2)

        #ifdef PSTEP_EXC_DBG
          !!!RTM
          write(mynode+50,*) "Sending to ", sendlist % inode,
     &               " with tag: ", sendlist % sndTag, " j: ", j1, j2
          do j = 1,2
            write(mynode+50,*) xfer % sbuf(170:175,1,3,ndiska,j)
          enddo
          !!!RTM
        #endif

        call MPI_ISEND(xfer % sbuf, sz, MY_REAL_TYPE, sendlist % inode,
     &            sendlist % sndTag, OCN_COMMWRLD, request(nreq), ierr)
      enddo

      !=========================================================
      ! Wait for all message to be sent.
      do ireq = 1, nreq
        call mpi_wait(request(ireq), status, ierr)
      enddo

      !=========================================================
      ! Copy receive buffers back into slabda

      do iNbr = 1, nNbrs
        xfer     => transBufA(toggle,iNbr)
        sendlist => sendlistA(iNbr)

        #ifdef PSTEP_EXC_DBG
          !!!RTM
          write(mynode+50,*) "Received:", sendlist % inode
          do j = 1,2
            write(mynode+50,*) xfer % rbuf(170:175,1,3,ndiska,j)
          enddo
          !!!RTM
        #endif
        j1 = sendlist % j1Rcv;  j2 = sendlist % j2Rcv 
        slabda(:,:,:,:,j1:j2) = xfer % rbuf
      enddo
      TMR_END(tmrA(iBNDXCHG))
#endif       
      #ifdef PSTEP_EXC_DBG
        !!!RTM
        write(mynode+50,*) 
        write(mynode+50,*) "(2)  slabda(170:175,1,3,ndisk,47:50):"
        do j = 47,50                    
          write(mynode+50,*)  j, slabda(170:175,1,3,ndisk,j)
        enddo                           
        write(mynode+50,*)              
        write(mynode+50,*) "(2)  slabda(170:175,1,3,ndiska,47:50):"
        do j = 47,50                    
          write(mynode+50,*)  j, slabda(170:175,1,3,ndiska,j)
        enddo                           
        !!!RTM

        !!!!RTM
        write(mynode+90,*) 'zu:'
        do j = js_mpi(mynode),jf_mpi(mynode)
          write(mynode+90,*) j, zu(:,j)
        enddo
        write(mynode+90,*) 'zv:'
        do j = js_mpi(mynode),jf_mpi(mynode)
          write(mynode+90,*) j, zv(:,j)
        enddo
        !!!!RTM
      #endif
#include "fini.h"
      R_FINI_
      return
      end
