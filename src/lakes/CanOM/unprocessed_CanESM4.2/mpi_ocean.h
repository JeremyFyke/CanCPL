#ifdef using_mpi
      include "mpif.h"
#endif

c     Define some variable types for MPI communication
      integer*4 nnode                          ! number of nodes
      integer*4 mynode                         ! my node number [0:nnode-1]
      integer*4 my_real_type                   ! the mpi type for real numbers
      integer*4 OCN_COMMWRLD                   ! the communicator for OCEAN
      integer, parameter :: MAXNODES=32        ! the max number of nodes
      integer            :: js_mpi(0:MAXNODES) ! latitude start for each node
      integer            :: jf_mpi(0:MAXNODES) ! latitude end   for each node

      common /mpi_ocean/ nnode, mynode, OCN_COMMWRLD, my_real_type,
     &                   js_mpi, jf_mpi
                   
