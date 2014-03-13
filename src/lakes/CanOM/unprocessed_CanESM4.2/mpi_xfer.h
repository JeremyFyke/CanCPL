#ifdef using_mpi
      type TransferBuf_T
        sequence
        real sbuf(imt,km, nvar, ntsdsk, 2)  ! send buffer
        real rbuf(imt,km, nvar, ntsdsk, 2)  ! receive buffer
      end type TransferBuf_T 

      type SendList_T
         sequence
         integer(4) :: j1Snd, j2Snd   ! range of send latitudes
         integer(4) :: j1Rcv, j2Rcv   ! range of receive latitudes
         integer(4) :: inode          ! node number
         integer(4) :: sndTag, rcvTag ! message tags
      end type SendList_T

      integer(4)                   :: nNbrs             ! number of neighbors
      type (SendList_T),    target :: sendlistA(2)      ! send lists
      type (TransferBuf_T), target :: transBufA(0:1,2)  ! transfer Buffers
      common /mpi_bndy/ transBufA, sendlistA
      common /mpi_Ibndy/ nNbrs
#endif         
