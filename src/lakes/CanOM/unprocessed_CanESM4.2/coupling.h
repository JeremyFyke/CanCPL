c     Define some variable types for MPI communication

      integer*4  me, mpiproc, proc 
      integer*4  coupler, atmos, ocean
      character*8 member(0:63)

      common /mpimodules/ coupler, atmos, ocean, member

      integer*4  status(MPI_status_size), ierr
   
      integer*4 ibuflen
      parameter (ibuflen=8)

      
      character*3 cmodel
      integer*4 cpl_rank_min, cpl_rank_max
      integer*4 ocn_rank_min, ocn_rank_max
      integer*4 atm_rank_min, atm_rank_max

      integer*4 icolor,ikey
      

