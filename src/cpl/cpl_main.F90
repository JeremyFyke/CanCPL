program cpl_main
  !****************************************************************
  !--- CPL main
  !****************************************************************

  use mpi
  use com_mpi

  use com_ccdata

  implicit none

  !--- The mpi communicator assigned to the coupler
  integer(kind=impi) :: cpl_comm

  !--- Integer parameters passed to mpi routines
  integer(kind=impi) :: ierr, rank, nproc, mynode

  !--- misc
  integer :: ix, iy, iz, nwrds, idx

  !--- Buffer and work space used by CCCma io routines
  integer, parameter :: maxx=8392704  !---2049x4096
  real               :: wrk(maxx)
  integer            :: ibuf(8)

  !--- Start MPI
  call mpi_init( ierr )

  !--- Initialize com_mpi
  call com_mpi_init()

  !--- Initialize groups for coupler, atm and ocn
  call define_group('cpl', cpl_comm)

  call mpi_comm_rank( cpl_comm, rank, ierr )
  call mpi_comm_size( cpl_comm, nproc, ierr )
  write(6,'(a,4i8)')'cpl_main: cpl_comm, rank, size, cpl_master ',cpl_comm,rank,nproc,cpl_master

  !--- Determine rank in MPI_COMM_WORLD
  call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )

  !--- IMPORTANT ---
  !--- cpl_master is the rank in MPI_COMM_WORLD not the rank in cpl_comm
  !--- IMPORTANT ---

  !--- Receive data from the atm
  call recv_data(cpl_master, atm_master, 'MSG', 'msg')

  do idx=1,n_atm_to_cpl_list
    call recv_data(cpl_master, atm_master, trim(atm_to_cpl_list(idx)), 'atm')
  enddo

  !--- Send data to the ocean
  do idx=1,n_cpl_to_ocn_list
    call send_data(cpl_master, ocn_master, trim(cpl_to_ocn_list(idx)), 'atm')
  enddo

  !--- Receive data from the ocn
  do idx=1,n_ocn_to_cpl_list
    call recv_data(cpl_master, ocn_master, trim(ocn_to_cpl_list(idx)), 'atm')
  enddo

  !--- Send data to the atm
  do idx=1,n_cpl_to_atm_list
    call send_data(cpl_master, atm_master, trim(cpl_to_atm_list(idx)), 'atm')
  enddo

  !--- Stop MPI
  call mpi_finalize( ierr )

end program cpl_main
