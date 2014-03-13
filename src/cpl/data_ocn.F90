program data_ocn
  !****************************************************************
  !--- OCN main for testing
  !****************************************************************

  use mpi

  !--- com_mpi defines: impi, com_mpi_init
  use com_mpi

  !--- Store and retrieve cccma logical records
  use com_ccdata

  !--- The mpi communicator assigned to the ocn
  integer(kind=impi) :: ocn_comm

  !--- Integer parameters passed to mpi routines
  integer(kind=impi) :: ierr, rank, nproc, mynode

  !--- misc
  integer :: ix, iy, iz, nwrds

  !--- Buffer and work space used by CCCma io routines
  integer, parameter :: maxx=8392704  !---2049x4096
  real               :: wrk(maxx)
  integer            :: ibuf(8)

  !--- Start MPI
  call mpi_init( ierr )

  !--- Initialize com_mpi
  call com_mpi_init()

  !--- Initialize groups for coupler, atm and ocn
  call define_group('ocn', ocn_comm)

  call mpi_comm_rank( ocn_comm, rank, ierr )
  call mpi_comm_size( ocn_comm, nproc, ierr )
  write(6,'(a,4i8)')'data_ocn: ocn_comm, rank, size, ocn_master ',ocn_comm,rank,nproc,ocn_master

  !--- Determine rank in MPI_COMM_WORLD
  call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )

  !--- IMPORTANT ---
  !--- ocn_master is the rank in MPI_COMM_WORLD not the rank in ocn_comm
  !--- IMPORTANT ---

  !--- Receive data from the coupler
  do idx=1,n_cpl_to_ocn_list
    call recv_data(ocn_master, cpl_master, trim(cpl_to_ocn_list(idx)), 'atm')
  enddo

  !--- RES and XSFX are not passed from the coupler to the ocean and so are not
  !--- stored internally in cccdata. Create these fields and store them

  !--- Store RES for the send to cpl below
  ibuf(1:8) = (/ transfer("GRID",ix), 123, transfer(" RES",ix), 1, nlon_a+1, nlat_a, 1, 1 /)
  nwrds = ibuf(5) * ibuf(6)
  wrk(1:nwrds) = (/ (ix, ix=1,nwrds) /)
  wrk(1) = 40
  call store_ccdata( "RES", "atm", ibuf, wrk, match="time level boxcars", noise=1 )

  !--- Store XSFX for the send to cpl below
  ibuf(1:8) = (/ transfer("GRID",ix), 123, transfer("XSFX",ix), 1, nlon_a+1, nlat_a, 1, 1 /)
  nwrds = ibuf(5) * ibuf(6)
  wrk(1:nwrds) = (/ (ix, ix=1,nwrds) /)
  wrk(1) = 41
  call store_ccdata( "XSFX", "atm", ibuf, wrk, match=" ", noise=1 )

  !--- Send data to the coupler
  do idx=1,n_ocn_to_cpl_list
    call send_data(ocn_master, cpl_master, trim(ocn_to_cpl_list(idx)), 'atm')
  enddo

  !--- Stop MPI
  call mpi_finalize( ierr )

end program data_ocn
