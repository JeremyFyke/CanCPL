program data_atm
  !****************************************************************
  !--- ATM main for testing
  !****************************************************************

  use mpi
  use com_cpl

  !--- Store and retrieve cccma logical records

  implicit none

  !--- The mpi communicator assigned to the atm
  integer(kind=impi) :: atm_comm

  !--- Integer parameters passed to mpi routines
  integer(kind=impi) :: ierr, rank, nproc, mynode

  !--- misc
  integer :: ix, iy, iz, nwrds, idx, ntime, verbose=1
  integer :: curr_size, curr_tag
  integer(kind=8) :: curr_time
  character(len=32) :: name
  type(cpl_vinfo_t) :: cpl_vinfo

  !--- Buffer and work space used by CCCma io routines
  integer, parameter :: maxx=8392704  !---2049x4096
  real               :: wrk(maxx)
  integer            :: ibuf(8)

  !--- Start MPI
  call mpi_init( ierr )

  !--- Initialize groups for coupler, atm and ocn
  call define_group('atm', atm_comm)

  call mpi_comm_rank( atm_comm, rank, ierr )
  call mpi_comm_size( atm_comm, nproc, ierr )
  write(6,'(a,4i8)')'data_atm: atm_comm, rank, size, atm_master ',atm_comm,rank,nproc,atm_master

  !--- Determine rank in model_communicator
  call mpi_comm_rank( model_communicator, mynode, ierr )

  !--- IMPORTANT ---
  !--- atm_master is the rank in model_communicator not the rank in atm_comm
  !--- IMPORTANT ---

  !--- Initialize ibuf and wrk
  ibuf(1:8) = (/ transfer("GRID",ix), 0, 0, 1, nlon_a+1, nlat_a, 1, 1 /)
  nwrds = ibuf(5) * ibuf(6)
  wrk(1:nwrds) = (/ (ix, ix=1,nwrds) /)

  !--- Loop over time
  do ntime=1,2

    curr_time = ntime

    if ( mynode == atm_master ) then
      !--- Recv MSG data from the coupler
      cpl_vinfo = find_cpl_vinfo( name="MSG" )
      curr_size = cpl_vinfo%size
      curr_tag  = cpl_vinfo%tag
      call recv_data_rec(wrk, ibuf, cpl_master, curr_size, curr_tag)
    endif

#ifdef couple_ICE_MODEL
    if ( mynode == atm_master ) then
      !--- Recv MSG_ice data from the coupler
      cpl_vinfo = find_cpl_vinfo( name="MSG_ice" )
      curr_size = cpl_vinfo%size
      curr_tag  = cpl_vinfo%tag
      call recv_data_rec(wrk, ibuf, cpl_master, curr_size, curr_tag)
    endif
#endif

    if ( mynode == atm_master ) then
      !--- Send MSG data to the coupler
      cpl_vinfo = find_cpl_vinfo( name="MSG" )
      curr_size = cpl_vinfo%size
      curr_tag  = cpl_vinfo%tag
      ibuf(1:8) = (/ transfer(" MSG",ix), curr_time, curr_tag, 1, 8, 1, 0, 1 /)
      wrk(1:curr_size) = 0.0
      wrk(1) = 1
      call send_data_rec(wrk, ibuf, cpl_master, curr_size, curr_tag)
    endif

#ifdef couple_ICE_MODEL
    if ( mynode == atm_master ) then
      !--- Send MSG_ice data to the coupler
      cpl_vinfo = find_cpl_vinfo( name="MSG_ice" )
      curr_size = cpl_vinfo%size
      curr_tag  = cpl_vinfo%tag
      ibuf(1:8) = (/ transfer("MSGI",ix), curr_time, curr_tag, 1, 8, 1, 0, 1 /)
      wrk(1:curr_size) = 0.0
      wrk(1) = 1
      call send_data_rec(wrk, ibuf, cpl_master, curr_size, curr_tag)
    endif
#endif

  enddo

  if (verbose>0) then
    write(6,'(a,i4,a)')'data_atm:  Node ',mynode,' is DONE.'
    call flush(6)
  endif

  !--- Stop MPI
  call mpi_finalize( ierr )

end program data_atm

subroutine read_atm_data( name, curr_time, curr_tag, curr_size, ibuf, wrk )

  use mpi
  use com_cpl

  implicit none

  integer, parameter :: maxx=8392704  !---2049x4096

  character(len=*), intent(in) :: name
  integer(kind=8), intent(in) :: curr_time
  integer, intent(in) :: curr_size, curr_tag
  real,    intent(out) :: wrk(maxx)
  integer, intent(out) :: ibuf(8)

  !--- local
  integer :: ix, nwrds

  !--- Initialize ibuf and wrk
  ibuf(1:8) = (/ transfer("GRID",ix), curr_time, curr_tag, 1, nlon_a+1, nlat_a, 1, 1 /)
  nwrds = ibuf(5) * ibuf(6)
  wrk(1:nwrds) = (/ (ix, ix=1,nwrds) /)
  wrk(1) = curr_tag

end subroutine read_atm_data