#define biogeochem

program data_atm
  !****************************************************************
  !--- ATM main for testing
  !****************************************************************

  use mpi
  use com_mpi

  !--- Store and retrieve cccma logical records
  use com_ccdata

  !--- The mpi communicator assigned to the atm
  integer(kind=impi) :: atm_comm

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
  call define_group('atm', atm_comm)

  call mpi_comm_rank( atm_comm, rank, ierr )
  call mpi_comm_size( atm_comm, nproc, ierr )
  write(6,'(a,4i8)')'data_atm: atm_comm, rank, size, atm_master ',atm_comm,rank,nproc,atm_master

  !--- Determine rank in MPI_COMM_WORLD
  call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )

  !--- IMPORTANT ---
  !--- atm_master is the rank in MPI_COMM_WORLD not the rank in atm_comm
  !--- IMPORTANT ---

  !--- Do stuff

  !--- Populate the internal data store
  call store_data()

!xxx!         MSG(1) = IDAY
!xxx!         MSG(2) = NDAYS
!xxx!         MSG(3) = MONTH
!xxx!         IF (LAST_LOOP) MSG(4) = nc4to8("DONE")
!xxx!         MSG(5) = KSTART
!xxx!         CALL SETLAB(JBUF,nc4to8("DATA"),1,nc4to8(" MSG"),1,8,1,0,1)
!xxx!         call Send_fld (MSG, JBUF, coupler, d_msg)

  !--- Send to the coupler
  call send_data(atm_master, cpl_master, 'MSG', 'msg')
  do idx=1,n_atm_to_cpl_list
    call send_data(atm_master, cpl_master, trim(atm_to_cpl_list(idx)), 'atm')
  enddo

  !--- Receive from the coupler
  do idx=1,n_cpl_to_atm_list
    call recv_data(atm_master, cpl_master, trim(cpl_to_atm_list(idx)), 'atm')
  enddo

  !--- Stop MPI
  call mpi_finalize( ierr )

end program data_atm

!xxxsubroutine atm_send_cpl()
!xxx  !--- Send to the coupler
!xxx
!xxx  use mpi
!xxx  use com_mpi
!xxx
!xxx  !--- Store and retrieve cccma logical records
!xxx  use com_ccdata
!xxx
!xxx  implicit none
!xxx
!xxx  integer :: ix, nwrds
!xxx  integer :: verbose = 10
!xxx
!xxx  !--- Integer parameters passed to mpi routines
!xxx  integer(kind=impi) :: ierr, rank, nproc, mynode
!xxx
!xxx  !--- Buffer and work space used by CCCma io routines
!xxx  integer, parameter :: maxx=8392704  !---2049x4096
!xxx  real               :: wrk(maxx)
!xxx  integer            :: ibuf(8)
!xxx
!xxx  call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )
!xxx
!xxx  !--- Communication with another executable is only done from the master task
!xxx  !--- Do nothing if this is not the atmosphere master
!xxx  if (mynode .ne. atm_master) return
!xxx
!xxx  !--- Send to the coupler
!xxx
!xxx  !--- OUFS
!xxx  call retrieve_ccdata("OUFS", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_oufs)
!xxx
!xxx  !--- OVFS
!xxx  call retrieve_ccdata("OVFS", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_ovfs)
!xxx
!xxx  !--- OBEG
!xxx  call retrieve_ccdata("OBEG", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_obeg)
!xxx
!xxx  !--- OBWG
!xxx  call retrieve_ccdata("OBWG", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_obwg)
!xxx
!xxx  !--- ROFO
!xxx  call retrieve_ccdata("ROFO", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_rofo)
!xxx
!xxx  !---   GC
!xxx  call retrieve_ccdata("  GC", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_gc)
!xxx
!xxx  !---   GT
!xxx  call retrieve_ccdata("  GT", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_ogt)
!xxx
!xxx  !---  SIC
!xxx  call retrieve_ccdata(" SIC", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_sic)
!xxx
!xxx  !--- SICN
!xxx  call retrieve_ccdata("SICN", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_sicn)
!xxx
!xxx  !---  SNO
!xxx  call retrieve_ccdata(" SNO", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_sno)
!xxx
!xxx  !--- OFSG
!xxx  call retrieve_ccdata("OFSG", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_ofsg)
!xxx
!xxx#if defined biogeochem
!xxx  !--- PMSL
!xxx  call retrieve_ccdata("PMSL", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_pmsl)
!xxx
!xxx  !--- SWMX
!xxx  call retrieve_ccdata("SWMX", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_swmx)
!xxx
!xxx  !--- XSRF
!xxx  call retrieve_ccdata("XSRF", "atm", ibuf, wrk)
!xxx  if (verbose.gt.1) then
!xxx    write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_send_cpl: ',ibuf(1:8)
!xxx  endif
!xxx  call send_fld (wrk, ibuf, cpl_master, a_xsrf)
!xxx#endif
!xxx
!xxx!xxx 4027:       CALL MPI_PUTGGB2( UFSPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4028:      1                 NC4TO8("OUFS"),1,GLL,WRKS,a_oufs)
!xxx!xxx 4029:       CALL MPI_PUTGGB2( VFSPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4030:      1                 NC4TO8("OVFS"),1,GLL,WRKS,a_ovfs)
!xxx!xxx 4031:       CALL MPI_PUTGGB2( BEGPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4032:      1                 NC4TO8("OBEG"),1,GLL,WRKS,a_obeg)
!xxx!xxx 4033:       CALL MPI_PUTGGB2( BWGPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4034:      1                 NC4TO8("OBWG"),1,GLL,WRKS,a_obwg)
!xxx!xxx 4035:       CALL MPI_PUTGGB2(ROFOPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4036:      1                 NC4TO8("ROFO"),1,GLL,WRKS,a_rofo)                   
!xxx!xxx 4037:       CALL MPI_PUTGGB2(  GCPAK,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4038:      1                 NC4TO8("  GC"),1,GLL,WRKS,a_gc  )
!xxx!xxx 4039:       CALL MPI_PUTGGB2(  GTPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4040:      1                 NC4TO8("  GT"),1,GLL,WRKS,a_ogt )
!xxx!xxx 4041:       CALL MPI_PUTGGB2( SICPAK,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4042:      1                 NC4TO8(" SIC"),1,GLL,WRKS,a_sic )
!xxx!xxx 4043:       CALL MPI_PUTGGB2(SICNPAK,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4044:      1                 NC4TO8("SICN"),1,GLL,WRKS,a_sicn)
!xxx!xxx 4045:       CALL MPI_PUTGGB2( SNOPAK,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4046:      1                 NC4TO8(" SNO"),1,GLL,WRKS,a_sno )
!xxx!xxx 4047:       CALL MPI_PUTGGB2(OFSGPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4048:      1                 NC4TO8("OFSG"),1,GLL,WRKS,a_ofsg)
!xxx!xxx 4049: #if defined biogeochem
!xxx!xxx 4050:       CALL MPI_PUTGGB2(PMSLPAL,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4051:      1                 NC4TO8("PMSL"),1,GLL,WRKS,a_pmsl)
!xxx!xxx 4052:       CALL MPI_PUTGGB2(SWAPAL ,LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4053:      1                 NC4TO8("SWMX"),1,GLL,WRKS,a_swmx)
!xxx!xxx 4054: C
!xxx!xxx 4055:       CALL NAME2(NAM,'XL',ICO2)
!xxx!xxx 4056:       CALL MPI_PUTGGB2(XSRFPAL(1,ICO2),LON1,ILAT,KHEM,NPGG,K,LUIA,
!xxx!xxx 4057:      1                 NAM,1,GLL,WRKS,a_xsrf)
!xxx!xxx 4058: #endif
!xxx
!xxx!         MSG(1) = IDAY
!xxx!         MSG(2) = NDAYS
!xxx!         MSG(3) = MONTH
!xxx!         IF (LAST_LOOP) MSG(4) = nc4to8("DONE")
!xxx!         MSG(5) = KSTART
!xxx!         CALL SETLAB(JBUF,nc4to8("DATA"),1,nc4to8(" MSG"),1,8,1,0,1)
!xxx!         call Send_fld (MSG, JBUF, coupler, d_msg)
!xxx
!xxxend subroutine atm_send_cpl
!xxx
!xxxsubroutine atm_recv_cpl()
!xxx  !--- Receive from the coupler
!xxx
!xxx  use mpi
!xxx  use com_mpi
!xxx
!xxx  !--- Store and retrieve cccma logical records
!xxx  use com_ccdata
!xxx
!xxx  implicit none
!xxx
!xxx  !--- Integer parameters passed to mpi routines
!xxx  integer(kind=impi) :: ierr, rank, nproc, mynode
!xxx
!xxx  !--- Buffer and work space used by CCCma io routines
!xxx  integer, parameter :: maxx=8392704  !---2049x4096
!xxx  real               :: wrk(maxx)
!xxx  integer            :: ibuf(8)
!xxx
!xxx  call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )
!xxx
!xxx  !--- Communication with another executable is only done from the master task
!xxx  !--- Do nothing if this is not the atmosphere master
!xxx  if (mynode .ne. atm_master) return
!xxx
!xxx  !--- Receive from the coupler
!xxx  call recv_fld (wrk, ibuf, cpl_master, a_oufs)
!xxx  write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'atm_recv_cpl: ibuf = ',ibuf(1:8)
!xxx  write(6,'(a,10f10.2)')'atm_recv_cpl: wrk = ',wrk(1:10)
!xxx
!xxxend subroutine atm_recv_cpl

!-----------------------------------------------------------------------------
!--- Store atm data that is to be passed to the coupler
!-----------------------------------------------------------------------------
subroutine store_data()

  use mpi
  use com_mpi

  !--- Store and retrieve cccma logical records
  use com_ccdata

  implicit none

  integer :: ix, nwrds, noise

  !--- Integer parameters passed to mpi routines
  integer(kind=impi) :: ierr, rank, nproc, mynode

  !--- Buffer and work space used by CCCma io routines
  integer, parameter :: maxx=8392704  !---2049x4096
  real               :: wrk(maxx)
  integer            :: ibuf(8)

  !-----------------------------------------------------------------------------

  call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )

  !--- Only allow the master task to print from store_ccdata
  noise = 0
  if (mynode .eq. atm_master) noise = 1

  ibuf(1) = transfer("GRID",ix)
  ibuf(4) = 1
  ibuf(5) = nlon_a + 1
  ibuf(6) = nlat_a
  ibuf(7) = 1
  ibuf(8) = 1
  nwrds = ibuf(5) * ibuf(6)
  wrk(1:nwrds) = (/ (ix, ix=1,nwrds) /)

  !--- MSG
  ibuf(2) = 123
  ibuf(3) = transfer(" MSG",ix)
  ibuf(5) = 8
  ibuf(6) = 1
  wrk(1) = 0
  call store_ccdata("MSG", "msg", ibuf, wrk, noise=noise)

  ibuf(5) = nlon_a + 1
  ibuf(6) = nlat_a

  !--- OUFS
  ibuf(2) = 123
  ibuf(3) = transfer("OUFS",ix)
  wrk(1) = 1
  call store_ccdata("OUFS", "atm", ibuf, wrk, noise=noise)

  !--- OVFS
  ibuf(2) = 123
  ibuf(3) = transfer("OVFS",ix)
  wrk(1) = 2
  call store_ccdata("OVFS", "atm", ibuf, wrk, noise=noise)

  !--- OBEG
  ibuf(2) = 123
  ibuf(3) = transfer("OBEG",ix)
  wrk(1) = 3
  call store_ccdata("OBEG", "atm", ibuf, wrk, noise=noise)

  !--- OBWG
  ibuf(2) = 123
  ibuf(3) = transfer("OBWG",ix)
  wrk(1) = 4
  call store_ccdata("OBWG", "atm", ibuf, wrk, noise=noise)

  !--- ROFO
  ibuf(2) = 123
  ibuf(3) = transfer("ROFO",ix)
  wrk(1) = 5
  call store_ccdata("ROFO", "atm", ibuf, wrk, noise=noise)

  !---   GC
  ibuf(2) = 123
  ibuf(3) = transfer("  GC",ix)
  wrk(1) = 6
  call store_ccdata("  GC", "atm", ibuf, wrk, noise=noise)

  !---   GT
  ibuf(2) = 123
  ibuf(3) = transfer("  GT",ix)
  wrk(1) = 7
  call store_ccdata("  GT", "atm", ibuf, wrk, noise=noise)

  !---  SIC
  ibuf(2) = 123
  ibuf(3) = transfer(" SIC",ix)
  wrk(1) = 8
  call store_ccdata(" SIC", "atm", ibuf, wrk, noise=noise)

  !--- SICN
  ibuf(2) = 123
  ibuf(3) = transfer("SICN",ix)
  wrk(1) = 9
  call store_ccdata("SICN", "atm", ibuf, wrk, noise=noise)

  !---  SNO
  ibuf(2) = 123
  ibuf(3) = transfer(" SNO",ix)
  wrk(1) = 10
  call store_ccdata(" SNO", "atm", ibuf, wrk, noise=noise)

  !--- OFSG
  ibuf(2) = 123
  ibuf(3) = transfer("OFSG",ix)
  wrk(1) = 11
  call store_ccdata("OFSG", "atm", ibuf, wrk, noise=noise)

#if defined biogeochem
  !--- PMSL
  ibuf(2) = 123
  ibuf(3) = transfer("PMSL",ix)
  wrk(1) = 12
  call store_ccdata("PMSL", "atm", ibuf, wrk, noise=noise)

  !--- SWMX
  ibuf(2) = 123
  ibuf(3) = transfer("SWMX",ix)
  wrk(1) = 13
  call store_ccdata("SWMX", "atm", ibuf, wrk, noise=noise)

  !--- XSRF
  ibuf(2) = 123
  ibuf(3) = transfer("XL16",ix)
  wrk(1) = 14
  call store_ccdata("XSRF", "atm", ibuf, wrk, noise=noise)
#endif

end subroutine store_data
