#define biogeochem
#define _NLON_A_ 128
#define _NLAT_A_  64
#define _NLON_O_ 256
#define _NLAT_O_ 192

module com_mpi
  !***************************************************************
  ! Common MPI initialization and communication routines and data
  !***************************************************************

  use mpi

  implicit none

  private

  public :: impi
  public :: nlon_a, nlat_a, nlon_o, nlat_o
  public :: define_group
  public :: com_mpi_init
!xxx  public :: recv_fld, send_fld
  public :: recv_data, send_data
  public :: cpl_master, atm_master, ocn_master
  public :: atm_to_cpl_list, n_atm_to_cpl_list
  public :: cpl_to_atm_list, n_cpl_to_atm_list
  public :: cpl_to_ocn_list, n_cpl_to_ocn_list
  public :: ocn_to_cpl_list, n_ocn_to_cpl_list

!xxx  !--- These arrays defined integer tags associated with certain variables
!xxx  public :: d_msg
!xxx  !--- Atm data
!xxx  public :: a_data, a_obeg, a_gc, a_ogt, a_sic, a_oufs, a_ovfs, a_obwg, &
!xxx      a_sno, a_res, a_uoc, a_voc, a_uice, a_vice, a_gtx, a_sltx,         &
!xxx      a_hadp, a_madp, a_ygwo, a_ygws, a_yswo, a_ysws, a_yswi, a_ydep,    &
!xxx      a_rofo, a_sicn, a_obei, a_ofsg, a_pmsl, a_swmx, a_xsrf, a_xsfx,    &
!xxx      a_tbar, a_fsnow, a_tcano, a_tcans, a_tbarc, a_tbarcs, a_tbarg,     &
!xxx      a_tbargs, a_thliqc, a_thliqg, a_ancs, a_ancg, a_rmlcs, a_rmlcg,    &
!xxx      a_fcanm, a_zoln, a_ail, a_cmasv, a_alvis, a_alnir, a_curf, a_ailc, &
!xxx      a_slai, a_rmat, a_rmatct, a_ta, a_thicec, a_naod, a_paic, a_slaic
!xxx  !--- Ocn data
!xxx  public :: o_data, o_gtx, o_oufs, o_ovfs, o_obea, o_obwa, o_ogt, o_slt,  &
!xxx      o_uoc, o_voc, o_cnv, o_psib, o_uiso, o_viso, o_obei, o_odpx, o_odpy, &
!xxx      o_tr01, o_sst2, o_hblm

  !--- _IMPI_ is the integer word size used for parameters
  !--- passed in calls to mpi routines
#ifndef _IMPI_
#  define _IMPI_ 4
#endif

  !--- Integer word size for parameters used in mpi calls
  integer, parameter :: impi = _IMPI_

  !--- Define the horizontal resolution for agcm and ogcm component models
  !--- This DOES NOT include any overlap or cyclic longitude
  integer, parameter :: nlon_a = _NLON_A_
  integer, parameter :: nlat_a = _NLAT_A_
  integer, parameter :: nlon_o = _NLON_O_
  integer, parameter :: nlat_o = _NLAT_O_

!xxx  !-----------------------------------------------------------
!xxx  !--- Info about variables passed via MPI
!xxx  !---
!xxx  !--- Requires the following parameters to be defined in the
!xxx  !--- parent file prior to the include line for this file
!xxx  !---     agcm horizintal resolution nlon_a, nlat_a
!xxx  !---     ogcm horizintal resolution nlon_o, nlat_o
!xxx  !-----------------------------------------------------------
!xxx
!xxx  !--- nwrds_d is the max number of words that will be passed in a
!xxx  !--- single mpi send or receive when using the d_msg tag
!xxx  integer, parameter :: nwds_d = 8
!xxx  integer(kind=8), parameter, dimension(3) :: &
!xxx      d_msg  = (/ 900, transfer("MSG",1_8), nwds_d /)
!xxx
!xxx  !--- nwrds_a is the number of elements of the atm horizontal grid
!xxx  !--- This includes 1 overlap longitude (e.g. nlon=129, nlat=64 at T63)
!xxx  !--- This is the max number of words that will be passed in a single mpi send or receive
!xxx  integer, parameter :: nwds_a = (nlon_a+1) * nlat_a
!xxx  integer(kind=8), parameter, dimension(3) ::  &
!xxx        a_data   = (/ 100, transfer("ADAT",1_8), nwds_a /), &
!xxx        a_obeg   = (/ 101, transfer("OBEG",1_8), nwds_a /), &
!xxx        a_gc     = (/ 102, transfer("GC",1_8),   nwds_a /), &
!xxx        a_ogt    = (/ 103, transfer("OGT",1_8),  nwds_a /), &
!xxx        a_sic    = (/ 104, transfer("SIC",1_8),  nwds_a /), &
!xxx        a_oufs   = (/ 105, transfer("OUFS",1_8), nwds_a /), &
!xxx        a_ovfs   = (/ 106, transfer("OVFS",1_8), nwds_a /), &
!xxx        a_obwg   = (/ 107, transfer("OBWG",1_8), nwds_a /), &
!xxx        a_sno    = (/ 108, transfer("SNO",1_8),  nwds_a /), &
!xxx        a_res    = (/ 109, transfer("RES",1_8),  nwds_a /), &
!xxx        a_uoc    = (/ 110, transfer("UOC",1_8),  nwds_a /), &
!xxx        a_voc    = (/ 111, transfer("VOC",1_8),  nwds_a /), &
!xxx        a_uice   = (/ 112, transfer("UICE",1_8), nwds_a /), &
!xxx        a_vice   = (/ 113, transfer("VICE",1_8), nwds_a /), &
!xxx        a_gtx    = (/ 114, transfer("GTX",1_8),  nwds_a /), &
!xxx        a_sltx   = (/ 115, transfer("SLTX",1_8), nwds_a /), &
!xxx        a_hadp   = (/ 116, transfer("HADP",1_8), nwds_a /), &
!xxx        a_madp   = (/ 117, transfer("MADP",1_8), nwds_a /), &
!xxx        a_ygwo   = (/ 118, transfer("YGWO",1_8), nwds_a /), &
!xxx        a_ygws   = (/ 119, transfer("YGWS",1_8), nwds_a /), &
!xxx        a_yswo   = (/ 120, transfer("YSWO",1_8), nwds_a /), &
!xxx        a_ysws   = (/ 121, transfer("YSWS",1_8), nwds_a /), &
!xxx        a_yswi   = (/ 122, transfer("YSWI",1_8), nwds_a /), &
!xxx        a_ydep   = (/ 123, transfer("YDEP",1_8), nwds_a /), &
!xxx        a_rofo   = (/ 124, transfer("ROFO",1_8), nwds_a /), &
!xxx        a_sicn   = (/ 125, transfer("SICN",1_8), nwds_a /), &
!xxx        a_obei   = (/ 126, transfer("OBEI",1_8), nwds_a /), &
!xxx        a_ofsg   = (/ 127, transfer("OFSG",1_8), nwds_a /), &
!xxx        a_pmsl   = (/ 128, transfer("PMSL",1_8), nwds_a /), &
!xxx        a_swmx   = (/ 129, transfer("SWMX",1_8), nwds_a /), &
!xxx        a_xsrf   = (/ 130, transfer("XSRF",1_8), nwds_a /), &
!xxx        a_xsfx   = (/ 131, transfer("XSFX",1_8), nwds_a /), &
!xxx        a_tbar   = (/ 132, transfer("TBAR",1_8), nwds_a /), &
!xxx        a_fsnow  = (/ 133, 133, nwds_a /), &
!xxx        a_tcano  = (/ 134, 134, nwds_a /), &
!xxx        a_tcans  = (/ 135, 135, nwds_a /), &
!xxx        a_tbarc  = (/ 136, 136, nwds_a /), &
!xxx        a_tbarcs = (/ 137, 137, nwds_a /), &
!xxx        a_tbarg  = (/ 138, 138, nwds_a /), &
!xxx        a_tbargs = (/ 139, 139, nwds_a /), &
!xxx        a_thliqc = (/ 140, 140, nwds_a /), &
!xxx        a_thliqg = (/ 141, 141, nwds_a /), &
!xxx        a_ancs   = (/ 142, 142, nwds_a /), &
!xxx        a_ancg   = (/ 143, 143, nwds_a /), &
!xxx        a_rmlcs  = (/ 144, 144, nwds_a /), &
!xxx        a_rmlcg  = (/ 145, 145, nwds_a /), &
!xxx        a_fcanm  = (/ 146, 146, nwds_a /), &
!xxx        a_zoln   = (/ 147, 147, nwds_a /), &
!xxx        a_ail    = (/ 148, 148, nwds_a /), &
!xxx        a_cmasv  = (/ 149, 149, nwds_a /), &
!xxx        a_alvis  = (/ 150, 150, nwds_a /), &
!xxx        a_alnir  = (/ 151, 151, nwds_a /), &
!xxx        a_curf   = (/ 152, 152, nwds_a /), &
!xxx        a_ailc   = (/ 153, 153, nwds_a /), &
!xxx        a_slai   = (/ 154, 154, nwds_a /), &
!xxx        a_rmat   = (/ 155, 155, nwds_a /), &
!xxx        a_rmatct = (/ 156, 156, nwds_a /), &
!xxx        a_ta     = (/ 157, 157, nwds_a /), &
!xxx        a_thicec = (/ 158, 158, nwds_a /), &
!xxx        a_naod   = (/ 159, 159, nwds_a /), &
!xxx        a_paic   = (/ 160, 160, nwds_a /), &
!xxx        a_slaic  = (/ 161, 161, nwds_a /)
!xxx
!xxx  !--- nwrds_o is the max number of elements of the ocean horizontal grid
!xxx  !--- that will be passed in a single mpi send or receive
!xxx  !--- This includes 1 overlap longitude (e.g. 257x192)
!xxx  integer, parameter :: nwds_o = (nlon_o+1) * nlat_o
!xxx  integer(kind=8), parameter, dimension(3) :: &
!xxx        o_data = (/ 200, transfer("ODAT",1_8), nwds_o /), &
!xxx        o_gtx  = (/ 201, 201, nwds_o /), &
!xxx        o_oufs = (/ 202, 202, nwds_o /), &
!xxx        o_ovfs = (/ 203, 203, nwds_o /), &
!xxx        o_obea = (/ 204, 204, nwds_o /), &
!xxx        o_obwa = (/ 205, 205, nwds_o /), &
!xxx        o_ogt  = (/ 206, 206, nwds_o /), &
!xxx        o_slt  = (/ 207, 207, nwds_o /), &
!xxx        o_uoc  = (/ 210, 210, nwds_o /), &
!xxx        o_voc  = (/ 211, 211, nwds_o /), &
!xxx        o_cnv  = (/ 212, 212, nwds_o /), &
!xxx        o_psib = (/ 213, 213, nwds_o /), &
!xxx        o_uiso = (/ 214, 214, nwds_o /), &
!xxx        o_viso = (/ 215, 215, nwds_o /), &
!xxx        o_obei = (/ 216, 216, nwds_o /), &
!xxx        o_odpx = (/ 217, 217, nwds_o /), &
!xxx        o_odpy = (/ 218, 218, nwds_o /), &
!xxx        o_tr01 = (/ 219, 219, nwds_o /), &
!xxx        o_sst2 = (/ 220, 220, nwds_o /), &
!xxx        o_hblm = (/ 221, 221, nwds_o /)

  !--- A derived type used to hold meta data associated with a variable
  type vmeta_t
    !--- Variable name (typically ibuf(3) as char but could be anything)
    character(len=32) :: name = " "

    !--- A string to identify the horizontal grid associated with this variable
    character(len=32) :: grid = " "

    !--- Integer tag used in mpi calls
    integer(kind=impi) :: tag = -1

    !--- The number of words passed during each MPI send or receive
    integer :: size = -1
  end type vmeta_t

  !--- nwrds_a is the number of elements on the agcm grid
  !--- that will be passed in a single mpi send or receive
  !--- This includes 1 overlap longitude
  integer, parameter :: nwds_a = (nlon_a+1) * nlat_a

  !--- nwrds_o is the number of elements on the ocean grid
  !--- that will be passed in a single mpi send or receive
  !--- This includes 1 overlap longitude
  integer, parameter :: nwds_o = (nlon_o+1) * nlat_o

  !--- nwrds_d is the number of words that will be passed in a
  !--- single mpi send or receive when using the MSG array
  integer, parameter :: nwds_d = 8

  !--- An array of type vmeta_t to contain info about all known variables
  !--- The name component is derived from the fortran variable names that were
  !--- found in the taginfo.h file with the leading "d_" or "a_" or "o_" removed.
  !--- There are 2 exceptions to this rule and they are for a_ogt and o_ogt which
  !--- are named GT in both these cases and the grid is "atm" or "ocn" accordingly
  type(vmeta_t), save, dimension(83) :: vmeta_list = &
      (/ vmeta_t('DATA',   'atm', 100, nwds_a), &
         vmeta_t('OBEG',   'atm', 101, nwds_a), &
         vmeta_t('GC',     'atm', 102, nwds_a), &
         vmeta_t('GT',     'atm', 103, nwds_a), &
         vmeta_t('SIC',    'atm', 104, nwds_a), &
         vmeta_t('OUFS',   'atm', 105, nwds_a), &
         vmeta_t('OVFS',   'atm', 106, nwds_a), &
         vmeta_t('OBWG',   'atm', 107, nwds_a), &
         vmeta_t('SNO',    'atm', 108, nwds_a), &
         vmeta_t('RES',    'atm', 109, nwds_a), &
         vmeta_t('UOC',    'atm', 110, nwds_a), &
         vmeta_t('VOC',    'atm', 111, nwds_a), &
         vmeta_t('UICE',   'atm', 112, nwds_a), &
         vmeta_t('VICE',   'atm', 113, nwds_a), &
         vmeta_t('GTX',    'atm', 114, nwds_a), &
         vmeta_t('SLTX',   'atm', 115, nwds_a), &
         vmeta_t('HADP',   'atm', 116, nwds_a), &
         vmeta_t('MADP',   'atm', 117, nwds_a), &
         vmeta_t('YGWO',   'atm', 118, nwds_a), &
         vmeta_t('YGWS',   'atm', 119, nwds_a), &
         vmeta_t('YSWO',   'atm', 120, nwds_a), &
         vmeta_t('YSWS',   'atm', 121, nwds_a), &
         vmeta_t('YSWI',   'atm', 122, nwds_a), &
         vmeta_t('YDEP',   'atm', 123, nwds_a), &
         vmeta_t('ROFO',   'atm', 124, nwds_a), &
         vmeta_t('SICN',   'atm', 125, nwds_a), &
         vmeta_t('OBEI',   'atm', 126, nwds_a), &
         vmeta_t('OFSG',   'atm', 127, nwds_a), &
         vmeta_t('PMSL',   'atm', 128, nwds_a), &
         vmeta_t('SWMX',   'atm', 129, nwds_a), &
         vmeta_t('XSRF',   'atm', 130, nwds_a), &
         vmeta_t('XSFX',   'atm', 131, nwds_a), &
         vmeta_t('TBAR',   'atm', 132, nwds_a), &
         vmeta_t('FSNOW',  'atm', 133, nwds_a), &
         vmeta_t('TCANO',  'atm', 134, nwds_a), &
         vmeta_t('TCANS',  'atm', 135, nwds_a), &
         vmeta_t('TBARC',  'atm', 136, nwds_a), &
         vmeta_t('TBARCS', 'atm', 137, nwds_a), &
         vmeta_t('TBARG',  'atm', 138, nwds_a), &
         vmeta_t('TBARGS', 'atm', 139, nwds_a), &
         vmeta_t('THLIQC', 'atm', 140, nwds_a), &
         vmeta_t('THLIQG', 'atm', 141, nwds_a), &
         vmeta_t('ANCS',   'atm', 142, nwds_a), &
         vmeta_t('ANCG',   'atm', 143, nwds_a), &
         vmeta_t('RMLCS',  'atm', 144, nwds_a), &
         vmeta_t('RMLCG',  'atm', 145, nwds_a), &
         vmeta_t('FCANM',  'atm', 146, nwds_a), &
         vmeta_t('ZOLN',   'atm', 147, nwds_a), &
         vmeta_t('AIL',    'atm', 148, nwds_a), &
         vmeta_t('CMASV',  'atm', 149, nwds_a), &
         vmeta_t('ALVIS',  'atm', 150, nwds_a), &
         vmeta_t('ALNIR',  'atm', 151, nwds_a), &
         vmeta_t('CURF',   'atm', 152, nwds_a), &
         vmeta_t('AILC',   'atm', 153, nwds_a), &
         vmeta_t('SLAI',   'atm', 154, nwds_a), &
         vmeta_t('RMAT',   'atm', 155, nwds_a), &
         vmeta_t('RMATCT', 'atm', 156, nwds_a), &
         vmeta_t('TA',     'atm', 157, nwds_a), &
         vmeta_t('THICEC', 'atm', 158, nwds_a), &
         vmeta_t('NAOD',   'atm', 159, nwds_a), &
         vmeta_t('PAIC',   'atm', 160, nwds_a), &
         vmeta_t('SLAIC',  'atm', 161, nwds_a), &
         vmeta_t('DATA', 'ocn', 200, nwds_o), &
         vmeta_t('GTX',  'ocn', 201, nwds_o), &
         vmeta_t('OUFS', 'ocn', 202, nwds_o), &
         vmeta_t('OVFS', 'ocn', 203, nwds_o), &
         vmeta_t('OBEA', 'ocn', 204, nwds_o), &
         vmeta_t('OBWA', 'ocn', 205, nwds_o), &
         vmeta_t('GT',   'ocn', 206, nwds_o), &
         vmeta_t('SLT',  'ocn', 207, nwds_o), &
         vmeta_t('UOC',  'ocn', 210, nwds_o), &
         vmeta_t('VOC',  'ocn', 211, nwds_o), &
         vmeta_t('CNV',  'ocn', 212, nwds_o), &
         vmeta_t('PSIB', 'ocn', 213, nwds_o), &
         vmeta_t('UISO', 'ocn', 214, nwds_o), &
         vmeta_t('VISO', 'ocn', 215, nwds_o), &
         vmeta_t('OBEI', 'ocn', 216, nwds_o), &
         vmeta_t('ODPX', 'ocn', 217, nwds_o), &
         vmeta_t('ODPY', 'ocn', 218, nwds_o), &
         vmeta_t('TR01', 'ocn', 219, nwds_o), &
         vmeta_t('SST2', 'ocn', 220, nwds_o), &
         vmeta_t('HBLM', 'ocn', 221, nwds_o), &
         vmeta_t('MSG', 'msg', 900, nwds_d)  /)

  !--- The list of variables that will be sent from the agcm to the coupler
  integer :: n_atm_to_cpl_list
  character(len=32), save, allocatable, dimension(:) ::  atm_to_cpl_list

  !--- The list of variables that will be sent from the coupler to the agcm
  integer :: n_cpl_to_atm_list
  character(len=32), save, allocatable, dimension(:) :: cpl_to_atm_list

  !--- The list of variables that will be sent from the ogcm to the coupler
  integer :: n_ocn_to_cpl_list
  character(len=32), save, allocatable, dimension(:) ::  ocn_to_cpl_list

  !--- The list of variables that will be sent from the coupler to the ogcm
  integer :: n_cpl_to_ocn_list
  character(len=32), save, allocatable, dimension(:) :: cpl_to_ocn_list

  integer(kind=impi) :: ierr

  !--- member is defined here for compatability with recv_fld and send_fld
  character(len=8) :: member(0:63)

  !--- nbuf is the size of the integer array that is prepended
  !--- to every MPI data transmission done below
  !--- In the past this has always been the 8 word ibuf array
  !--- but this could change in the future
  integer(kind=impi), parameter :: nbuf=8

  !--- Size of local work space used in some routines defined below
  integer, parameter :: maxx=8392704  !---2049x4096

  !--- The master task associated with each component model
  integer(kind=impi) :: cpl_master=-1, atm_master=-1, ocn_master=-1

  logical, save :: com_mpi_initialized = .false.

  contains

    !***************************************************************************
    !--- Initialize certain variables
    !--- This subroutine must be called prior to using any variables, procedures
    !--- etc from com_mpi
    !***************************************************************************
    subroutine com_mpi_init()
      integer(kind=impi) :: myrank
      integer :: idx
      integer :: verbose=0

      !--- Do nothing if already initialized
      if ( com_mpi_initialized ) return

      call mpi_comm_rank ( MPI_COMM_WORLD, myrank, ierr )

      !--- Verify that the horizontal grid resolution parameters are reasonable
      select case (nlon_a)
        case (64, 96, 128, 256)
          !--- These are expected values
        case default
          write(6,'(a,i8,a,i4)') &
            'com_mpi_init: Invalid number of longitudes nlon_a = ',nlon_a, &
            '  on rank ',myrank
          call flush(6)
          call xit("com_mpi_init",-1)
      end select

      select case (nlat_a)
        case (32, 48, 64, 128)
          !--- These are expected values
        case default
          write(6,'(a,i8,a,i4)') &
            'com_mpi_init: Invalid number of latitudes nlat_a = ',nlat_a, &
            '  on rank ',myrank
          call flush(6)
          call xit("com_mpi_init",-2)
      end select

      select case (nlon_o)
        case (192, 256)
          !--- These are expected values
        case default
          write(6,'(a,i8,a,i4)') &
            'com_mpi_init: Invalid number of longitudes nlon_o = ',nlon_o, &
            '  on rank ',myrank
          call flush(6)
          call xit("com_mpi_init",-3)
      end select

      select case (nlat_o)
        case (96, 192)
          !--- These are expected values
        case default
          write(6,'(a,i8,a,i4)') &
            'com_mpi_init: Invalid number of latitudes nlat_o = ',nlat_o, &
            '  on rank ',myrank
          call flush(6)
          call xit("com_mpi_init",-4)
      end select

      !--- WARNING ABOUT THE XLF COMPILER AND STRING INITIALIZATION ---
      !--- It seems that the xlf compiler (and perhaps others) cannot initialize character
      !--- variables correctly when those variables are part of an array.
      !--- If the first element in the list is initialized with a string of a given length
      !--- then all other elements in the list will be truncated at that length.
      !--- e.g. if the first element is initialized as "GT" and the second element is
      !--- initialized as "SIC" then the second element will be truncated
      !--- to 2 characters "SI"
      !--- For this reason each element is defined on a separate line and each
      !--- character array is initialized with blanks for the following lists
      !--- WARNING ABOUT THE XLF COMPILER AND STRING INITIALIZATION ---

      !--- Define the list of variables that will be sent from the agcm to the coupler
#ifdef biogeochem
      n_atm_to_cpl_list = 14
#else
      n_atm_to_cpl_list = 11
#endif
      allocate( atm_to_cpl_list(n_atm_to_cpl_list) )
      do idx=1,n_atm_to_cpl_list
        atm_to_cpl_list(idx) = " "
      enddo

      atm_to_cpl_list( 1) = "OUFS"
      atm_to_cpl_list( 2) = "OVFS"
      atm_to_cpl_list( 3) = "OBEG"
      atm_to_cpl_list( 4) = "OBWG"
      atm_to_cpl_list( 5) = "ROFO"
      atm_to_cpl_list( 6) = "GC"
      atm_to_cpl_list( 7) = "GT"
      atm_to_cpl_list( 8) = "SIC"
      atm_to_cpl_list( 9) = "SICN"
      atm_to_cpl_list(10) = "SNO"
      atm_to_cpl_list(11) = "OFSG"
#ifdef biogeochem
      atm_to_cpl_list(12) = "PMSL"
      atm_to_cpl_list(13) = "SWMX"
      atm_to_cpl_list(14) = "XSRF"
#endif

      !--- Define a list of variables that will be sent from the coupler to the agcm
#if defined biogeochem || defined carbon
      n_cpl_to_atm_list = 7
#else
      n_cpl_to_atm_list = 6
#endif
      allocate( cpl_to_atm_list(n_cpl_to_atm_list) )
      do idx=1,n_cpl_to_atm_list
        cpl_to_atm_list(idx) = " "
      enddo

      cpl_to_atm_list(1) = "GT"
      cpl_to_atm_list(2) = "GC"
      cpl_to_atm_list(3) = "SIC"
      cpl_to_atm_list(4) = "SICN"
      cpl_to_atm_list(5) = "SNO"
      cpl_to_atm_list(6) = "RES"
#if defined biogeochem || defined carbon
      cpl_to_atm_list(7) = "XSFX"
#endif

      !--- Define the list of variables that will be sent from the ogcm to the coupler
#if defined biogeochem || defined carbon
      n_ocn_to_cpl_list = 7
#else
      n_ocn_to_cpl_list = 6
#endif
      allocate( ocn_to_cpl_list(n_ocn_to_cpl_list) )
      do idx=1,n_ocn_to_cpl_list
        ocn_to_cpl_list(idx) = " "
      enddo

      ocn_to_cpl_list(1) = "GT"
      ocn_to_cpl_list(2) = "GC"
      ocn_to_cpl_list(3) = "SIC"
      ocn_to_cpl_list(4) = "SICN"
      ocn_to_cpl_list(5) = "SNO"
      ocn_to_cpl_list(6) = "RES"
#if defined biogeochem || defined carbon
      ocn_to_cpl_list(7) = "XSFX"
#endif

      !--- Define a list of variables that will be sent from the coupler to the ogcm
#ifdef biogeochem
      n_cpl_to_ocn_list = 14
#else
      n_cpl_to_ocn_list = 11
#endif
      allocate( cpl_to_ocn_list(n_cpl_to_ocn_list) )
      do idx=1,n_cpl_to_ocn_list
        cpl_to_ocn_list(idx) = " "
      enddo

      cpl_to_ocn_list( 1) = "OUFS"
      cpl_to_ocn_list( 2) = "OVFS"
      cpl_to_ocn_list( 3) = "OBEG"
      cpl_to_ocn_list( 4) = "OBWG"
      cpl_to_ocn_list( 5) = "ROFO"
      cpl_to_ocn_list( 6) = "GC"
      cpl_to_ocn_list( 7) = "GT"
      cpl_to_ocn_list( 8) = "SIC"
      cpl_to_ocn_list( 9) = "SICN"
      cpl_to_ocn_list(10) = "SNO"
      cpl_to_ocn_list(11) = "OFSG"
#ifdef biogeochem
      cpl_to_ocn_list(12) = "PMSL"
      cpl_to_ocn_list(13) = "SWMX"
      cpl_to_ocn_list(14) = "XSRF"
#endif

      if ( verbose > 0 ) then
        write(6,'(a,i4)')"*** com_mpi INITIALIZED on task ",myrank
        call flush(6)
      endif

      !--- Set a logical flag to indicate that com_mpi has been initialized
      com_mpi_initialized = .true.

    end subroutine com_mpi_init

    !***************************************************************************
    !--- Define groups for coupler, atm, ocn
    !--- For each group assign/determine the master task and group communicator
    !--- This will define: cpl_master, atm_master, ocn_master
    !***************************************************************************
    subroutine define_group(group_name, group_comm)

      !--- A name used to identify this group
      !--- Only the first 3 characters are used
      !--- Valid values are : cpl, atm, ocn
      character(*), intent(in) :: group_name

      !--- The mpi communicator that is assigned to this group
      integer(kind=impi), intent(out) :: group_comm

      !--- local
      integer :: cpl_rank_min, cpl_rank_max
      integer :: atm_rank_min, atm_rank_max
      integer :: ocn_rank_min, ocn_rank_max
      integer :: ivar
      integer :: verbose=0
      character(len=3) :: name
      integer(kind=impi) :: rank, nproc, proc, color
      integer(kind=impi) :: group_rank, group_size

      if ( .not. com_mpi_initialized ) call com_mpi_init()

      if ( group_name(1:3).ne.'cpl' .and. &
           group_name(1:3).ne.'atm' .and. &
           group_name(1:3).ne.'ocn' ) then
        write(6,'(2a)') 'define_group: Invalid group name ',group_name(1:3)
        write(6,'(a)')  'define_group: Valid names are: atm cpl ocn'
        call flush(6)
        call xit('define_group',-1)
      endif

      !---Determine the rank of the calling process in MPI_COMM_WORLD
      call mpi_comm_rank ( MPI_COMM_WORLD, rank, ierr )

      !---Determine the number of processes in MPI_COMM_WORLD
      call mpi_comm_size ( MPI_COMM_WORLD, nproc, ierr )

      if (verbose.gt.10) then
        write(6,'(3a,3i4)') &
          'define_group: group_name=',group_name(1:3), &
          '  MPI_COMM_WORLD,rank,size ',MPI_COMM_WORLD,rank,nproc
      endif

      atm_rank_min = nproc
      atm_rank_max = 0
      ocn_rank_min = nproc
      ocn_rank_max = 0
      cpl_rank_min = nproc
      cpl_rank_max = 0

      !--- Broadcast the name assigned to each process to MPI_COMM_WORLD and
      !--- use the responses to determine process ranges for each sub group
      do proc=0,nproc-1
        !--- Default integer ivar is required for the min/max functions below
        ivar = proc

        if (proc.eq.rank) then
          !--- Broadcast the current group name (passed in by caller)
          name = group_name(1:3)
        else
          name = 'XXX'
        endif

        call mpi_bcast(name, 3_impi, MPI_CHARACTER, proc, MPI_COMM_WORLD, ierr)

        select case( trim(adjustl(name)) )
          case ('atm')
            atm_rank_min = min(atm_rank_min, ivar)
            atm_rank_max = max(atm_rank_max, ivar)
          case ('ocn')
            ocn_rank_min = min(ocn_rank_min, ivar)
            ocn_rank_max = max(ocn_rank_max, ivar)
          case ('cpl')
            cpl_rank_min = min(cpl_rank_min, ivar)
            cpl_rank_max = max(cpl_rank_max, ivar)
          case default
            !--- This should never happen, but ...
            write(6,'(4a)')'define_group: group name ',group_name(1:3),'  Invalid name ',name
            write(6,'(a)') 'define_group: Valid names are: atm cpl ocn'
            call xit('define_group',-2)
        end select

      enddo

      if (verbose.gt.10) then
        call mpi_barrier(MPI_COMM_WORLD, ierr)
        write(6,'(2a,3(a,i3,a,i3))') &
          'define_group: group_name=',group_name(1:3), &
          '  cpl_rank_min=',cpl_rank_min,' cpl_rank_max=',cpl_rank_max, &
          '  atm_rank_min=',atm_rank_min,' atm_rank_max=',atm_rank_max, &
          '  ocn_rank_min=',ocn_rank_min,' ocn_rank_max=',ocn_rank_max
      endif

      !--- Split MPI_COMM_WORLD into sub groups, one group for each of cpl, atm, ocn
      color = MPI_UNDEFINED
      if ((rank.ge.cpl_rank_min).and.(rank.le.cpl_rank_max)) then
        color = 1
      endif
      if ((rank.ge.atm_rank_min).and.(rank.le.atm_rank_max)) then
        color = 2
      endif
      if ((rank.ge.ocn_rank_min).and.(rank.le.ocn_rank_max)) then
        color = 3
      endif
      call mpi_comm_split(MPI_COMM_WORLD,color,rank,group_comm,ierr)

      !--- Assign the master task associated with each group
      !--- The master task is always the task with the lowest rank
      cpl_master = cpl_rank_min
      atm_master = atm_rank_min
      ocn_master = ocn_rank_min

      !--- Assign the member array
      !--- This is only used with send_fld and recv_fld as defined in this module
      do proc=0,nproc-1
       if ((proc.le.cpl_rank_max).and.(proc.ge.cpl_rank_min)) member(proc)='coupler '
       if ((proc.le.atm_rank_max).and.(proc.ge.atm_rank_min)) member(proc)='atmos   '
       if ((proc.le.ocn_rank_max).and.(proc.ge.ocn_rank_min)) member(proc)='ocean   '
      enddo

      if (verbose.gt.10) then
        call mpi_comm_rank(group_comm, group_rank, ierr)
        call mpi_comm_size(group_comm, group_size, ierr)
        call mpi_barrier(MPI_COMM_WORLD, ierr)

        write(6,'(a,9i8)')"color,rank,group_comm,group_rank,group_size: ", &
                           color,rank,group_comm,group_rank,group_size
        call mpi_barrier(MPI_COMM_WORLD, ierr)
      endif

    end subroutine define_group

    !***************************************************************************
    !--- Receive a single logical record (ibuf+data) via MPI
    !***************************************************************************
    subroutine recv_data_rec (rdata, ibuf, origin, rdata_size, tag)

      implicit none

      !--- Real data array to be communicated (received) via MPI
      real, intent(out) :: rdata(:)

      !--- Integer array containing info about the field to be received
      integer, intent(out) :: ibuf(:)

      !--- Rank of the MPI process from which the data was sent
      integer (kind=impi), intent(in)  :: origin

      !--- Length of the data record to be received (e.g. length of rdata)
      integer, intent(in)  :: rdata_size

      !--- The MPI message tag associated with this record
      integer (kind=impi), intent(in)  :: tag

      !--- Local
      real, dimension(:), allocatable :: recv_buf   ! buffer to receive data
      integer :: machine, i, me32o64
      integer :: verbose = 1
      character(len=4) :: ccname
      integer (kind=impi) :: myrank, recv_size, my_real_type
      integer (kind=impi) :: status(MPI_status_size)
      character(len=16) :: recvid, sendid

      !-----------------------------------------------------------

      if ( .not. com_mpi_initialized ) call com_mpi_init()

      !--- Sanity checks on input parameters

      if ( origin .lt. 0 ) then
        write(6,'(a,i8)')'recv_data_rec: Invalid origin task id = ',origin
        call flush(6)
        call xit("RECV_DATA_REC",-1)
      endif

      if ( rdata_size .lt. 0 ) then
        write(6,'(a,i8)')'recv_data_rec: Invalid data size = ',rdata_size
        call flush(6)
        call xit("RECV_DATA_REC",-2)
      endif

      if ( tag .lt. 0 ) then
        write(6,'(a,i8)')'recv_data_rec: Invalid tag = ',tag
        call flush(6)
        call xit("RECV_DATA_REC",-3)
      endif

      if ( size(rdata) .lt. rdata_size ) then
        write(6,'(a,i8)')'recv_data_rec: rdata is to small.  size=',size(rdata)
        call flush(6)
        call xit("RECV_DATA_REC",-4)
      endif

      if ( size(ibuf) .lt. nbuf ) then
        write(6,'(a,i8)')'recv_data_rec: ibuf is too small.  size=',size(ibuf)
        call flush(6)
        call xit("RECV_DATA_REC",-5)
      endif

      !--- Define mpi real type depending on the word size of the execution machine
      machine = me32o64()
      if (machine == 1) then
        my_real_type = MPI_DOUBLE_PRECISION
      else if (machine == 2) then
        my_real_type = MPI_REAL
      else
        call xit('RECV_DATA_REC',-6)
      end if
 
      !--- Verify that we are not receiving from self
      call mpi_comm_rank( MPI_COMM_WORLD, myrank, ierr )
      if (myrank == origin) call xit('RECV_DATA_REC',-7)

      !--- The record to be received will contain ibuf and the data array
      recv_size = rdata_size + nbuf
      allocate( recv_buf(recv_size) )

      !--- Receive data
      call mpi_recv( recv_buf, recv_size, my_real_type, origin, tag, &
                     MPI_COMM_WORLD, status, ierr )

      !-- Extract ibuf from the array that was received
      ibuf(1:nbuf) = recv_buf(1:nbuf)

      !-- Extract data from the array that was received
      rdata(1:rdata_size) = recv_buf(nbuf+1:nbuf+rdata_size)

      if ( verbose.gt.0 ) then
        if ( myrank == atm_master ) then
          recvid = "ATM"
        else if ( myrank == ocn_master ) then
          recvid = "OCN"
        else if ( myrank == cpl_master ) then
          recvid = "CPL"
        else
          recvid = "UNK"
        endif

        if ( origin == atm_master ) then
          sendid = "ATM"
        else if ( origin == ocn_master ) then
          sendid = "OCN"
        else if ( origin == cpl_master ) then
          sendid = "CPL"
        else
         sendid = "UNK"
        endif

        if ( ibuf(3).gt.999 ) then
          !--- Assume ibuf3 represents a 4 character string
          ccname = transfer(ibuf(3),"XXXX")
        else if ( ibuf(3).ge.0 ) then
          !--- Write the integer value of ibuf3 (up to 4 digits) to ccname
          write(ccname,'(i4)')ibuf(3)
        else
          !--- This could be an error, but carry on anyway
          ccname = " "
        endif

        write(6,'(a,i4,2x,4a,1x,a4,1x,i10,1x,a4,5i8)') &
          'recv_data_rec: tag =',tag,trim(recvid),' recvs from ', &
          trim(sendid),': ',ibuf(1:2),ccname,ibuf(4:8)

        if ( verbose.gt.1 ) then
          write(6,'(a,i4,2x,4a,1x,5g14.5)') &
            'recv_data_rec: tag =',tag,trim(recvid),' recvs from ', &
            trim(sendid),': data(1:5)=',rdata(1:5)
        endif
        call flush(6)
      endif

      !--- Clean up
      deallocate(recv_buf)

    end subroutine recv_data_rec

    !***************************************************************************
    !--- Send a single logical record (ibuf + data) via MPI
    !***************************************************************************
    subroutine send_data_rec (rdata, ibuf, destid, rdata_size, tag)

      implicit none

      !--- Real data array to be communicated (received) via MPI
      real, intent(out) :: rdata(:)

      !--- Integer array containing info about the field to be received
      integer, intent(out) :: ibuf(:)

      !--- Rank of the MPI process from which the data was sent
      integer (kind=impi), intent(in)  :: destid

      !--- Length of the data record to be received (e.g. length of rdata)
      integer, intent(in)  :: rdata_size

      !--- The MPI message tag associated with this record
      integer (kind=impi), intent(in)  :: tag

      !--- Local
      real, dimension(:), allocatable :: send_buf   ! buffer to receive data
      integer :: machine, i, me32o64
      integer :: verbose = 1
      character(len=4) :: ccname
      integer (kind=impi) :: myrank, send_size, my_real_type
      integer (kind=impi) :: status(MPI_status_size)
      character(len=16) :: recvid, sendid

      !-----------------------------------------------------------

      if ( .not. com_mpi_initialized ) call com_mpi_init()

      !--- Sanity checks on input parameters

      if ( destid .lt. 0 ) then
        write(6,'(a,i8)')'send_data_rec: Invalid destination task id = ',destid
        call flush(6)
        call xit("SEND_DATA_REC",-1)
      endif

      if ( rdata_size .lt. 0 ) then
        write(6,'(a,i8)')'send_data_rec: Invalid data size = ',rdata_size
        call flush(6)
        call xit("SEND_DATA_REC",-2)
      endif

      if ( tag .lt. 0 ) then
        write(6,'(a,i8)')'send_data_rec: Invalid tag = ',tag
        call flush(6)
        call xit("SEND_DATA_REC",-3)
      endif

      if ( size(rdata) .lt. rdata_size ) then
        write(6,'(a,i8)')'send_data_rec: rdata is to small.  size=',size(rdata)
        call flush(6)
        call xit("SEND_DATA_REC",-4)
      endif

      if ( size(ibuf) .lt. nbuf ) then
        write(6,'(a,i8)')'send_data_rec: ibuf is too small.  size=',size(ibuf)
        call flush(6)
        call xit("SEND_DATA_REC",-5)
      endif

      !--- Define mpi real type depending on the word size of the execution machine
      machine = me32o64()
      if (machine == 1) then
        my_real_type = MPI_DOUBLE_PRECISION
      else if (machine == 2) then
        my_real_type = MPI_REAL
      else
        call xit('SEND_DATA_REC',-6)
      end if
 
      !--- Verify that we are not sending to self
      call mpi_comm_rank( MPI_COMM_WORLD, myrank, ierr )
      if (myrank == destid) call xit('SEND_DATA_REC',-7)

      !--- The record to be received will contain ibuf and the data array
      send_size = rdata_size + nbuf
      allocate( send_buf(send_size) )

      !-- Insert ibuf into the array that will be sent
      send_buf(1:nbuf) = ibuf(1:nbuf)

      !-- Insert the real data into the array that will be sent
      send_buf(nbuf+1:nbuf+rdata_size) = rdata(1:rdata_size)

      !--- Send data
      call mpi_ssend( send_buf, send_size, my_real_type, destid, &
                      tag, MPI_COMM_WORLD, ierr )

      !--- Clean up
      deallocate(send_buf) 

      if ( verbose.gt.0 ) then
        if ( myrank == atm_master ) then
          sendid = "ATM"
        else if ( myrank == ocn_master ) then
          sendid = "OCN"
        else if ( myrank == cpl_master ) then
          sendid = "CPL"
        else
          sendid = "UNK"
        endif

        if ( destid == atm_master ) then
          recvid = "ATM"
        else if ( destid == ocn_master ) then
          recvid = "OCN"
        else if ( destid == cpl_master ) then
          recvid = "CPL"
        else
         recvid = "UNK"
        endif

        if ( ibuf(3).gt.999 ) then
          !--- Assume ibuf3 represents a 4 character string
          ccname = transfer(ibuf(3),"XXXX")
        else if ( ibuf(3).ge.0 ) then
          !--- Write the integer value of ibuf3 (up to 4 digits) to ccname
          write(ccname,'(i4)')ibuf(3)
        else
          !--- This could be an error, but carry on anyway
          ccname = " "
        endif

        write(6,'(a,i4,2x,4a,1x,a4,1x,i10,1x,a4,5i8)') &
          'send_data_rec: tag =',tag,trim(sendid),' sends to ', &
          trim(recvid),':   ',ibuf(1:2),ccname,ibuf(4:8)

        if ( verbose.gt.1 ) then
          write(6,'(a,i4,2x,4a,1x,5g14.5)') &
            'send_data_rec: tag =',tag,trim(sendid),' sends to ', &
            trim(recvid),': data(1:5)= ',rdata(1:5)
        endif
        call flush(6)
      endif

    end subroutine send_data_rec

    !***************************************************************************
    !--- Receive a particular variable from a particular MPI task
    !***************************************************************************
    subroutine recv_data(receiver, sender, name, grid)
      !--- Receive data in the current MPI task (receiver) from another MPI task (sender)
      !--- receiver and sender should be the master task in their respective comm worlds
      !--- Each comm world is associated with a different executable (e.g. coupler, agcm, ogcm)
      !--- The variable to be received is identified by name and grid and will be
      !--- stored in ccdata as such after it arrives

      use com_ccdata

      implicit none

      !--- receiver is the MPI task associated with the destination of the data
      integer(kind=impi) :: receiver

      !--- sender is the MPI task associated with the origin of the data
      integer(kind=impi) :: sender

      !--- name is the variable name of the field to be received
      character(len=*), intent(in) :: name

      !--- grid identifies the grid on which this variable is defined
      character(len=*), intent(in) :: grid

      !--- local
      integer :: verbose = 0
      character(len=32) :: callid, recvid, sendid
      integer :: idx

      !--- Integer parameters passed to mpi routines
      integer(kind=impi) :: mynode, ierr, curr_tag
      integer :: curr_size

      !--- Local buffer and work space
      real               :: wrk(maxx)
      integer            :: ibuf(8)

      if ( .not. com_mpi_initialized ) call com_mpi_init()

      call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )

      !--- Communication with another executable is only done from the master task
      !--- Do nothing if this is not the receiver
      if (mynode .ne. receiver) return

      !--- Define some strings used in diagnostic/error messages
      if ( receiver == atm_master ) then
        recvid = "ATM"
      else if ( receiver == ocn_master ) then
        recvid = "OCN"
      else if ( receiver == cpl_master ) then
        recvid = "CPL"
      else
        recvid = "UNK"
      endif

      if ( sender == atm_master ) then
        sendid = "ATM"
      else if ( sender == ocn_master ) then
        sendid = "OCN"
      else if ( sender == cpl_master ) then
        sendid = "CPL"
      else
        sendid = "UNK"
      endif

      callid = trim(adjustl(recvid))//" receives from "//trim(adjustl(sendid))//":"

      !--- Determine the tag and data array size to be used with this field
      curr_tag  = -1
      curr_size = -1
      do idx=1,size(vmeta_list)
        if ( trim(adjustl(name)) .eq. trim(adjustl(vmeta_list(idx)%name)) .and. &
             trim(adjustl(grid)) .eq. trim(adjustl(vmeta_list(idx)%grid)) ) then
          curr_tag  = vmeta_list(idx)%tag
          curr_size = vmeta_list(idx)%size
          exit
        endif
      enddo
      if (curr_tag == -1 .or. curr_size == -1 ) then
        write(6,'(8a)')'recv_data: ',trim(callid), &
                       ' Unknown variable name --> ',trim(name),' <--', &
                       ' on grid --> ',trim(grid),' <--'
        call flush(6)
        call xit("RECV_DATA", -1)
      endif

      !--- Receive the desired record from sender
      call recv_data_rec (wrk, ibuf, sender, curr_size, curr_tag)

      !--- Store the record just received in ccdata for use later
      call store_ccdata(trim(adjustl(name)), trim(adjustl(grid)), &
                        ibuf, wrk, noise=0)

      if (verbose.gt.0) then
        write(6,'(3a,a4,1x,i10,1x,a4,1x,5i8)') &
          'recv_data: ',trim(callid),' ibuf = ',ibuf(1:8)
        if (verbose.gt.1) then
          write(6,'(3a,10g12.3)')'recv_data: ',trim(callid),' data = ',wrk(1:10)
        endif
        call flush(6)
      endif

    end subroutine recv_data

    !***************************************************************************
    !--- Send a particular variable to a particular MPI task
    !***************************************************************************
    subroutine send_data(sender, receiver, name, grid)
      !--- Send data from the current MPI task (sender) to another MPI task (receiver)
      !--- sender and receiver should be the master task in their respective comm worlds
      !--- Each comm world is associated with a different executable (e.g. coupler, agcm, ogcm)
      !--- The variable to send is identified by name and grid and must be stored
      !--- in ccdata prior to this call

      use com_ccdata

      implicit none

      !--- sender is the MPI task associated with the origin of the data
      integer(kind=impi) :: sender

      !--- receiver is the MPI task associated with the destination of the data
      integer(kind=impi) :: receiver

      !--- name is the variable name of the field to be received
      character(len=*), intent(in) :: name

      !--- grid identifies the grid on which this variable is defined
      character(len=*), intent(in) :: grid

      !--- local
      integer :: verbose = 0
      character(len=32) :: callid, recvid, sendid
      integer :: idx

      !--- Integer parameters passed to mpi routines
      integer(kind=impi) :: mynode, ierr, curr_tag
      integer :: curr_size

      !--- Local buffer and work space
      real               :: wrk(maxx)
      integer            :: ibuf(8)

      if ( .not. com_mpi_initialized ) call com_mpi_init()

      call mpi_comm_rank( MPI_COMM_WORLD, mynode, ierr )

      !--- Communication with another executable is only done from the master task
      !--- Do nothing if this is not the sender
      if (mynode .ne. sender) return

      !--- Define some strings used in diagnostic/error messages
      if ( receiver == atm_master ) then
        recvid = "ATM"
      else if ( receiver == ocn_master ) then
        recvid = "OCN"
      else if ( receiver == cpl_master ) then
        recvid = "CPL"
      else
        recvid = "UNK"
      endif

      if ( sender == atm_master ) then
        sendid = "ATM"
      else if ( sender == ocn_master ) then
        sendid = "OCN"
      else if ( sender == cpl_master ) then
        sendid = "CPL"
      else
        sendid = "UNK"
      endif

      callid = trim(adjustl(sendid))//" sends to "//trim(adjustl(recvid))//":"

      !--- Determine the tag and data array size to be used with this field
      curr_tag  = -1
      curr_size = -1
      do idx=1,size(vmeta_list)
        if ( trim(adjustl(name)) .eq. trim(adjustl(vmeta_list(idx)%name)) .and. &
             trim(adjustl(grid)) .eq. trim(adjustl(vmeta_list(idx)%grid)) ) then
          curr_tag  = vmeta_list(idx)%tag
          curr_size = vmeta_list(idx)%size
          exit
        endif
      enddo
      if (curr_tag == -1 .or. curr_size == -1 ) then
        write(6,'(8a)')'send_data: ',trim(callid), &
                       ' Unknown variable name --> ',trim(name),' <--', &
                       ' on grid --> ',trim(grid),' <--'
        call flush(6)
        call xit("SEND_DATA", -1)
      endif

      !--- Retrieve this field from internal storage in ccdata
      call retrieve_ccdata(trim(adjustl(name)), trim(adjustl(grid)), &
                           ibuf, wrk, noise=0)

      !--- Send the desired record to receiver
      call send_data_rec(wrk, ibuf, receiver, curr_size, curr_tag)

      if (verbose.gt.0) then
        write(6,'(3a,a4,1x,i10,1x,a4,1x,5i8)') &
          'send_data: ',trim(callid),' ibuf = ',ibuf(1:8)
        if (verbose.gt.1) then
          write(6,'(3a,10g12.3)')'send_data: ',trim(callid),' data = ',wrk(1:10)
        endif
        call flush(6)
      endif

    end subroutine send_data

!***************************************************************************
!--- The following routines are depreciated but are maintained for now
!***************************************************************************

    !***************************************************************************
    !--- send_fld is depreciated but should be kept here for testing etc
    !***************************************************************************
    subroutine send_fld (array, ibuf, destid, info_arr)

      implicit none

      !--- Data to be communicated (sent) via MPI
      real, intent(in) :: array(:)

      !--- 8 word integer array containing info about the field to be sent
      integer, intent(in) :: ibuf(:)

      !--- Rank of the MPI process to which the data will be sent
      integer (kind=impi), intent(in) :: destid

      !--- info_arr(1) = tagid
      !--- info_arr(2) = NOT USED -- currently the same as info_arr(1)
      !--- info_arr(3) = max size of the array
      integer, intent(in) :: info_arr(3)

      !--- Local
      integer(kind=impi) :: myrank, mpiproc, proc 
      integer(kind=impi) :: coupler, atmos, ocean

      real, dimension(:), allocatable :: array_out
      integer :: nsize, machine ,i, me32o64
      integer :: verbose = 1
      character(len=4) :: cckind, ccname
      integer (kind=impi) :: tagid, nsize_mpi, my_real_type
 
      !----------------------------------------------------------

      if ( size(ibuf) .lt. 8 ) then
        write(6,'(a,i8)') &
          'send_fld: ibuf must be at least 8 words long. current size=',size(ibuf)
        call xit("SEND_FLD",-1)
      endif

      !--- Define mpi real type depending on the word size of the execution machine
      machine = me32o64()
      if (machine == 1) then
        my_real_type = MPI_DOUBLE_PRECISION
      else if (machine == 2) then
        my_real_type = MPI_REAL
      else
        call xit ('SEND_FLD',-2)
      end if

      !--- Assume ibuf1 represents a 4 character string
      cckind = transfer(ibuf(1),"XXXX")
      if ( ibuf(3).gt.999 ) then
        !--- Assume ibuf3 represents a 4 character string
        ccname = transfer(ibuf(3),"XXXX")
      else if ( ibuf(3).ge.0 ) then
        !--- Otherwise write the integer value of ibuf3 (up to 4 digits) to ccname
        !--- This will be (in some cases) the same as info_arr(2)
        write(ccname,'(i4)')ibuf(3)
      else
        !--- This could be an error, but carry on anyway
        ccname = " "
      endif
      if (verbose.gt.10) then
        write(6,'(4a)')'send_fld: cckind=',cckind,'  ccname = ',ccname
      endif

      !--- Check to see that I am not trying to send to myself
      call mpi_comm_rank ( MPI_COMM_WORLD, myrank, ierr )
      if (myrank == destid)  call xit ('SEND_FLD',-3)

      !--- Get the integer tag corresponding to the field to be sent
      tagid = info_arr(1)

      !--- Check its validity. Should between 100 and 999 inclusively.
      !--- If it fails it might be because the info_arr passed to 
      !--- this routine was wrong.
      if ((tagid < 100).or.(tagid > 999)) call xit ('SEND_FLD',-4)

      !--- Get from the table the size of the array to be sent
      nsize = info_arr(3)

      !--- allocate the data array
      allocate( array_out(nbuf+nsize) )

      !--- The frst 8 elements of the data array contain ibuf(1:8)
      array_out(1:nbuf) = ibuf(1:nbuf)

      !--- The remainder of the data array contains the user supplied data values
      array_out(nbuf+1:nbuf+nsize) = array(1:nsize)

      nsize_mpi = nsize+nbuf

!DBG #define DBG_SEND_FLD
#ifdef DBG_SEND_FLD
      write(6,'(a,4i8)')'send_fld: myrank,nsize_mpi,destid,tagid: ', &
                           myrank,nsize_mpi,destid,tagid
      write(6,'(2a)')'send_fld: name = ',trim(ccname)
      write(6,'(a,1x,a4,1x,i10,1x,a4,5i8)')'send_fld: ',ibuf(1:2),ccname,ibuf(4:8)
      write(6,'(a,5g16.7)')'send_fld: data(1:5) = ',array(1:5)
      call flush(6)
#endif

      !--- Send data
      call mpi_ssend ( array_out, nsize_mpi, my_real_type, destid, &
                       tagid, MPI_COMM_WORLD, ierr )

#ifdef DBG_SEND_FLD
      write(6,'(2a)')'send_fld: After call MPI_SSEND ',trim(ccname)
      call flush(6)
#endif

      !--- Clean up
      deallocate(array_out)

      if ( verbose.gt.0) then
        write(6,'(1a,i4,2x,a8,a,a8,a,1x,a4,1x,i10,1x,a4,5i8)') &
          'send_fld: tag =',tagid,trim(member(myrank)),'      sends to ', &
          trim(member(destid)),': ',ibuf(1:2),ccname,ibuf(4:8)
      endif

      call flush(6)

    end subroutine send_fld

    !***************************************************************************
    !--- recv_fld is depreciated but should be kept here for testing etc
    !***************************************************************************
    subroutine recv_fld (array, ibuf, origid, info_arr)

      implicit none

      integer(kind=impi) :: myrank, mpiproc, proc 
      integer(kind=impi) :: coupler, atmos, ocean
      integer(kind=impi) :: status(MPI_status_size)

      !--- Data to be communicated (received) via MPI
      real, intent(out) :: array(:)

      !--- 8 word integer array containing info about the field to be received
      integer, intent(out) :: ibuf(:)

      !--- Rank of the MPI process from which the data was sent
      integer (kind=impi), intent(in)  :: origid

      !--- info_arr(1) = tagid
      !--- info_arr(2) = NOT USED -- currently the same as info_arr(1)
      !--- info_arr(3) = max size of the array
      integer, intent(in)  :: info_arr(3)

      !--- Local
      real, dimension(:), allocatable :: array_in
      integer :: nsize, machine, i, me32o64
      integer :: verbose = 1
      character(len=4) :: cckind, ccname
      integer (kind=impi) :: tagid, nwds_in, my_real_type

      !-----------------------------------------------------------

      if ( size(ibuf) .lt. 8 ) then
        write(6,'(a,i8)') &
          'recv_fld: ibuf must be at least 8 words long. current size=',size(ibuf)
        call xit("RECV_FLD",-1)
      endif

      !--- Define mpi real type depending on the word size of the execution machine
      machine = me32o64()
      if (machine == 1) then
        my_real_type = MPI_DOUBLE_PRECISION
      else if (machine == 2) then
        my_real_type = MPI_REAL
      else
        call xit ('RECV_FLD',-2)
      end if
 
      !--- Check to see that I am not trying to receive from myself
      call mpi_comm_rank ( MPI_COMM_WORLD, myrank, ierr )
      if (myrank == origid)  call xit ('RECV_FLD',-3)

      !--- Get the tagid belonging to the field to be received.
      tagid = info_arr(1)

      !--- Check its validity. Should between 100 and 999 inclusively.
      !--- If it fails it might be because the info_arr passed to this
      !--- routine was wrong.
      if ((tagid < 100).or.(tagid > 999)) call xit ('RECV_FLD',-4)

      !--- Get from the table the size of the array to be received.
      nsize = info_arr(3)

      !--- actual variable to be received will contain its ibuf and the array
      nwds_in = nsize+nbuf

      !--- Define the size of the incoming array
      allocate( array_in(nwds_in) )

!DBG #define DBG_RECV_FLD
#ifdef DBG_RECV_FLD
      write(6,'(a,4i8)')'recv_fld: myrank,nwds_in,origid,tagid: ', &
                                   myrank,nwds_in,origid,tagid
      call flush(6)
#endif

      !--- Receive data
      call mpi_recv ( array_in, nwds_in, my_real_type, origid, tagid, &
                       MPI_COMM_WORLD, status,ierr )

      !-- Extract ibuf from the array that was received
      ibuf(1:nbuf) = array_in(1:nbuf)

      !-- Extract data from the array that was received
      array(1:nsize) = array_in(nbuf+1:nbuf+nsize)

      !--- Assume ibuf1 represents a 4 character string
      cckind = transfer(ibuf(1),"XXXX")
      if ( ibuf(3).gt.999 ) then
        !--- Assume ibuf3 represents a 4 character string
        ccname = transfer(ibuf(3),"XXXX")
      else if ( ibuf(3).ge.0 ) then
        !--- Write the integer value of ibuf3 (up to 4 digits) to ccname
        !--- This will be (in some cases) the same as info_arr(2)
        write(ccname,'(i4)')ibuf(3)
      else
        !--- This could be an error, but carry on anyway
        ccname = " "
      endif
      if (verbose.gt.10) then
        write(6,'(4a)')'recv_fld: kind=',cckind,'  name = ',ccname
      endif

#ifdef DBG_RECV_FLD
      write(6,'(a)')'recv_fld: After call MPI_RECV'
      write(6,'(a,1x,a4,1x,i10,1x,a4,5i8)')'recv_fld: ',ibuf(1:2),ccname,ibuf(4:8)
      write(6,'(a,5g16.7)')'recv_fld: data(1:5) = ',array_in(9:13)
      call flush(6)
#endif

      if ( verbose.gt.0 ) then
        write(6,'(1a,i4,2x,a8,a,a8,a,1x,a4,1x,i10,1x,a4,5i8)') &
          'recv_fld: tag =',tagid,trim(member(myrank)),' receives from ', &
          trim(member(origid)),': ',ibuf(1:2),ccname,ibuf(4:8)
        call flush(6)
      endif

      !--- Clean up
      deallocate(array_in) 

    end subroutine recv_fld

end module com_mpi
