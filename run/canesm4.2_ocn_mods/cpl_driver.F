#include "CPP_I"
#include "CPP_I_ocean"
#define QUOTEMAC(x) #x
#define QUOTEMACVAL(x) QUOTEMAC(x)
#if defined coupler_cgcm && !defined coupler_sa
      PROGRAM cpl_driver
      
C=======================================================================
C
C  MPI Coupler for CGCM3
C          
C
C  * MODIFICATION HISTORY
C
C    OCT 17/07 C. CURRY
C
C       IN CONC. SCENARIOS, SET 2D SFC. TRACERS TO CURRENT PPM VALUES.
C
C    AUG 22/01 DANIEL ROBITAILLE
C
C       ADDED OCEAN/COUPLER ONLY MODE
C
C    MAY 16/01 DANIEL ROBITAILLE
C
C       ADDED SLAB OCEAN OPTION AND REPLACED COMBOA BY B.MIVILLE O2AGRID
C
C    AUG 10/00 DANIEL ROBITAILLE
C     
C       ADDED OBEI (Below freezing point heat correction in NCOM)
C          
C    SEP 16/99 SCOTT TINIS
C
C       PORTED THE CODE FROM THE COUPLER3.F GENERATING SCRIPT ON HIRU TO
C       THIS BETA STAND-ALONE VERSION.
C
C    MAY ??/99 SCOTT TINIS
C
C       FIRST TEST VERSION CREATED FOR CGCM3.
C
C
C
C=======================================================================
#ifdef use_cancpl
      use com_cpl
#endif

      interface
        subroutine dbg_out(msg, caller, line, year, mon)
          character*(*) :: msg, caller
          integer :: line
          integer, optional :: year, mon
        end subroutine dbg_out
      end interface

#include "mpi_ocean.h"
      
#include "coupling.h"
#include "taginfo.h"

#include "cpl_iounit.h"
#include "cpl_ibuf.h"

      INTEGER OCDATA(8)
      INTEGER MSG(8)
      INTEGER CTRL(8)

      INTEGER   LON,LAT,OLON,OLAT,LEVMAX
      PARAMETER (LON=_LON_)
      PARAMETER (LAT=_LAT_) 
      PARAMETER (OLON=_OLON_)
      PARAMETER (OLAT=_OLAT_)
      PARAMETER (LEVMAX=50)        ! Maximum number of vertical levels

      REAL CFREQ        ! Coupling Frequency
      PARAMETER (CFREQ=86400.)


C     * 2-D FIELDS ON THE ATMOSPHERIC GRID.

      REAL OGT (LON,LAT)
      REAL GC  (LON,LAT)
      REAL SIC (LON,LAT), SNO (LON,LAT), SICN (LON,LAT)

      !--- SICN_CRT is the minimum value of SICN for which a grid box
      !--- is considered to be ice covered.
      real, parameter :: sicn_crt = 0.15
      real :: sicn_val

      !--- GTFSW is the freezing point of sea water
      real, parameter :: gtfsw = 271.2

      logical :: log_ice_check = .false.
      integer :: chkerr
      integer, parameter :: nfchk=581
      character(256) :: usr_home = ' '

      REAL OUFS(LON,LAT), OVFS(LON,LAT)
      REAL UOC (LON,LAT), VOC (LON,LAT)
      REAL OBEI(LON,LAT)
      REAL OBEG(LON,LAT), OBWG(LON,LAT)
      REAL ROFO(LON,LAT)
      REAL RES_AGCM (LON,LAT), RES_CLIM(LON,LAT)
      REAL UICE(LON,LAT), VICE(LON,LAT)

      REAL OFSG(LON,LAT), PMSL(LON,LAT), SWMX(LON,LAT)
      REAL XCO2(LON,LAT), FCOK(LON,LAT)
      REAL FCO2(LON,LAT), FCOO(LON,LAT)
      REAL FCOL(LON,LAT)

c    CC:
      REAL, PARAMETER ::   XCO2conv = 44.011/28.97
      INTEGER N

C     * Fields needed for emission scenarios
      REAL EM_CO2(LON,LAT)
      REAL EM_CO2_MONTH(LON,LAT,0:13),EM_CO2_MONTH_TIME(3,0:13)
      INTEGER EM_CO2_MOD, EM_CO2_OFFSET

C     REAL EM_CH4(LON,LAT)
C     REAL EM_CH4_MONTH(LON,LAT,0:13),EM_CH4_MONTH_TIME(3,0:13)
C     INTEGER EM_CH4_MOD, EM_CH4_OFFSET

C     REAL EM_N2O(LON,LAT)
C     REAL EM_N2O_MONTH(LON,LAT,0:13),EM_N2O_MONTH_TIME(3,0:13)
C     INTEGER EM_N2O_MOD, EM_N2O_OFFSET

C     REAL EM_CFC11(LON,LAT)
C     REAL EM_CFC11_MONTH(LON,LAT,0:13),EM_CFC11_MONTH_TIME(3,0:13)
C     INTEGER EM_CFC11_MOD, EM_CFC11_OFFSET

C     REAL EM_CFC12(LON,LAT)
C     REAL EM_CFC12_MONTH(LON,LAT,0:13),EM_CFC12_MONTH_TIME(3,0:13)
C     INTEGER EM_CFC12_MOD, EM_CFC12_OFFSET

#ifdef coupler_ghg
C     * Fields needed for GHG scenarios

      REAL GHG(8)

      REAL GHG_CO2
      REAL GHG_CO2_MONTH(0:13),GHG_CO2_MONTH_TIME(3,0:13)
      INTEGER GHG_CO2_MOD, GHG_CO2_OFFSET

      REAL GHG_CH4
      REAL GHG_CH4_MONTH(0:13),GHG_CH4_MONTH_TIME(3,0:13)
      INTEGER GHG_CH4_MOD, GHG_CH4_OFFSET

      REAL GHG_N2O
      REAL GHG_N2O_MONTH(0:13),GHG_N2O_MONTH_TIME(3,0:13)
      INTEGER GHG_N2O_MOD, GHG_N2O_OFFSET

      REAL GHG_CFC11
      REAL GHG_CFC11_MONTH(0:13),GHG_CFC11_MONTH_TIME(3,0:13)
      INTEGER GHG_CFC11_MOD, GHG_CFC11_OFFSET

      REAL GHG_CFC12
      REAL GHG_CFC12_MONTH(0:13),GHG_CFC12_MONTH_TIME(3,0:13)
      INTEGER GHG_CFC12_MOD, GHG_CFC12_OFFSET
#endif

#ifdef coupler_aerosols
C     * Fields needed for aerosols loading patterns
      REAL NAOD(LON,LAT)
      REAL NAOD_MONTH(LON,LAT,0:13),NAOD_MONTH_TIME(3,0:13)
      INTEGER NAOD_MOD, NAOD_OFFSET
#endif

      REAL BETA_LAKES(LON,LAT) ! LAKE BETAS (1=LAKES, 0=LAND/SEA)
      REAL OGT_AGCM(LON,LAT)  ! OGT RECEIVED FROM AGCM AND MOFIFIED BY LAKES
       
      REAL YGWO(LON,LAT)
      REAL YGWS(LON,LAT)
      REAL YSWO(LON,LAT)
      REAL YSWS(LON,LAT)
      REAL YSWI(LON,LAT)
      REAL YDEP(LON,LAT)

C     * 2-D FIELDS ON THE OCEANIC GRID.

      REAL OGT_O (OLON,OLAT)
      REAL OUFS_O(OLON,OLAT), OVFS_O(OLON,OLAT)
      REAL OBEA_O(OLON,OLAT), OBWA_O(OLON,OLAT)
      REAL SLT   (OLON,OLAT), SST2  (OLON,OLAT), HBLM(OLON,OLAT)
      REAL UOC_O (OLON,OLAT), VOC_O (OLON,OLAT)
      REAL UOC_CO(OLON,OLAT), VOC_CO(OLON,OLAT)     
      REAL OBEI_O(OLON,OLAT)
      REAL CLIM_BCH_O(OLON,OLAT)


      REAL QSOL_O(OLON,OLAT), P_O(OLON,OLAT), XKW_O(OLON,OLAT)
      REAL XCO2_O(OLON,OLAT), FCOO_O(OLON,OLAT), SICN_O(OLON,OLAT)
# ifdef bio_Fe_mask
      REAL BLFE_O(OLON,OLAT,LEVMAX)
# endif

C     * Variables from the data description file 
      REAL    LONO  (OLON,OLAT)        !  Ocean grid longitudes (centre)
      REAL    LONH  (OLON,OLAT)        !  Ocean grid longitudes (edge)
      REAL    LATO  (OLON,OLAT)        !  Ocean grid latitudes (centre)
      REAL    LATH  (OLON,OLAT)        !  Ocean grid latitude (edge)
      CHARACTER*8 DSOURCE              !  Data Source (currently model type OGCM1,2,3)
      CHARACTER*8 GTYPE                !  Grid type (Currently only LL)
      REAL    CPLRADIUS                !  Radius of the earth 
      REAL    DEPO  (LEVMAX)           !  Ocean grid depths (middle)
      REAL    DEPOH (LEVMAX)           !  Ocean grid depths (bottom)
      REAL    CPL_ZBOT  (OLON,OLAT)    !  Depth of bottom of ocean
      REAL    BASN  (OLON,OLAT)        !  Original basin number
      REAL    IBASIN(OLON,OLAT)        !  Basin number assigned to each ocean grid

      INTEGER NLON,NLAT,NLEV           !  Number of latitude, longitude and vertical points in
                                       !  the ocean model according to the data description file

      REAL    DELO  (OLON,OLAT)        !  Ocean grid areas
      REAL    DX    (OLON,OLAT)        !  East-West ocean grid cell extent
      REAL    DY    (OLON,OLAT)        !  North-South ocean grid cell extent

      REAL    BETAO (OLON,OLAT)        !  Ocean grid beta (1=ocean 0=land)
      REAL    BETAA (LON,LAT)          !  Atmosphere grid beta (1=ocean, 0=land)
      REAL    DEPTH                    !  Depth of the upper ocean layer (m)

# ifdef river_spread
C     * Variables for river spreading code

      INTEGER NSPREAD
      INTEGER RIVER_SPREAD_ARRAY(LON*LAT,2)
      REAL SPREAD_FRACT(LON*LAT)

# endif

C     * Variables for daily climatological values

      REAL    D_CLIM_BCH_O(OLON,OLAT,0:366) !  Daily Climatological ocean chlorophyll on ocean grid
      REAL    D_CLIM_TIME(3,0:366)          !  cyear, cday and csec for the daily climatological fields
      REAL    SOLICEMSK(OLON,OLAT)
      INTEGER MLON,MLAT,III,JJJ,IO,JO

C     * Variables for monthly climatological values

      REAL    M_CLIM_RES   (LON,LAT,0:13)   !  Monthly Climatological residual on atmosphere grid
      REAL    M_CLIM_ICE   (LON,LAT,0:13)   !  Monthly Climatological sea ice amount on atmosphere grid
      REAL    M_CLIM_TEMP_O(OLON,OLAT,0:13) !  Monthly Climatological temperature on ocean grid
      REAL    M_CLIM_SALT_O(OLON,OLAT,0:13) !  Monthly Climatological salinity on ocean grid
      REAL    M_HCORR(OLON,OLAT,0:13)       !  Monthly Heat corrections on ocean grid; will be interpolated daily
      REAL    M_MCORR(OLON,OLAT,0:13)       !  Monthly Moisture corrections on ocean grid; will be interpolated daily
      REAL    M_CLIM_TIME(3,0:13)           !  cyear, cday and csec for the monthly climatological fields

      REAL    SIC12(LON,LAT)                !  =1 if Climatological SIC has a grid point always ice-covered 
      LOGICAL ICE_TEST

      REAL    M_HCORR2(OLON,OLAT,0:13)      !  Monthly Heat corrections on ocean grid; will stay constant between mid-months
      REAL    M_MCORR2(OLON,OLAT,0:13)      !  Monthly Moisture corrections on ocean grid; will stay constant between mid-months

C     * COUPLING MODELS OPTIONS

      INTEGER OCNMOD         ! Ocean type switch
C                               (0=specified T, 1=slabocean, 2=NCOM)
      INTEGER ICEMOD         ! Ice type switch
C                               (0=specified ice, 1=thermodynamic + cavitating ice dynamics)
      INTEGER RIVMOD         ! Runoff switch
C                               (0=specified runoff, 1=river routing scheme, 2=flinging scheme)
      INTEGER IFLUX          ! Flux switch
C                               (0=adaptation, 1=flux correction, 2=no flux correction)
      INTEGER COUPLERMOD     ! Coupling type
C                               (0=standard mode,  1=ocean/coupler only mode)

#   include "ctem.h"

C
C     Variables related to reading CTEM fields (that are to be sent back to the atm) from a file
C
      !--- integer switch used to determine the type of data (e.g. daily climatology or
      !--- multi-year daily averages) in the file to be read
      integer :: ctem_read_type = 1

      !--- Name of input file containing CTEM data
      character(len=256) :: ctem_read_file = ' '

      !--- integer switch for ctem write (currently not used)
      integer :: ctem_write_type = 1

      !--- The year and month for which data was written is returned from ctem_write_fld
      integer :: ctem_write_year = 0
      integer :: ctem_write_month = 0

      !--- Name of output file containing CTEM data
      character(len=256) :: ctem_write_file = ' '

      !--- Name of a local file to hold CTEM data for the current month
      character(len=256) :: ctem_local_file = ' '

      !--- Logical flags sent to cc_save
      logical :: cc_save_clobber, cc_save_append, cc_save_del_local

      !--- Used for timing calls to ctem_... routines
      integer :: time_values(8)
      real :: time_in, time_out

C
C     VARIABLES RELATED TO Specified OCEAN -----\
C
      !--- integer switch for reading specified atm boundary conditions from a file
      INTEGER :: specified_bc = 0

      !--- Name of file containing specified boundary conditions
      !--- In the case of multi-year boundary conditions this will be a prefix
      !--- If specified_bc_file is blank then read from the "AN" file
      character(len=256) :: specified_bc_file = ' '

      !--- year/day/sec used to read multi-year specified atm bc from a file
      INTEGER year_atm, day_atm, sec_atm

      REAL GC_AGCM(LON,LAT), SIC_AGCM(LON,LAT), SICN_AGCM(LON,LAT)
C
C    -------------------------------------------/

C     * UNRESOLVED LAKES AND INLAND SEAS

      INTEGER NLAKES         ! Number of cells which are inland sea/lake points
      INTEGER LAKESI(100)    ! Longitude of lake points
      INTEGER LAKESJ(100)    ! Latitude of lake points

C     * Constant for slabocean
      REAL   CP              ! Heat Capacity DEP meters of sea water (W m-2 k-1)
      PARAMETER (CP=1025.*50.*4.09E+3)  ! DNSW * DEP * CPW

C     * Constants for below-freezing temperature conversion
      REAL HF                !Latent heat of fusion (=HS-HF=2.834E6-2.501E6) (J kg-1)
      PARAMETER (HF=0.333E6)

      REAL SICMIN            
      PARAMETER (SICMIN=45.0)

C     * TIME-RELATED VARIABLES

      INTEGER ICOUNT         ! Number of loops counter in the coupler module
      INTEGER NCOUNT         ! Number of loops (days) for the coupler to execute
                             !  before stoppoing and resubmitting itself to the NQS queue
      REAL    DELT           ! AGCM time step in seconds

      INTEGER ATMSTEPS       ! Coupling Frequency for the Atmospheric model (in seconds)
      INTEGER OCNSTEPS       ! Coupling Frequency for the Ocean model (in seconds)

      LOGICAL COUPLING_ATMOS ! Become true if coupling is needed with atmosphere durent current loop
      
      LOGICAL COUPLING_OCEAN ! Become true if coupling is needed with ocean during current loop

      REAL CYEAR             ! Compressed time year    (... -2, -1, 0, 1, 2 ....)
      REAL CDAY              ! Compressed time day     (1, 2, 3 ...   364, 365)
      REAL CSEC              ! Compressed time second  (0, 1, 2 ...   86398, 86399)

      REAL YEAR              ! Extended time year   (... -2, -1, 0, 1, 2 ....)
      REAL MONTH             ! Extended time month  (1, 2, 3 ...  12)
      REAL DAY               ! Extended time day    (1, 2, 3 ...  28/30/31 depending on month )
      REAL HOUR              ! Extended time hour   (0, 1, 2 ...  23)
      REAL MINUTE            ! Extended time minute (0, 1, 2 ...  59)
      REAL SECOND            ! Extended time second (0, 1, 2 ...  59)

      REAL TSECOND           ! Total number of seconds (obtained from compressed time cyear/cday/csec)
      REAL TMP_TIME(3)       ! Temporary time array (cyear,cday,csec)

      INTEGER CSTEP          ! Number of coupling step done in the run
      INTEGER TIMELABEL      ! Timestamp to use in output file (YYYYMMDD)
      
      INTEGER KSTEP          ! AGCM timestep (calculated in coupler)

      LOGICAL MONTH_END      ! Becomes true during the last loop of a calendar month


      LOGICAL WRTAVO

      INTEGER I,II,J,JJ,M,K

      INTEGER IOS

      character(len=512) :: strng, strng2
      character(len=512) :: caller_file_name =
     &  __FILE__
      integer :: caller_line
      integer :: stop_day = 1

!      !--- Work space used to hold data passed via MPI
!      integer, parameter :: max_wrk=8392704  !---2049x4096
!      real(kind=8) :: wrk(max_wrk)

C-----------------------------------------------------------------------
C For OGCM initialization
C-----------------------------------------------------------------------

#include "top.h"
#include "ocean.h"
#include "surface.h"

#include "timer.h"

      integer iprnt, iaver, iyears, loop, nsteps
      
      real t1, t2, w1, w2
      real w1_ocn, w2_ocn
      character(10) big_ben(3)
      integer date_time(8)
      real elapsed, timef
c
c-----------------------------------------------------------------------
c     initialize the MPI protocol: Always call even when not using mpi
c-----------------------------------------------------------------------
      mynode = 0
      m_top  = 0


c-----------------------------------------------------------------------
c     initialize ocean model with the first part of the initialization
c     that does not rely on parameter/restart info
c-----------------------------------------------------------------------

      R_START_
#include "start.h"
      call initialize_mpi

#ifdef use_cancpl
#ifdef _debug_cpl_driver_
      write(strng,'(6(a,i6))')
     &  '  coupler=',coupler,'  atmos=',atmos,'  ocean=',ocean
      caller_line = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
      write(strng,'(6(a,i6))')
     &  '  cpl_master=',cpl_master,'  atm_master=',atm_master,
     &  '  ocn_master=',ocn_master
      caller_line = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
#endif
#endif

c     write(6,*) 'cpl-driver', 1

C     * ============================================================
C     * INPUT FILES
C     * ============================================================
C
C     * Open unit  1 for file OLDCS file
C     *      unit  2 for file NEWCS created by writecs
C     *      unit  4 for file RES
C     *      unit  7 for flux correction input or output (fluxadj or adapt)
C     *      unit  8 for moisture flux targetting to ocean
C     *      unit  9 for OUTCM file (to create model_cm)

      OPEN(NF1,FILE='OLDCS',FORM='UNFORMATTED')
      OPEN(NF4,FILE='RESID',FORM='UNFORMATTED')
      OPEN(NF7,FILE='FLUX',FORM='UNFORMATTED')
      OPEN(NF15,FILE='FLUX2',FORM='UNFORMATTED')
      OPEN(NF3,FILE='CLIM',FORM='UNFORMATTED')
      OPEN(NF8,FILE='TARGET',FORM='UNFORMATTED')
      OPEN(NF9,FILE='OUTCM',FORM='UNFORMATTED')
#if defined biotic && defined bio_Fe_mask
      OPEN(NF10,FILE='IRONMASK',FORM='UNFORMATTED')
# endif
      OPEN(NF17,FILE='CLIM_BCH',FORM='UNFORMATTED')

# if defined biotic || defined coupler_ctem
      OPEN(NF30,FILE='EM_CO2',FORM='UNFORMATTED')
C     OPEN(NF31,FILE='EM_CH4',FORM='UNFORMATTED')
C     OPEN(NF32,FILE='EM_N2O',FORM='UNFORMATTED')
C     OPEN(NF33,FILE='EM_CFC11',FORM='UNFORMATTED')
C     OPEN(NF34,FILE='EM_CFC12',FORM='UNFORMATTED')
# endif
# ifdef coupler_ghg
      call ghg_split("GHG_SCENARIO",NF35,NF36,NF37,NF38,NF39)
# endif
# ifdef coupler_aerosols
      OPEN(NF40,FILE='AEROSOLS',FORM='UNFORMATTED')
# endif
      OPEN(NF5,FILE='coupler.dat')
      OPEN(NF6,FILE='unit6_coupler')
 
C     * ============================================================
C     * READ PARAMETERS FROM INPUT FILE COUPLER.DAT
C     * ============================================================

# if defined biotic || defined coupler_ctem || defined coupler_ghg || defined coupler_aerosols
      READ (NF5,'(F13.0,2I7,9I5,7(I8,I5))')
     +   DELT, ATMSTEPS, OCNSTEPS, NCOUNT,
     +   OCNMOD, ICEMOD, RIVMOD, IFLUX, COUPLERMOD,
     +   INITPOOL, LNDCVRMOD, LNDCVR_OFFSET,
     +   EM_CO2_MOD,EM_CO2_OFFSET
C    +  ,EM_CH4_MOD,EM_CH4_OFFSET
C    +  ,EM_N2O_MOD,EM_N2O_OFFSET
C    +  ,EM_CFC11_MOD,EM_CFC11_OFFSET
C    +  ,EM_CFC12_MOD,EM_CFC12_OFFSET
#  ifdef agcm13
     +  ,GHG_CO2_MOD,GHG_CO2_OFFSET
     +  ,GHG_CH4_MOD,GHG_CH4_OFFSET
     +  ,GHG_N2O_MOD,GHG_N2O_OFFSET
     +  ,GHG_CFC11_MOD,GHG_CFC11_OFFSET
     +  ,GHG_CFC12_MOD,GHG_CFC12_OFFSET
#   ifdef coupler_aerosols
     +  ,NAOD_MOD,NAOD_OFFSET
#   endif
#  endif
# else
      READ (NF5,'(F13.0,2I7,6I5)') DELT, ATMSTEPS, OCNSTEPS, NCOUNT,
     +   OCNMOD, ICEMOD, RIVMOD, IFLUX, COUPLERMOD
# endif

      READ (NF5,*) NLAKES
      READ (NF5,*) (LAKESI(I), I=1, NLAKES)
      READ (NF5,*) (LAKESJ(I), I=1, NLAKES)

c     write(6,*) 'cpl-driver', 3
c     call flush(NF6)
C     * CHECK THE INPUT PARAMETERS

      IF (DELT    .LT. 0.)                       CALL XIT('COUPLER',-1)
      IF (ATMSTEPS.LT. 1)                        CALL XIT('COUPLER',-2)
      IF (OCNSTEPS.LT. 1)                        CALL XIT('COUPLER',-3)
      IF (NCOUNT  .LT. 1)                        CALL XIT('COUPLER',-4)
      IF (OCNMOD  .LT.-1  .OR. OCNMOD .GT. 2)    CALL XIT('COUPLER',-5)
      IF (ICEMOD  .LT. 0  .OR. ICEMOD .GT. 1)    CALL XIT('COUPLER',-6)
      IF (RIVMOD  .LT. 0  .OR. RIVMOD .GT. 2)    CALL XIT('COUPLER',-7)
      IF (IFLUX   .LT. 0  .OR. IFLUX  .GT. 2)    CALL XIT('COUPLER',-8)
      IF (COUPLERMOD.LT.0 .OR. COUPLERMOD.GT.1)  CALL XIT('COUPLER',-9)
      IF (NLAKES.GT.100)                         CALL XIT('COUPLER',-10)
# ifdef coupler_ctem
      CTEMMOD=1
      LNDCVRYR1=0 ! INITIALIZE
# else
      CTEMMOD=0
# endif

      !--- Determine the invoking users home dir
      usr_home=' '
      call getenv('HOME', usr_home)

#ifdef log_ice_check
      log_ice_check = .true.
#endif

#if defined coupler_specified_bc
      !--- Neither the slab nor the 3d ocean should run when reading
      !--- specified boundary conditions from a file
      OCNMOD = 0
      !--- Similarly, there should be no ice dynamics calulation when
      !--- reading specified boundary conditions from a file
      ICEMOD = 0
#  if coupler_specified_bc > 0
      !--- The value of specified_bc determines the type of boundary conditions
      !----   1 - climatological boundary conditions (12 monthtly averages)
      !----   2 - climatological boundary conditions (365 daily averages)
      !----   3 - multi-year boundary conditions (monthly averages)
      specified_bc = coupler_specified_bc
#  else
      !--- The cpp macro coupler_specified_bc is not a positive integer
      call xit("COUPLER",-32)
#  endif
#  ifdef coupler_specified_bc_file
      !--- If the cpp macro coupler_specified_bc_file has a value then
      !--- assume it is the name of a file containing climatolgies
      !--- for GT, SIC and SICN. Otherwise use the "AN" file.
      !--- This continuation line is used to maximize the possible length
      !--- of the file name. The maximum length is 64 characters (+2 quotes) and
      !--- is limited by the 72 char line length imposed by the compiler.
      specified_bc_file =
     &QUOTEMACVAL(coupler_specified_bc_file)
      !--- Bail if the cpp macro coupler_specified_bc_file does not have a value
      if (len_trim(specified_bc_file).le.0) call xit("COUPLER",-33)
#  else
      !--- Read climatologies for GT, SIC and SICN from the "AN" file
      specified_bc_file = "AN"
#  endif
      if (trim(adjustl(specified_bc_file)) .eq. "AN") then
        !--- The "AN" file only contains monthly averaged climatologies
        if (specified_bc .ne. 1) call xit ("COUPLER",-34)
      endif
#else
      specified_bc_file = ' '
      specified_bc = 0
#endif

c.....Set parameters associated with ctem_write_fld
#ifdef ctem_write_spec_file
# ifdef ctem_read_spec_file
      !--- Both ctem_write_spec_file and ctem_read_spec_file are defined
      call xit("CTRW:CFG",-1)
# endif
      !--- Define the name of an output file for CTEM fields
      !--- Defining ctem_write_spec_file implies writing CTEM fields to a file
      !--- This continuation line is used to maximize the possible length
      !--- of the file name. The maximum length is 64 characters (+2 quotes) and
      !--- is limited by the 72 char line length imposed by the compiler.
      ctem_write_file =
     &QUOTEMACVAL(ctem_write_spec_file)
      !--- Bail if the cpp macro ctem_write_spec_file does not have a value
      if (len_trim(ctem_write_file).le.0) call xit("CPL:WCTEM",-1)

      !--- The name of a local file to contain CTEM data for the current month
      ctem_local_file = 'CTEM_DAILY_CURRENT'

# if defined ctem_write_spec_type
#  if ctem_write_spec_type > 0
      !--- The value of specified_bc determines the type of data to be read
      !----   Currently not implimented
      ctem_write_type = ctem_write_spec_type
#  else
      !--- The cpp macro ctem_write_spec_type is not a positive integer
      call xit("CPL:WCTEM",-2)
#  endif
# else
      !--- Set a default, if ctem_write_spec_type is not defined
      ctem_write_type = 1
# endif

#else
      !--- Do not write CTEM data to a file
      ctem_write_file = ' '
      ctem_write_type = 0
#endif

c.....Set parameters associated with ctem_read_fld
#ifdef ctem_read_spec_file
# ifdef ctem_write_spec_file
      !--- Both ctem_write_spec_file and ctem_read_spec_file are defined
      call xit("CTRW:CFG",-1)
# endif
      !--- If the cpp macro ctem_read_spec_file has a value then assume
      !--- it is the name of a file containing the fields to be read.
      !--- This continuation line is used to maximize the possible length
      !--- of the file name. The maximum length is 64 characters (+2 quotes) and
      !--- is limited by the 72 char line length imposed by the compiler.
      ctem_read_file =
     &QUOTEMACVAL(ctem_read_spec_file)
      !--- Bail if the cpp macro ctem_read_spec_file does not have a value
      if (len_trim(ctem_read_file).le.0) call xit("CPL:RCTEM",-1)

# if defined ctem_read_spec_type
#  if ctem_read_spec_type > 0
      !--- The value of specified_bc determines the type of data to be read
      !----   1 - daily climatological fields (365 daily averages)
      !----   2 - multi-year daily fields
      ctem_read_type = ctem_read_spec_type
#  else
      !--- The cpp macro ctem_read_spec_type is not a positive integer
      call xit("CPL:RCTEM",-2)
#  endif
# else
      !--- The default, if ctem_read_spec_type is not defined is to
      !--- read a climatology from the CTEM input file
      ctem_read_type = 1
# endif

#else
      !--- Do not read CTEM data from a file prior to passing it to the atm
      ctem_read_file = ' '
      ctem_read_type = 0
#endif

#ifdef _debug_cpl_driver_
      write(strng,'(6(a,i6))')
     &  '  OCNMOD=',OCNMOD,'  ICEMOD=',ICEMOD,'  CTEMMOD=',CTEMMOD
     &  ,'  COUPLERMOD=',COUPLERMOD,'  RIVMOD=',RIVMOD,'  IFLUX=',IFLUX
      caller_line = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
      write(strng,'(5(a,i6))')
     &  ' INITPOOL=',INITPOOL,' LNDCVRMOD=',LNDCVRMOD,' LNDCVR_OFFSET=',
     &  LNDCVR_OFFSET,' LNDCVRYR1=',LNDCVRYR1
      caller_line = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
#endif

C
C Continue OGCM initialization
C
C
      if (ocnmod.eq.2) then    !3d ogcm

c     write(6,*) 'cpl-driver', 5

      call oinit1
 
c     write(6,*) 'cpl-driver', 6
c     call flush(NF6)

#ifdef USE_TIMERS
      tmrNames(iOCEAN)      = "OCEAN            "
      tmrNames(iALLGATHER)  = "ZTD AllGather    "
      tmrNames(iORD2)       = "ORD2 routine     "
      tmrNames(iBCAST)      = "ORD2 BCAST       "
      tmrNames(iBNDXCHG)    = "Boundary Exchange"
      tmrNames(iJOIN)       = "Join             "
      tmrNames(iOWRT)       = "OWRT             "
      tmrNames(iCG)         = "congr5           "
      tmrNames(iPSTEP)      = "p_step           "
      tmrNames(iTIME_AVE)   = "time average     "
      tmrNames(iVORT)       = "vort             "
      tmrNames(iTIMAV_NOMLT)= "timeavg no_mult  "
# ifdef biotic
      tmrNames(iSFLX_BIO)   = "sflx3_bio CO2flux"
      tmrNames(iHOLEFILL)   = "holefill_glob    "
# endif
# ifdef USE_TIMERS_jrow
      tmrNames(iCLINIC)     = "clinic           "
      tmrNames(iTRACER)     = "tracer           "
      tmrNames(iTRACERP)    = "tracerp          "
      tmrNames(iTIMAV_SLAB) = "timeavg_slab     "
# endif

      do i = 1,nTimers
        tmrA(i) = TimerDatumCtor(tmrNames(i))
      enddo
#endif

      TMR_START(tmrA(iOCEAN))

c     write(6,*) 'cpl-driver',7
c     call flush(NF6)

      call date_and_time (big_ben(1), big_ben(2), big_ben(3), date_time)
      if (mynode == 0) call convert2wall(date_time, w1)
      call cpu_time(t1)

#ifdef _debug_cpl_driver_
      write(strng,'(a,8i10)')' date_and_time: ',date_time
      caller_line      = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
#endif
      
c     iprnt   -  Turns on/off (1/0) additional printout diagnostics
c     iaver   -  Turns on/off (1/0) averaging code
c                (The ability to turn averaging off is a future option WL)

      iprnt = 0
      iaver = 1
      
c-----------------------------------------------------------------------
c     input data description, parameters and other restart variables
c-----------------------------------------------------------------------

c     write(6,*) 'cpl-driver', 8
c     call flush(NF6)

      call parami
      TMR_START(tmrA(iORD2))
 
c     write(6,*) 'cpl-driver', 9
c     call flush(NF6)

      call ord2
      TMR_END(tmrA(iORD2))
      call timestamp('Reading model parameters and restart')

c     write(6,*) 'cpl-driver', 10
c     call flush(NF6)
     
c-----------------------------------------------------------------------
c     initialize ocean model with the second part of the initialization
c     that requires parameter/restart info
c-----------------------------------------------------------------------

c     write(6,*) 'cpl-driver', 11
c     call flush(NF6)

      call oinit2(iprnt)
 
c     write(6,*) 'cpl-driver', 12
c     call flush(NF6)
     
c-----------------------------------------------------------------------
c     initialize the time averaging fields
c-----------------------------------------------------------------------

      call time_average_initialize

      if (stdout > 0) write(stdout,1042) ntasks
 1042 format("Ocean: reserving", i3, " processors.")

      endif  !3d ocean

c     write(6,*) 'cpl-driver',13
c     call flush(NF6)

C     * INITIALIZE MPI MESSAGE
C
      CALL SETLAB(ibuf_CTRL,0,1,900,1,8,1,0,1)
      CTRL(1:8) = 0


C     * =====================
C     * SET VARIABLES TO ZERO
C     * =====================


      DO J = 1, LAT
        DO I = 1, LON
          BETA_LAKES(I,J) = 0.
          OGT_AGCM(I,J) = 0.
          SIC12(I,J) = 0.

#if defined biotic || defined coupler_ctem
          EM_CO2(I,J) = 0.
C         EM_CH4(I,J) = 0.
C         EM_N2O(I,J) = 0.
C         EM_CFC11(I,J) = 0.
C         EM_CFC12(I,J) = 0.
#endif
        END DO
      END DO

#ifdef coupler_ghg
      GHG_CO2 = 0.
      GHG_CH4 = 0.
      GHG_N2O = 0.
      GHG_CFC11 = 0.
      GHG_CFC12 = 0.  
#endif

#ifdef coupler_aerosols
      NAOD = 0.
#endif

C     * ============================================
C     * CREATE BETA FIELD FOR LAKES POINTS
C     * ============================================

      DO I=1,NLAKES
        BETA_LAKES(LAKESI(I),LAKESJ(I)) = 1.
      END DO


C     * ============================================
C     * GET DATA DESCRIPTION FROM CS FILE
C     * ============================================

c     write(6,*) 'cpl-driver', 14
c     call flush(NF6)

      CALL READOGI(NF1,OLON,OLAT,MAXX,LEVMAX,IBUF,MAXX,DSOURCE,GTYPE,
     1           CPLRADIUS,LATO,LATH,LONO,LONH,DEPO,DEPOH,CPL_ZBOT,BASN,
     2           IBASIN,NLON,NLAT,NLEV)


      IF (NLON.NE.OLON) CALL XIT                         ('COUPLER',-11)
      IF (NLAT.NE.OLAT) CALL XIT                         ('COUPLER',-12)
      IF (NLEV.GT.LEVMAX) CALL XIT                       ('COUPLER',-13)
 
C     *  DEPTH OF THE UPPER OCEAN LAYER
      
      DEPTH=DEPOH(1)

c     write(6,*) 'cpl-driver', 15
c     call flush (NF6)

C     * CALCULATE GRID CELL AREAS

      CALL GRIDINF(CPLRADIUS,NLON,NLAT,LATO,LATH,LONH,DELO,DX,DY)


C     * CALCULATE SURFACE BETA ON OCEAN GRID

      CALL BETAINF(NLON,NLAT,DEPTH,0.,CPL_ZBOT,BETAO)

C     * CALCULATE SURFACE BETA ON ATMOSPHERE GRID

      CALL O2AGRID(BETAO,LONO,LATO,DELO,BETAO,BETAA)


cc    write(6,*) 'cpl-driver', 16
c     call flush(NF6)

C     * ============================================
C     * GET TIMESTAMP FROM CS FILE
C     * ============================================

      CALL GETFLD2(NF1,CYEAR,-1,-1,NC4TO8(" CYR"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                              CALL XIT('COUPLER',-14)

C     * GET NUMBER OF COUPLING STEPS
      CSTEP=IBUF(2)

      CALL GETFLD2(NF1,CDAY,-1,-1,NC4TO8(" CDY"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                              CALL XIT('COUPLER',-15)

      CALL GETFLD2(NF1,CSEC,-1,-1,NC4TO8(" CSC"),-1,IBUF,MAXX,OK)
      IF (.NOT. OK)                              CALL XIT('COUPLER',-16)

c     write(6,*) 'cpl-driver', 17
c     call flush(NF6)

#ifdef _debug_cpl_driver_
      write(strng,'(a,3g12.4)')
     &  ' Read from CS file: CYEAR,CDAY,CSEC ',CYEAR,CDAY,CSEC
      caller_line      = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
#endif

C     * ============================================
C     * READ VARIABLES FROM CS FILE
C     * ============================================


      CALL READCS(NF1
     +                    ,RES_AGCM, GC ,SIC, SICN, SNO
     +                    ,OGT, OGT_O, SLT
     +                    ,UOC, VOC, OUFS_O, OVFS_O
     +                    ,OBEA_O, OBWA_O
     +                    ,YGWO, YGWS, YSWO, YSWS, YSWI, YDEP
     +                    ,OBEI
     +                    ,XCO2_O, XKW_O, QSOL_O
     +                    ,P_O, SICN_O
     +                    ,FCOK
     +                    )

C    * IN SLABOCEAN MODE MAKE SURE 3D OCEAN-SPECIFIC VARIABLES ARE SET TO ZERO

        IF (OCNMOD.EQ.1) THEN
          DO J = 1, LAT
            DO I = 1, LON
              UOC(I,J)  = 0.0
              VOC(I,J)  = 0.0
              OBEI(I,J) = 0.0
            END DO
          END DO

          DO J = 1, OLAT
            DO I = 1, OLON
              SLT(I,J)    = 0.0
              UOC_O(I,J)  = 0.0
              VOC_O(I,J)  = 0.0
              OBEI_O(I,J) = 0.0
            END DO
          END DO
        END IF

c     write(6,*) 'cpl-driver', 18
c     call flush(NF6)

# ifdef river_spread
C     * ===========================================================
C     * BUILD HORIZONTAL RIVER SPREADING MAP
C     * ===========================================================

C     * initialization of variables
        NSPREAD = 0

        DO J = 1,2
          DO I = 1, LON*LAT
              RIVER_SPREAD_ARRAY(I,J)    = 0
          END DO
        END DO

        DO I = 1, LON*LAT
              SPREAD_FRACT(I)    = 0.0
        END DO


C     * create the spreading map
     
        CALL BUILD_RIVER_SPREAD_ARRAY(BETAA,NSPREAD,RIVER_SPREAD_ARRAY,
     +                                SPREAD_FRACT) 
# endif

C     * ===========================================================
C     * READ DAILY INPUT FIELDS (D_CLIM_BCH_O)
C     * ===========================================================
       CALL GETFORCING(NF17,365,OLON,OLAT,nc4to8("BCH "),D_CLIM_BCH_O
     &                    ,D_CLIM_TIME)

c     write(NF6,*) 'cpl-driver', 19
      call flush(NF6)

C     * ===========================================================
C     * READ MONTHLY INPUT FIELDS (SST/SSS/RES/SIC/FLUX CORRECTIONS)
C     * ===========================================================

      CALL GETFORCING(NF4,12,LON,LAT,nc4to8(" RES"),M_CLIM_RES
     &                   , M_CLIM_TIME)
      
      
C     * Read Climatology  (only during adaptation runs)
C       
      IF (IFLUX .EQ. 0) THEN

       CALL GETFORCING(NF3,12,OLON,OLAT,nc4to8("AMGT"),M_CLIM_TEMP_O
     &                    ,M_CLIM_TIME)
       CALL GETFORCING(NF3,12,OLON,OLAT,nc4to8("SALT"),M_CLIM_SALT_O
     &                    ,M_CLIM_TIME)
       CALL GETFORCING(NF3,12,LON,LAT,nc4to8(" SIC"),M_CLIM_ICE
     &                    ,M_CLIM_TIME)


C     * check for grid points ice-covered year-round
       DO J = 1, LAT
        DO I = 1, LON
         ICE_TEST=.true.
         DO K = 1, 12
           IF (M_CLIM_ICE(I,J,K).LT.SICMIN) ICE_TEST=.false.
         END DO
         IF (ICE_TEST)  SIC12(I,J)  = 1.0
        END DO
       END DO

 
      ELSE
        M_CLIM_ICE(:,:,:)=0.0
        M_CLIM_TEMP_O(:,:,:)=0.0
        M_CLIM_SALT_O(:,:,:)=0.0
      END IF

C     * Flux corrections to be interpolated daily
       CALL GETFORCING(NF7,12,OLON,OLAT,nc4to8("HCOR"),M_HCORR
     &                    ,M_CLIM_TIME)
       REWIND(NF7)
       CALL GETFORCING(NF7,12,OLON,OLAT,nc4to8("MCOR"),M_MCORR
     &                    ,M_CLIM_TIME)

c     * Flux corrections not interpolated daily. Same values will be used between mid-months

       CALL GETFORCING(NF15,12,OLON,OLAT,nc4to8("HCOR"),M_HCORR2
     &                    ,M_CLIM_TIME)
       REWIND(NF15)
       CALL GETFORCING(NF15,12,OLON,OLAT,nc4to8("MCOR"),M_MCORR2
     &                    ,M_CLIM_TIME)


#if defined biotic && defined bio_Fe_mask
      DO K = 1,lev_eu 
        CALL GETFLD2(NF10,BLFE_O(:,:,K),nc4to8("GRID"),-1,
     &              nc4to8("BLFE"),-1,ibuf,maxx,ok)
        IF(.NOT.OK)                    CALL           XIT('COUPLER',17)
      END DO
# endif


C     * ===========================================================

C     * Calculate extended timestamp
      CALL CTM2ETM(CYEAR,CDAY,CSEC,YEAR,MONTH,DAY,HOUR,MINUTE,SECOND)

C     * Calculate current time in total number of seconds
      CALL CTM2SEC(CYEAR,CDAY,CSEC,TSECOND)

C     * Will do coupling with atmosphere and ocean on first loop via mpi sends
      IF (COUPLERMOD.NE.1) THEN
        COUPLING_ATMOS=.TRUE.
      ELSE
        COUPLING_ATMOS=.FALSE.
      ENDIF
       
      COUPLING_OCEAN=.TRUE.

      MONTH_END=.FALSE.

#ifdef _debug_cpl_driver_
      write(strng,'(a,4g12.4)')
     &"call CTEM_INIT(MONTH,CYEAR,CDAY,CSEC,GC) ",MONTH,CYEAR,CDAY,CSEC
      caller_line      = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
#endif

#ifdef coupler_ctem
      CALL CTEM_INIT(MONTH,CYEAR,CDAY,CSEC,GC)
#endif

# if defined biotic || defined coupler_ctem
      CALL SCENARIOS_INIT(NF30,EM_CO2_MONTH,EM_CO2_MONTH_TIME,
     +                    EM_CO2_MOD,EM_CO2_OFFSET,YEAR,LON,LAT)

C     CALL SCENARIOS_INIT(NF31,EM_CH4_MONTH,EM_CH4_MONTH_TIME,
C    +                    EM_CH4_MOD,EM_CH4_OFFSET,YEAR,LON,LAT)

C     CALL SCENARIOS_INIT(NF32,EM_N2O_MONTH,EM_N2O_MONTH_TIME,
C    +                    EM_N2O_MOD,EM_N2O_OFFSET,YEAR,LON,LAT)

C     CALL SCENARIOS_INIT(NF33,EM_CFC11_MONTH,EM_CFC11_MONTH_TIME,
C    +                    EM_CFC11_MOD,EM_CFC11_OFFSET,YEAR,LON,LAT)

C     CALL SCENARIOS_INIT(NF34,EM_CFC12_MONTH,EM_CFC12_MONTH_TIME,
C    +                    EM_CFC12_MOD,EM_CFC12_OFFSET,YEAR,LON,LAT)

# endif
# ifdef coupler_ghg
      CALL SCENARIOS_INIT(NF35,GHG_CO2_MONTH,GHG_CO2_MONTH_TIME,
     +                    GHG_CO2_MOD,GHG_CO2_OFFSET,YEAR,1,1)

      CALL SCENARIOS_INIT(NF36,GHG_CH4_MONTH,GHG_CH4_MONTH_TIME,
     +                    GHG_CH4_MOD,GHG_CH4_OFFSET,YEAR,1,1)

      CALL SCENARIOS_INIT(NF37,GHG_N2O_MONTH,GHG_N2O_MONTH_TIME,
     +                    GHG_N2O_MOD,GHG_N2O_OFFSET,YEAR,1,1)

      CALL SCENARIOS_INIT(NF38,GHG_CFC11_MONTH,GHG_CFC11_MONTH_TIME,
     +                    GHG_CFC11_MOD,GHG_CFC11_OFFSET,YEAR,1,1)

      CALL SCENARIOS_INIT(NF39,GHG_CFC12_MONTH,GHG_CFC12_MONTH_TIME,
     +                    GHG_CFC12_MOD,GHG_CFC12_OFFSET,YEAR,1,1)

C If greenhouses gases scenarios are turned off, revert to present-day
C conditions to have sane default values
C
      IF (GHG_CO2_MOD.EQ.0) GHG_CO2_MONTH(0:13) = 348.E-6 
      IF (GHG_CH4_MOD.EQ.0) GHG_CH4_MONTH(0:13) = 1.650E-6
      IF (GHG_N2O_MOD.EQ.0) GHG_N2O_MONTH(0:13) = 0.306E-6
      IF (GHG_CFC11_MOD.EQ.0) GHG_CFC11_MONTH(0:13) = 0.18E-9
      IF (GHG_CFC12_MOD.EQ.0) GHG_CFC12_MONTH(0:13) = 0.28E-9
# endif
# ifdef coupler_aerosols
      CALL SCENARIOS_INIT(NF40,NAOD_MONTH,NAOD_MONTH_TIME,
     +                    NAOD_MOD,NAOD_OFFSET,YEAR,LON,LAT)
# endif

      year_atm = CYEAR
      day_atm  = CDAY
      sec_atm  = 0

      if (specified_bc .gt. 0) then
        !--- Overwrite the value of (GT,SIC,SICN) that was read from the restart
        !--- file with values from the specified boundary conditions file
        call read_spec_bc(ogt,sic,sicn,res_agcm,sno,gc,lon,lat,
     &    year_atm,day_atm,specified_bc,specified_bc_file,0)
      endif

C     * ============================================
C     * MAIN PROGRAM LOOP
C     * ============================================

      DO ICOUNT = 1, 999999999

        if (stdout > 0) then
          WRITE (NF6, *) '* ==== START OF LOOP ', ICOUNT, ' ====*'
          WRITE (NF6, *)  "COUPLER-TIME", CYEAR,CDAY,CSEC
          call flush(nf6)
        endif

C     * Define time stamp for output files
        TIMELABEL = YEAR*10000 + MONTH*100 + DAY

#ifdef _debug_cpl_driver_
      write(strng,'(a,i6,a)')'*==== START OF LOOP ', ICOUNT, ' ====*'
      caller_line      = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
      write(strng,'(a,3g12.4)')" COUPLER-TIME  Y,D,S: ", CYEAR,CDAY,CSEC
      caller_line      = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
#endif


# if defined biotic || defined coupler_ctem
c 
c  Interpolation of Anthopogenic Emissions to current day

        CALL SCENARIOS_INTERPOLATION (EM_CO2,
     +           EM_CO2_MONTH, EM_CO2_MONTH_TIME,EM_CO2_MOD,
     +           CYEAR,CDAY,CSEC,LON,LAT)


C        CALL SCENARIOS_INTERPOLATION (EM_CH4,
C    +           EM_CH4_MONTH, EM_CH4_MONTH_TIME,EM_CH4_MOD,
C    +           CYEAR,CDAY,CSEC,LON,LAT)


C        CALL SCENARIOS_INTERPOLATION (EM_N2O,
C    +           EM_N2O_MONTH, EM_N2O_MONTH_TIME,EM_N2O_MOD,
C    +           CYEAR,CDAY,CSEC,LON,LAT)


C        CALL SCENARIOS_INTERPOLATION (EM_CFC11,
C    +           EM_CFC11_MONTH, EM_CFC11_MONTH_TIME,EM_CFC11_MOD,
C    +           CYEAR,CDAY,CSEC,LON,LAT)


C        CALL SCENARIOS_INTERPOLATION (EM_CFC12,
C    +           EM_CFC12_MONTH, EM_CFC12_MONTH_TIME,EM_CFC12_MOD,
C    +           CYEAR,CDAY,CSEC,LON,LAT)

# endif
# ifdef coupler_ghg
        CALL SCENARIOS_INTERPOLATION (GHG_CO2,
     +           GHG_CO2_MONTH, GHG_CO2_MONTH_TIME,GHG_CO2_MOD,
     +           CYEAR,CDAY,CSEC,1,1)

        CALL SCENARIOS_INTERPOLATION (GHG_CH4,
     +           GHG_CH4_MONTH, GHG_CH4_MONTH_TIME,GHG_CH4_MOD,
     +           CYEAR,CDAY,CSEC,1,1)

        CALL SCENARIOS_INTERPOLATION (GHG_N2O,
     +           GHG_N2O_MONTH, GHG_N2O_MONTH_TIME,GHG_N2O_MOD,
     +           CYEAR,CDAY,CSEC,1,1)

        CALL SCENARIOS_INTERPOLATION (GHG_CFC11,
     +           GHG_CFC11_MONTH, GHG_CFC11_MONTH_TIME,GHG_CFC11_MOD,
     +           CYEAR,CDAY,CSEC,1,1)

        CALL SCENARIOS_INTERPOLATION (GHG_CFC12,
     +           GHG_CFC12_MONTH, GHG_CFC12_MONTH_TIME,GHG_CFC12_MOD,
     +           CYEAR,CDAY,CSEC,1,1)
# endif
# ifdef coupler_aerosols
        CALL SCENARIOS_INTERPOLATION (NAOD,
     +           NAOD_MONTH, NAOD_MONTH_TIME,NAOD_MOD,
     +           CYEAR,CDAY,CSEC,LON,LAT)
# endif

C     * ===================
C     * SEND TO MPI MODULES
C     * ===================


C     * -----------------------------
C     * COMMUNICATION WITH ATMOSPHERE
C     * -----------------------------
       
      IF ((COUPLING_ATMOS).AND.(mynode == 0)) THEN

        !--- Set default values for *_atm time variables used when
        !--- reading multi-year boundary conditions from a file
        year_atm = CYEAR
        day_atm  = CDAY
        sec_atm  = 0

        if (specified_bc .gt. 0) then
          !--- Read specified boundary contitions (GT,SIC,SICN) from a file
          call read_spec_bc(ogt,sic,sicn,res_agcm,sno,gc,lon,lat,
     &      year_atm,day_atm,specified_bc,specified_bc_file,0)
        endif

        CTRL(1) = 1   ! "GO"
        ctrl(2) = nint(CYEAR)
        ctrl(3) = nint(CDAY)
        ctrl(4) = nint(CSEC)
        CALL Send_fld (CTRL,  ibuf_CTRL,   atmos, d_msg)

#       ifdef _debug_cpl_driver_
        write(strng,'(a)')
     &    " Sending OGT,GC,SIC,SICN,SNO,RES_AGCM to atmosphere."
        caller_line      = __LINE__
        call dbg_out(strng, caller_file_name, caller_line)
#       endif

#ifdef coupler_specified_bc

        !--- Test for consistency between GC and SICN, GC and GT

        if (log_ice_check) then
          !--- Attach a file for output from this test
          if (len_trim(usr_home).gt.0) then
            !--- If we can get the value of the environment variable HOME
            !--- then create the debug output file relative to the
            !--- invoking users home dir
            strng=trim(adjustl(usr_home))//'/tmp/dbg_check_ICE'
          else
            !--- Otherwise the debug output file goes into the cwd
            strng='dbg_check_ICE'
          endif
          open(nfchk,file=trim(strng),form='formatted',
     &         position='APPEND')
        endif

        chkerr=0
        do j=1,lat
          do i=1,lon
            !--- Ignore land points
            if (gc(i,j).lt.-0.5) cycle
            if (sicn(i,j).le.sicn_crt .and. gc(i,j).gt.0.5) then
              !--- This is open water according to SICN
              !--- but GC says it is an ice covered point
              write(6,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &          ' CLP would send to ATM inconsistent SICN=',
     &          sicn(i,j),' and GC=',gc(i,j),
     &          ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              if (log_ice_check) then
                write(nfchk,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &            ' CLP would send to ATM inconsistent SICN=',
     &            sicn(i,j),' and GC=',gc(i,j),
     &            ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              endif
              chkerr=chkerr+1
            endif
            if (sicn(i,j).gt.sicn_crt .and. gc(i,j).lt.0.5) then
              !--- This is an ice covered point according to SICN
              !--- but GC says it is open water
              write(6,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &          ' CLP would send to ATM inconsistent SICN=',
     &          sicn(i,j),' and GC=',gc(i,j),
     &          ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              if (log_ice_check) then
                write(nfchk,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &            ' CLP would send to ATM inconsistent SICN=',
     &            sicn(i,j),' and GC=',gc(i,j),
     &            ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              endif
              chkerr=chkerr+1
            endif
            if (gc(i,j).lt.0.5 .and. ogt(i,j).lt.gtfsw) then
              !--- This is open water according to GC but GT is
              !--- less than the freezing point of sea water
              write(6,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &          ' CLP would send to ATM inconsistent GT=',
     &          ogt(i,j),' and GC=',gc(i,j),
     &          ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              if (log_ice_check) then
                write(nfchk,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &            ' CLP would send to ATM inconsistent GT=',
     &            ogt(i,j),' and GC=',gc(i,j),
     &            ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              endif
              chkerr=chkerr+1
            endif
          enddo
        enddo
        if (chkerr.gt.0) then
          write(6,'(a,i6,a)')'Found ',chkerr,' inconsistencies'
          if (.not. log_ice_check) then
            call xit("CPL:CHECK",-1)
          endif
        endif
        close(nfchk)
#endif

        CALL Send_fld (OGT,      ibuf_OGT,    atmos, a_ogt)
        CALL Send_fld (GC,       ibuf_GC,     atmos, a_gc)
        CALL Send_fld (SIC,      ibuf_SIC,    atmos, a_sic)
        CALL Send_fld (SICN,     ibuf_SICN,   atmos, a_sicn)
        CALL Send_fld (SNO,      ibuf_SNO,    atmos, a_sno)
        CALL Send_fld (RES_AGCM, ibuf_RES,    atmos, a_res)

#       ifdef _debug_cpl_driver_
        write(strng,'(a,i8,a,i8)')
     &    " size(RES_AGCM)=",size(RES_AGCM)
     &    ," count(RES_AGCM.le.0.0)=",count(RES_AGCM.le.0.0)
        caller_line      = __LINE__
        call dbg_out(strng, caller_file_name, caller_line)
        write(strng,'(a,i8,a,i8)')
     &    " size(SNO)=",size(SNO)
     &    ," count(SNO.le.0.0)=",count(SNO.le.0.0)
        caller_line      = __LINE__
        call dbg_out(strng, caller_file_name, caller_line)
#       endif

cLATER #if defined coupler_specified_bc
cLATER         !--- Recieve current year/day/sec from the ATM
cLATER         OCDATA(1:8) = 0
cLATER         CALL Recv_fld (ocdata, ibuf_OCDATA, atmos, d_data)
cLATER         year_atm = OCDATA(1)
cLATER         day_atm  = OCDATA(2)
cLATER         sec_atm  = OCDATA(3)
cLATER #endif

# ifdef coupler_ghg
C send daily greenhouse gases to the agcm
C
        GHG(1) = GHG_CO2
        GHG(2) = GHG_CH4
        GHG(3) = GHG_N2O
        GHG(4) = GHG_CFC11
        GHG(5) = GHG_CFC12

        CALL Send_fld (GHG, ibuf_CTRL,    atmos, d_msg)
        write(nf6,*)'GHG: ',GHG(1:5)
        call flush(nf6)
# endif
# ifdef coupler_aerosols
        CALL SETLAB(ibuf_NAOD, nc4to8("GRID"), TIMELABEL, nc4to8(" SO4")
     &                      ,0,LON,LAT,0,1)

        CALL Send_fld (NAOD,      ibuf_NAOD,    atmos, a_naod)        
# endif

# ifdef coupler_ctem
        CALL CTEM_INTERPOL_LAND_COVER (MONTH,CYEAR,CDAY,CSEC,GC)
#  ifdef ctem_write_spec_file
        !--- Write CTEM fields that are about to be sent
        !--- to the atm to a local file
        call date_and_time(values=time_values)
        call convert2wall(time_values, time_in)

        call ctem_write_fld(cyear,cday,fcok,ctem_write_type,
     &    ctem_local_file,ctem_write_year,ctem_write_month,0)

        call date_and_time(values=time_values)
        call convert2wall(time_values, time_out)
        time_in=time_out-time_in
        write(6,'(a,g10.3)')'time in ctem_write_fld (sec): ',time_in
#  endif
#  ifdef ctem_read_spec_file
        !--- Overwrite the CTEM fields that are about to be sent
        !--- to the atm with equivalent data from a file
        call date_and_time(values=time_values)
        call convert2wall(time_values, time_in)

        call ctem_read_fld(cyear,cday,fcok,ctem_read_type,
     &                     ctem_read_file,0)

        call date_and_time(values=time_values)
        call convert2wall(time_values, time_out)
        time_in=time_out-time_in
        write(6,'(a,g10.3)')'time in ctem_read_fld (sec): ',time_in
#  endif
        CALL CTEM_SEND_FLD(TIMELABEL)
# endif

#if defined biotic || defined coupler_ctem
        CALL Send_fld (FCOK, ibuf_FCOK,    atmos, a_xsfx)
#endif

#ifdef coupler_debug 
        IF (CSEC.EQ.0.) THEN
         CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" OGT")
     &                      ,0,LON,LAT,0,1)
         CALL PUTFLD2(NF9, OGT,    ibuf,     MAXX)

         CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("  GC")
     &                      ,0,LON,LAT,0,1)
         CALL PUTFLD2(NF9, GC,    ibuf,     MAXX)

         CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" SIC")
     &                      ,0,LON,LAT,0,1)
         CALL PUTFLD2(NF9, SIC,    ibuf,     MAXX)

         CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("SICN")
     &                      ,0,LON,LAT,0,1)
         CALL PUTFLD2(NF9, SICN,    ibuf,     MAXX)

         CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" SNO")
     &                      ,0,LON,LAT,0,1)
         CALL PUTFLD2(NF9, SNO,    ibuf,     MAXX)

         CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" RES")
     &                      ,0,LON,LAT,0,1)
         CALL PUTFLD2(NF9, RES_AGCM,    ibuf,     MAXX)
        ENDIF
#endif

      END IF  ! atmosphere coupling

c       write(6,*) 'communicate with ocean'
C     * ------------------------
C     * COMMUNICATION WITH OCEAN
C     * ------------------------

      IF (COUPLING_OCEAN) THEN 

cxxx        if (specified_bc .gt. 0) then
cxxx          !--- Read specified boundary contitions (GT,SIC,SICN) from a file
cxxx          call read_spec_bc(ogt,sic,sicn,res_agcm,sno,gc,lon,lat,
cxxx     &      year_atm,day_atm,specified_bc,specified_bc_file,0)
cxxx        endif

        IF (OCNMOD.EQ.1) THEN
c-----------------------------------------------------------------------
c         run the slabocean model
c-----------------------------------------------------------------------
          DO J=1,OLAT
           DO I=1,OLON
            IF (BETAO(I,J).GT.0.5) THEN
             OGT_O(I,J) = OGT_O(I,J) + OBEA_O(I,J)*CFREQ/CP
            ELSE
             OGT_O(I,J) = 273.16
            ENDIF
           END DO
          END DO

          IF (CSEC.EQ.0.) THEN
            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("TEMP")
     &                       ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9, OGT_O,    ibuf,     MAXX)
          ENDIF
        ENDIF  ! slabocean

        IF (OCNMOD.EQ.2) THEN
c-----------------------------------------------------------------------
c         run the 3D ocean model
c-----------------------------------------------------------------------

*pdir  reserve=ntasks

          nsteps = int((CFREQ/dtts)+0.5)

          if (mynode == 0) then 
            call date_and_time (big_ben(1), big_ben(2), big_ben(3),
     &                          date_time)
            call convert2wall(date_time, w1_ocn)

c           * get climatological BCH for current day
            TMP_TIME(1)=1.0  !since climatological datasets are defined at year=1
            TMP_TIME(2)=CDAY
            TMP_TIME(3)=CSEC

            CALL CTMINTR(D_CLIM_BCH_O,D_CLIM_TIME,367,CLIM_BCH_O,
     &                   TMP_TIME,1,OLON*OLAT,1)

c           * write quantities entering the ogcm to the CM file
            IF (CSEC.EQ.0.) THEN
              CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL,
     &                    nc4to8("OBEA"),0,OLON,OLAT,0,1)
              CALL PUTFLD2(NF9, OBEA_O,    ibuf,     MAXX)

              CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL,
     &                    nc4to8("OBWA"),0,OLON,OLAT,0,1)
              CALL PUTFLD2(NF9, OBWA_O,    ibuf,     MAXX)

              CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL,
     &                    nc4to8("OUFS") ,0,OLON,OLAT,0,1)
              CALL PUTFLD2(NF9, OUFS_O,    ibuf,     MAXX)

              CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL,
     &                    nc4to8("OVFS") ,0,OLON,OLAT,0,1)
              CALL PUTFLD2(NF9, OVFS_O,    ibuf,     MAXX)
            ENDIF
          endif

C initialize solicemsk to 0., set=1. where non-ice covered ocean (GC=0.)
C
          DO J = 1, OLAT
            DO I = 1, OLON
              SOLICEMSK(I,J) = 0.0
            END DO
          END DO
          MLON=(OLON-1)/(LON-1)
          MLAT=OLAT/LAT
          DO J = 1, LAT
            DO I = 1, LON
              IF (GC(I,J).GT.-0.5.AND.GC(I,J).LT.0.5) THEN
                DO JJ=1,MLAT
                  DO II=1,MLON
                    IO=(I-1)*MLON
                    JO=(J-1)*MLAT
                    SOLICEMSK(IO+II,JO+JJ)=1.
                  ENDDO
                END DO
              ENDIF
            END DO
          END DO
         
          if (nnode > 1) then
            call coupler_ocn_scatter(OBEA_O,OBWA_O,OUFS_O,OVFS_O
#if !defined biotic
     &                          ,QSOL_O,SICN_O
#endif
     &                          ,CLIM_BCH_O,SOLICEMSK
#ifdef biotic
     &                          ,XCO2_O,XKW_O,QSOL_O,P_O,SICN_O    
#endif
     &)
          endif

# ifdef biotic
          call getsrf(tlev1)
# endif

          call sflx3(tlev1,OBEA_O,OBWA_O,OUFS_O,OVFS_O
     &                    ,QSOL_O,SICN_O,CLIM_BCH_O
     &                    ,SOLICEMSK
     &                )

         
# ifdef biotic
          TMR_START(tmrA(iSFLX_BIO))
          call sflx3_bio(tlev1,0,XCO2_O,XKW_O,QSOL_O,P_O,SICN_O

#  ifdef bio_Fe_mask
     &                 ,LEVMAX,BLFE_O
#  endif
     &                 )
          TMR_END(tmrA(iSFLX_BIO))
# endif

c         write(6,*) 'coupler calls ocean_3d'
          call ocean_3d(iaver,nsteps)

c         write(6,*) 'coupler calls coupler_time_average_gather'
          call coupler_time_average_gather
c         write(6,*) 'coupler finishes coupler_time_average_gather'

          if (mynode == 0) then 
            call cpl_ocn_out(nsteps,OGT_O,SLT,UOC_O,VOC_O,
     &                       SST2,HBLM,OBEI_O
#ifdef biotic
     &                       ,FCOO_O
#endif
     &      , BETAO)

            call date_and_time (big_ben(1), big_ben(2), big_ben(3),
     &                        date_time)
            call convert2wall(date_time, w2_ocn)
            write(stdout,'(1x,''Wall Time in coupled ocean: '',f12.6)')
     &                    w2_ocn - w1_ocn
            call flush(stdout)

C           *  write quantities leaving the ogcm to the CM file
            IF (CSEC.EQ.0.) THEN 
C WGL April 20/2010 add 3 daily output
            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" SST")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9, OGT_O,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("SST2")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9,  SST2,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("HBLM")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9,  HBLM,    ibuf,     MAXX)

#ifdef coupler_debug 
           
            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("SALT")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9, SLT,    ibuf,     MAXX)
            
            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("USFC")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9, UOC_O,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("VSFC")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9, VOC_O,    ibuf,     MAXX)
#endif
            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("OBEI")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9, OBEI_O,    ibuf,     MAXX)
            ENDIF

          endif
        END IF ! 3D OGCM
      END IF  ! ocean coupling 

C
C Increment coupler time by 1 day 
C  (if coupling frequency is ever changed to something smaller than 1 day,
C   this will need to be decreased)
C
C
      CSEC = CSEC + CFREQ

C     * Calculate extended timestamp
      !--- This will also modify CYEAR,CDAY,CSEC
      CALL CTM2ETM(CYEAR,CDAY,CSEC,YEAR,MONTH,DAY,HOUR,MINUTE,SECOND)

C     * Calculate current time in total number of seconds
      CALL CTM2SEC(CYEAR,CDAY,CSEC,TSECOND)

C     * Determine if current loop need to do coupling to atmosphere
        
      IF ((MOD(INT(TSECOND),ATMSTEPS).EQ.0).AND.(COUPLERMOD.NE.1)) THEN
        COUPLING_ATMOS=.TRUE.
      ELSE
        COUPLING_ATMOS=.FALSE.
      ENDIF


C     * Determine if current loop need to do coupling to ocean

      IF (MOD(INT(TSECOND),OCNSTEPS).EQ.0) THEN 
        COUPLING_OCEAN=.TRUE.
      ELSE
        COUPLING_OCEAN=.FALSE. 
      ENDIF

C     * Increment coupling step if mpi fields  will be received during this loop

      IF (COUPLING_ATMOS.OR.COUPLING_OCEAN) THEN
        CSTEP = CSTEP + 1
      END IF

      IF (COUPLERMOD.EQ.0) THEN
C     * Check if we are in the last loop before the end of a calendar month
C     * Last loop will always occur at midnight on the first day of the month

        stop_day=1
!xxx        stop_day=3
#       ifdef coupler_stop_day
#         if coupler_stop_day > 0
        stop_day = coupler_stop_day
#         else
        call xit ("COUPLER",-21)
#         endif
#       endif
        IF ((DAY.EQ.stop_day).AND.(HOUR.EQ.0.).AND.(MINUTE.EQ.0.).AND.
     +     (SECOND.EQ.0.)) MONTH_END=.TRUE.

      ELSE
C     * In ocean-only mode, the model will run in 1 year chunks, so check if 
C     * we are in the last loop of the year.

        IF ((CDAY.EQ.1.).AND.(HOUR.EQ.0.).AND.(MINUTE.EQ.0.).AND.
     +     (SECOND.EQ.0.)) MONTH_END=.TRUE.
        
      END IF        

C     * If a coupling will occurs, calculate a RES field from, monthly values
C     *  (will be used in Lakes and Slabocean

      IF (COUPLING_ATMOS.OR.COUPLING_OCEAN) THEN
        TMP_TIME(1)=1.0  !since climatological datasets are defined at year=1
        TMP_TIME(2)=CDAY
        TMP_TIME(3)=CSEC

        CALL CTMINTR(M_CLIM_RES,M_CLIM_TIME,14,RES_CLIM,TMP_TIME,1,
     +              LON*LAT,1)  
      END IF

C     * ========================
C     * RECEIVE FROM MPI MODULES
C     * ========================

C     * -----------------------------
C     * COMMUNICATION WITH ATMOSPHERE
C     * -----------------------------
       
      IF ((COUPLING_ATMOS).AND.(mynode == 0)) THEN
        CALL Recv_fld (OUFS,  ibuf_OUFS,   atmos, a_oufs)
        CALL Recv_fld (OVFS,  ibuf_OVFS,   atmos, a_ovfs)
        CALL Recv_fld (OBEG,  ibuf_OBEG,   atmos, a_obeg)
        CALL Recv_fld (OBWG,  ibuf_OBWG,   atmos, a_obwg)
        CALL Recv_fld (ROFO,  ibuf_ROFO,   atmos, a_rofo)

c        IF (OCNMOD.gt.0) THEN ! I.E. IF NOT Specified OCEAN
          CALL Recv_fld (GC, ibuf_GC, atmos, a_gc)
c        ELSE         ! Specified OCEAN
c          !--- Store GC incomming from agcm in a dummy array
c          CALL Recv_fld (GC_AGCM, ibuf_GC, atmos, a_gc)
c        ENDIF

        CALL Recv_fld (OGT_AGCM, ibuf_OGT,    atmos, a_ogt)

        IF (OCNMOD.gt.0) THEN ! I.E. IF NOT Specified OCEAN
          CALL Recv_fld (SIC,   ibuf_SIC,    atmos, a_sic)
          CALL Recv_fld (SICN,  ibuf_SICN,   atmos, a_sicn)
        ELSE         ! Specified OCEAN
          !--- Store SIC,SICN incomming from agcm in dummy arrays
          CALL Recv_fld (SIC_AGCM,    ibuf_SIC,   atmos, a_sic)
          CALL Recv_fld (SICN_AGCM,  ibuf_SICN,   atmos, a_sicn)
        ENDIF
        CALL Recv_fld (SNO,   ibuf_SNO,    atmos, a_sno)
        CALL Recv_fld (OFSG,  ibuf_OFSG,   atmos, a_ofsg)

#ifdef coupler_specified_bc
        !--- Test for consistency between GC and SICN, GC and GT

        if (log_ice_check) then
          !--- Attach a file for output from this test
          if (len_trim(usr_home).gt.0) then
            !--- If we can get the value of the environment variable HOME
            !--- then create the debug output file relative to the
            !--- invoking users home dir
            strng=trim(adjustl(usr_home))//'/tmp/dbg_check_ICE'
          else
            !--- Otherwise the debug output file goes into the cwd
            strng='dbg_check_ICE'
          endif
          open(nfchk,file=trim(strng),form='formatted',
     &         position='APPEND')
        endif

        chkerr=0
        do i=1,lon
          do j=1,lat
            !--- Ignore land points
            if (gc(i,j).lt.-0.5) cycle
            if (ocnmod.gt.0) then
              sicn_val = sicn(i,j)
            else
              sicn_val = sicn_agcm(i,j)
            endif
            if (sicn_val.le.sicn_crt .and. gc(i,j).gt.0.5) then
              !--- This is open water according to SICN
              !--- but GC says it is an ice covered point
              write(6,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &          ' CPL recvd from ATM inconsistent SICN=',
     &          sicn_val,' and GC=',gc(i,j),
     &          ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              if (log_ice_check) then
                write(nfchk,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &            ' CPL recvd from ATM inconsistent SICN=',
     &            sicn_val,' and GC=',gc(i,j),
     &            ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              endif
              chkerr=chkerr+1
            endif
            if (sicn_val.gt.sicn_crt .and. gc(i,j).lt.0.5) then
              !--- This is an ice covered point according to SICN
              !--- but GC says it is open water
              write(6,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &          ' CPL recvd from ATM inconsistent SICN=',
     &          sicn_val,' and GC=',gc(i,j),
     &          ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              if (log_ice_check) then
                write(nfchk,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &            ' CPL recvd from ATM inconsistent SICN=',
     &            sicn_val,' and GC=',gc(i,j),
     &            ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              endif
              chkerr=chkerr+1
            endif
            if (gc(i,j).lt.0.5 .and. ogt_agcm(i,j).lt.gtfsw) then
              !--- This is open water according to GC but GT is
              !--- less than the freezing point of sea water
              write(6,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &          ' CPL recvd from ATM inconsistent GT=',
     &          ogt_agcm(i,j),' and GC=',gc(i,j),
     &          ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              if (log_ice_check) then
                write(nfchk,'(a,g12.4,a,g12.4,a,2i4,a,2i4)')
     &            ' CPL recvd from ATM inconsistent GT=',
     &            ogt_agcm(i,j),' and GC=',gc(i,j),
     &            ' at lon,lat: ',i,j,' year,day: ',year_atm,day_atm
              endif
              chkerr=chkerr+1
            endif
          enddo
        enddo
        if (chkerr.gt.0) then
          write(6,'(a,i6,a)')'Found ',chkerr,' inconsistencies'
          if (.not. log_ice_check) then
            call xit("CPL:CHECK",-2)
          endif
        endif
        close(nfchk)
#endif

#if defined biotic
        CALL Recv_fld (PMSL,  ibuf_PMSL,   atmos, a_pmsl)
        CALL Recv_fld (SWMX,  ibuf_SWMX,   atmos, a_swmx)
#ifdef agcm13
c    CC:
c    In concentration scenarios, fill surface CO2 w/ current ppm value. 
c     Since ocean expects XSRF array, convert to MMR via factor XCO2conv.
c
        IF (GHG_CO2_MOD.EQ.0) THEN
           CALL Recv_fld (XCO2,  ibuf_XCO2,   atmos, a_xsrf)
        ELSE
           DO N=1,8
             ibuf_XCO2(N)=ibuf_SWMX(N)
           ENDDO
           ibuf_XCO2(3)=NC4TO8("XCO2")
           DO J = 1, LAT
             DO I = 1, LON
               XCO2(I,J)  = XCO2conv*GHG_CO2
             END DO
           END DO
        ENDIF
#else
        CALL Recv_fld (XCO2,  ibuf_XCO2,   atmos, a_xsrf)
#endif
#endif

c       write(6,*) 'coupler calls ctem around here'

# ifdef coupler_ctem
        CALL CTEM_RECV_FLD
# endif

c       write(6,*) 'coupler calls Recv_fld(MSG)'

        CALL Recv_fld (MSG,   ibuf_MSG,    atmos, d_msg)

C     *------------------------------------------------------------
C     *  GET AGCM TIME INFORMATION AND COMPARE TO INTERNAL COUPLER
C     *  TIME INFORMATION FOR POSSIBLE INCONSISTENCIES.
C     *------------------------------------------------------------

C available AGCM messages
C    MSG(1) = Julian day of year
C    MSG(2) = number of days since start of simulation (NDAYS)
C    MSG(3) = present month (MONTH)
C    MSG(4) = set to DONE if AGCM is at the end of a month
C    MSG(5) = timestep (KSTART)

 
C        IF ((MSG(4) .EQ. nc4to8("DONE")).AND.(.NOT.MONTH_END)) THEN 
C           ! AGCM has reached the end of month but not the coupler
C           WRITE (NF6,*) 'MONTH_END INCONSISTENT. CHECK AGCM FOR ERROR'
C           CALL XIT                                     ('COUPLER',-18)
C        END IF    

C        IF ((MSG(4) .NE. nc4to8("DONE")).AND.(MONTH_END)) THEN 
C           ! Coupler is at the end of a month, but not AGCM
C           WRITE (NF6,*) 'MONTH_END INCONSISTENT. CHECK AGCM FOR ERROR'
C           CALL XIT                                     ('COUPLER',-19)
C        END IF

C     * CALCULATE EXPECTED AGCM TIMESTEP

      KSTEP=  ((365*24*60*60*(INT(CYEAR)-1))+
     +             (24*60*60*(INT(CDAY)-1))+
     +                      ((INT(CSEC))))/INT(DELT)

#ifdef _debug_cpl_driver_
        write(strng,'(a,2i10)')" KSTEP,MSG(5) = ",kstep,msg(5)
        caller_line      = __LINE__
        call dbg_out(strng, caller_file_name, caller_line)
        write(strng,'(a,3g12.4)')" CYEAR,CDAY,CSEC = ",CYEAR,CDAY,CSEC
        caller_line      = __LINE__
        call dbg_out(strng, caller_file_name, caller_line)
#endif

        IF (KSTEP.NE.MSG(5)) THEN
            ! compare expected agcm timestep of this loop to timestep obtained from AGCM
            write (nf6,*) kstep,atmsteps,delt,msg(5)
            WRITE (NF6,*) 'TIME_STEP INCONSISTENT, CHECK AGCM FOR ERROR'
            CALL XIT                                     ('COUPLER',-20)
        END IF



C       * Convert Wind stresses received from agcm to ocean grid
        CALL A2OGRID(OUFS,LONH,LATH,DELO,BETAO,0.,0.,1,OUFS_O)
        CALL A2OGRID(OVFS,LONH,LATH,DELO,BETAO,0.,0.,1,OVFS_O)       
         

C     *-------------------------
C     * COMMUNICATION WITH LAKES
C     *-------------------------

        IF(OCNMOD.gt.0)THEN ! IE IF NOT Specified OCEAN

         CALL LAKES_SUB(RES_CLIM,RES_AGCM,CDAY,NLAKES,LAKESI,LAKESJ,
     +                  OBEG,GC,OGT_AGCM,SIC,ICEMOD,CFREQ)

        ENDIF

C     *--------------------------
C     * COMMUNICATION WITH ICEDYN
C     *--------------------------

         IF (ICEMOD .EQ. 1) THEN

#ifdef coupler_debug
        CALL OFAPPND(91,'ICEDYN-IN','UNFORMATTED',IOS)
        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" UOC")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, UOC,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" VOC")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, VOC,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("  GC")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, GC,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" SIC")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, SIC,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("SICN")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, SICN,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" SNO")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, SNO,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("OUFS")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, OUFS,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("OVFS")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(91, OVFS,    ibuf,     MAXX)

        CLOSE(91)
#endif
        IF (OCNMOD.gt.0) THEN ! IE IF NOT Specified OCEAN

         CALL ICEDYN_SUB(UOC,VOC,GC,SIC,SICN,SNO,OUFS,OVFS,UICE,VICE,
     &                   CFREQ)

        ENDIF

#ifdef coupler_debug
        CALL OFAPPND(92,'ICEDYN-OUT','UNFORMATTED',IOS)
        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("  GC")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(92, GC,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" SIC")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(92, SIC,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("SICN")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(92, SICN,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8(" SNO")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(92, SNO,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("UICE")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(92, UICE,    ibuf,     MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("VICE")
     &                      ,0,LON,LAT,0,1)
        CALL PUTFLD2(92, VICE,    ibuf,     MAXX)

        CLOSE(92)
#endif



C     *  write the ice velocities to the CM file
           IF (CSEC.EQ.0.) THEN
            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("UICE")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, UICE,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("VICE")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, VICE,    ibuf,     MAXX)
           ENDIF

         END IF


C     *---------------------------
C     * COMMUNICATION WITH FLUXADJ
C     *---------------------------

        IF(OCNMOD.gt.0)THEN ! IE IF NOT Specified OCEAN

         CALL FLUXADJ_SUB(TIMELABEL,CDAY, CSEC, MONTH, GC,OGT_AGCM,
     +    SLT, SIC, 
     +    ROFO, OBEI, OBEG, OBWG, OBEA_O, OBWA_O,
     +    OFSG,   PMSL, SWMX,  XCO2,   SICN,
     +    QSOL_O, P_O,  XKW_O, XCO2_O, SICN_O,
     +    YGWO, YGWS, YSWO, YSWS, YSWI, YDEP,
# ifdef river_spread
     +    NSPREAD,RIVER_SPREAD_ARRAY,SPREAD_FRACT,
# endif
     +    LATO, LATH, LONO, LONH, DELO, BETAO, DEPTH,
     +    IFLUX, OCNMOD, RIVMOD, 
     +    M_CLIM_ICE, M_CLIM_TEMP_O, M_CLIM_SALT_O,
     +    M_HCORR, M_MCORR, M_HCORR2, M_MCORR2, M_CLIM_TIME, SIC12)

        ENDIF

# ifdef coupler_ctem
#   ifndef ctem_read_spec_file
         CALL CTEM_CPL(CDAY,TIMELABEL,GC,OUFS,OVFS)
#   endif
# endif

       END IF  ! atmosphere coupling


C     * ------------------------
C     * COMMUNICATION WITH OCEAN
C     * ------------------------


       IF ((COUPLING_OCEAN).AND.(mynode == 0)) THEN

c      write(nf6,*) "received from ocean module"

C       CALL Recv_fld (OGT_O,  ibuf_OGT_O,  ocean,  o_ogt)
C       CALL Recv_fld (SLT,    ibuf_SLT,    ocean,  o_slt)
C       CALL Recv_fld (UOC_O,  ibuf_UOC_O,  ocean,  o_uoc)
C       CALL Recv_fld (VOC_O,  ibuf_VOC_O,  ocean,  o_voc)
C       CALL Recv_fld (OBEI_O, ibuf_OBEI_O, ocean,  o_obei)


C      * Converts fields from oceanic to atmospheric grid

          IF (OCNMOD.gt.0) THEN ! IE IF NOT Specified OCEAN
           CALL O2AGRID(OGT_O,LONO,LATO,DELO,BETAO,OGT)
          ENDIF

#ifdef biotic
          CALL O2AGRID(FCOO_O,LONO,LATO,DELO,BETAO,FCOO)
#endif

#if defined biotic || defined coupler_ctem

          DO J = 1, LAT
            DO I = 1, LON

c if it is carbon experiment Pm1, reset FCOO to 0 (no Fco2 flux to the AGCM)
# if defined bio_Pm1 || ! defined biotic
               FCOO(I,J) = 0.0
# endif


# ifdef coupler_ctem
               IF(GC(I,J).LT.-0.5)THEN   ! IF LAND
                 FCOL(I,J) = -1.0*CFNBARY(I,J)*1.e-6
               ELSE
                 FCOL(I,J) = 0.0
               ENDIF
# else
               FCOL(I,J) =0.0
# endif

c if it is carbon experiment Pm1, reset FCOO to 0 (no Fco2 flux to the AGCM)
c
#ifdef bio_Pm1
               FCOO(I,J) = 0.0
#endif

c Combine FCOO/FCOL, change their units to  kg CO2/m2/s, then add anthopogenic emissions
               FCOK(I,J) = ((FCOO(I,J) + FCOL(I,J)) * 0.044011)
     +                    + EM_CO2(I,J)


c convert from kg CO2/m2/s to mol C/m2/s  ( 1/0.044011 = 22.72159233 )
               FCO2(I,J) = FCOK(I,J) * 22.72159233


C Other GHG fluxes
C
C              EM_CH4(I,J)
C              EM_N2O(I,J)
C              EM_CFC11(I,J)
C              EM_CFC12(I,J)
C
            ENDDO
          ENDDO

c  write quantities entering the ogcm to the CM file
          IF (CSEC.EQ.0.) THEN

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("XCO2")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, XCO2,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("SWMX")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, SWMX,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("OFSG")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, OFSG,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("PMSL")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, PMSL,    ibuf,     MAXX)


            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("FCOK")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, FCOK,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("FCOO")
     &                      ,0,OLON,OLAT,0,1)
            CALL PUTFLD2(NF9, FCOO_O,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("FCOL")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, FCOL,    ibuf,     MAXX)

            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("FCO2")
     &                      ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, FCO2,    ibuf,     MAXX)


            CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("ECO2")
     &                   ,0,LON,LAT,0,1)
            CALL PUTFLD2(NF9, EM_CO2,  ibuf,     MAXX)

C           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("ECH4")
C    &                   ,0,LON,LAT,0,1)
C           CALL PUTFLD2(NF9, EM_CH4,  ibuf,     MAXX)

C           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("EN2O")
C    &                   ,0,LON,LAT,0,1)
C           CALL PUTFLD2(NF9, EM_N2O,  ibuf,     MAXX)

C           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("EC11")
C    &                   ,0,LON,LAT,0,1)
C           CALL PUTFLD2(NF9, EM_CFC11,  ibuf,     MAXX)

C           CALL SETLAB(ibuf, nc4to8("GRID"), TIMELABEL, nc4to8("EC12")
C    &                   ,0,LON,LAT,0,1)
C           CALL PUTFLD2(NF9, EM_CFC12,  ibuf,     MAXX)

          ENDIF
#endif          

          IF (OCNMOD.EQ.1) THEN
           CALL A2OGRID(OGT,LONO,LATO,DELO,BETAO,0.,0.,0,OGT_O)
          END IF 

#ifdef freezecheck
          CALL O2AGRID(OBEI_O,LONO,LATO,DELO,BETAO,OBEI)

C      * Creates ice if SSTs were changed in the ogcm due to the freezecheck option

C         DO J=1,LAT
C           DO I=1,LON
C             SIC(I,J)=SIC(I,J)+(OBEI(I,J)*CFREQ/HF)

C      * Reset ground cover type if it has changed; set sicn=0.15 if this is new ice forming

C             IF (SIC(I,J).GE.SICMIN) THEN
C               IF (GC(I,J).LT.0.5) SICN(I,J)=0.15
C               GC(I,J)=1
C             ENDIF              
C           ENDDO
C         ENDDO
         
#endif 

C      * Convert the vector fields from the ocean to atmos grid
C      * via a colocate and then a o2agrid interpolation

          CALL COUV(UOC_O,BETAO,NLON,NLAT,LATO,LONO,LATH,LONH,UOC_CO)
          CALL O2AGRID(UOC_CO,LONO,LATO,DELO,BETAO,UOC)

          CALL COUV(VOC_O,BETAO,NLON,NLAT,LATO,LONO,LATH,LONH,VOC_CO)
          CALL O2AGRID(VOC_CO,LONO,LATO,DELO,BETAO,VOC) 
          
       END IF  ! ocean coupling  and mynode == 0

C    * Add Lakes OGTs to Ocean OGTs before sending it back to AGCM
C    *  OGT is only defined over ocean points
C    *  while Lakes points given by BETA_LAKES are only defined
C    *  over land-based lake points

       IF (OCNMOD.gt.0) THEN ! IE IF NOT Specified OCEAN
         IF (mynode == 0) then
          DO J = 1, LAT
            DO I = 1, LON
             OGT(I,J)= BETAA(I,J)*OGT(I,J)
     +               + BETA_LAKES(I,J)*OGT_AGCM(I,J)
            END DO
          END DO
         END IF  ! mynode == 0
       ENDIF

C     *=================================================================
C     * CHECK FOR NUMBER OF COUPLING STEP TO EXECUTE OR FOR END OF MONTH
C     *=================================================================

#ifdef _debug_cpl_driver_
        write(strng,'(a,i6,a)')'*====   END OF LOOP ', ICOUNT, ' ====*'
        caller_line      = __LINE__
        call dbg_out(strng, caller_file_name, caller_line)
#endif

         IF (ICOUNT .GE. NCOUNT .OR. MONTH_END) THEN
            ! NCOUNT is read from the modl.dat file. If exceeded, then release
            ! all executables from MPI and exit the loop.
            ! MONTH_END becomes true during the last loop of a month.

            CTRL(1) = 2   ! STOP
            GO TO 888
         ELSE
            CTRL(1) = 1   ! GO
         END IF

 
         IF (stdout > 0 )
     +      WRITE (NF6, *) '* ==== END OF LOOP ', ICOUNT, ' ====*'

      END DO   ! ICOUNT


888   CONTINUE

C
C We are now finishing up the model month
C

C Write new CS file
C
      IF (mynode == 0) then 
      CALL WRITECS( NF2, NLEV, TIMELABEL, CYEAR, CDAY, CSEC, 
     +               DSOURCE,GTYPE,CPLRADIUS,
     +               LATO, LATH, LONO, LONH, DEPO, DEPOH, CPL_ZBOT,BASN
     +                    ,RES_AGCM, GC ,SIC, SICN, SNO
     +                    ,OGT, OGT_O, SLT
     +                    ,UOC, VOC, OUFS_O, OVFS_O
     +                    ,OBEA_O, OBWA_O
     +                    ,YGWO, YGWS, YSWO, YSWS, YSWI, YDEP
     +                    ,OBEI
     +                    ,XCO2_O, XKW_O, QSOL_O
     +                    ,P_O, SICN_O, FCOK
     +                    )

      ENDIF ! mynode == 0

#ifdef coupler_ctem
# ifdef ctem_write_spec_file
      !--- Save the file containing CTEM fields that
      !--- were sent to the atm each day this month
      !--- The file named ctem_local_file was created by ctem_write_fld
      call date_and_time(values=time_values)
      call convert2wall(time_values, time_in)

      if (ctem_write_type.eq.1) then
        !--- Write yearly files
        strng=' '
        write(strng,'(2a,i4.4)')
     &    trim(adjustl(ctem_write_file)),"_",ctem_write_year
        if (ctem_write_month.eq.1) then
          !--- Create a new file every Jan
          cc_save_clobber=.true.
          cc_save_append=.false.
        else
          !--- Otherwise append to an existing file
          cc_save_clobber=.false.
          cc_save_append=.true.
        endif
        cc_save_del_local=.true.
        call cc_save(trim(ctem_local_file),trim(strng),
     &    cc_save_clobber,cc_save_append,cc_save_del_local,1)
      else
        !--- Write monthly files
        strng=' '
        write(strng,'(2a,i4.4,a,i2.2)')
     &    trim(adjustl(ctem_write_file)),"_",
     &    ctem_write_year,"_m",ctem_write_month
        cc_save_clobber=.true.
        cc_save_append=.false.
        cc_save_del_local=.true.
        call cc_save(trim(ctem_local_file),trim(strng),
     &    cc_save_clobber,cc_save_append,cc_save_del_local,1)
      endif

      call date_and_time(values=time_values)
      call convert2wall(time_values, time_out)
      time_in=time_out-time_in
      write(6,'(a,g10.3)')'time in cc_save (sec): ',time_in
# endif
#endif

      IF (stdout > 0)  WRITE (NF6, *) "MPI Coupler: Exiting            "

      CLOSE(NF1)
      CLOSE(NF4)
      CLOSE(NF7)
      CLOSE(NF8)
      CLOSE(NF9)
# if defined biotic && defined bio_Fe_mask
      CLOSE(NF10)
# endif
      CLOSE(NF17)
# if defined biotic || defined coupler_ctem
      CLOSE(NF30)
C     CLOSE(NF31)
C     CLOSE(NF32)
C     CLOSE(NF33)
C     CLOSE(NF34)
# endif

      CLOSE(NF35)
      CLOSE(NF36)
      CLOSE(NF37)
      CLOSE(NF38)
      CLOSE(NF39)


      CLOSE(NF5)
      CLOSE(NF6)

C tell the atmosphere to stop
C
      IF (mynode == 0) THEN
        !--- This will be read by the call to recv_fld at the top of the
        !--- ICOUNT loop in the AGCM, which will cause the AGCM to stop
        !--- since CTRL(1) = 2 for this call send_fld
        CALL Send_fld (CTRL,    ibuf_CTRL,   atmos, d_msg)
      ENDIF


      IF (OCNMOD.EQ.2) THEN
C----------------------------------------------------------------------- 
C Finalize 3D OGCM
C-----------------------------------------------------------------------

c-----------------------------------------------------------------------
c     finish up diagnostics
c-----------------------------------------------------------------------

      call time_average_dump
      
c-----------------------------------------------------------------------
c     output restart file
c-----------------------------------------------------------------------

      call timestamp('Writing Restart file')
      TMR_START(tmrA(iOWRT))
      call owrt2
      TMR_END(tmrA(iOWRT))

c-----------------------------------------------------------------------
c     documentation info at end of run
c-----------------------------------------------------------------------

      call docmnt (stdout, .true., .true., .true., .false., iprnt)
      
      if (stdout > 0) write (stdout,23) itt,years
 23   format('finish at itt = ',i10,2x,' years = ', f12.6,/)
      
      call cpu_time(t2)
      call date_and_time (big_ben(1), big_ben(2), big_ben(3), date_time)
      if (stdout > 0) then
         call convert2wall(date_time,w2)
         write(stdout,'(1x,''Cpu Time in ocean: '',f12.6)') t2 - t1
         write(stdout,'(1x,''Wall Time in ocean: '',f12.6)') w2 - w1
      endif
      
      if (stdout > 0) write (stdout,'(/,1x,a16)') 'OCEAN MODEL DONE'
      
      TMR_END(tmrA(iOCEAN))
      if (stdout > 0) then
        TMR_PRINT(stdout)
      endif
      
      if (stdout > 0) close (unit=stdout,status='keep')
*pdir release

      close(icccri)
      if (mynode == 0) then
        close(icccro)
        close(iunccco)
      endif

      ENDIF  ! (ocnmod = 2)
C-----------------------------------------------------------------------

c     Exit MPI

#ifdef _debug_cpl_driver_
      write(strng,'(a)')" *** Exiting Coupler ***"
      caller_line      = __LINE__
      call dbg_out(strng, caller_file_name, caller_line)
#endif

      write(6,*)'CPL_DRIVER: before mpi_finalize'
      call flush(6)

      CALL MPI_Finalize(ierr)

      write(6,*)'CPL_DRIVER: after mpi_finalize'
      call flush(6)

      END

#endif
