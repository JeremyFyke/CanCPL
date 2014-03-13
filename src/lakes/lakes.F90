module lakes

  use grid_desc, only: grid_desc_list
  use com_cpl,   only: atm_grid_idx, ocn_grid_idx
  use ccc_io

  implicit none

  private

  public :: lakes_init, lakes_sub, add_lakes_to_gt

  integer, parameter :: maxx=131328 !--- 256x513
  integer, parameter :: levmax=50   ! Maximum number of vertical levels

  !--- Number of lon/lat values on ocean grid as read from the OGI file
  !--- This will include an overlap longitude
  integer :: nlon_ocn=0, nlat_ocn=0

  !--- number of lon/lat values on atm grid
  !--- this will include an overlap longitude
  integer :: nlon_atm=0, nlat_atm=0

  !--- Allocatable arrays on atm grid
  REAL, allocatable :: BETA_LAKES(:,:) ! LAKE BETAS (1=LAKES, 0=LAND/SEA)
  REAL, allocatable :: BETAA(:,:)      ! Atmosphere grid beta (1=ocean, 0=land)

  REAL, allocatable :: RES_AGCM (:,:)    ! Residual over lakes
  REAL, allocatable :: RES_CLIM(:,:)     ! Residual over lakes climatology
  REAL, allocatable :: M_CLIM_RES(:,:,:) ! Monthly Climatological residual on atmosphere grid

  !--- Allocatable arrays on ocn grid
  REAL, allocatable :: BETAO(:,:)      ! Ocean grid beta (1=ocean 0=land)
  REAL, allocatable :: LONO (:,:)      !  Ocean grid longitudes (centre)
  REAL, allocatable :: LONH (:,:)      !  Ocean grid longitudes (edge)
  REAL, allocatable :: LATO (:,:)      !  Ocean grid latitudes (centre)
  REAL, allocatable :: LATH (:,:)      !  Ocean grid latitude (edge)
  REAL, allocatable :: DELO (:,:)      !  Ocean grid areas
  REAL, allocatable :: CPL_ZBOT(:,:)   !  Depth of bottom of ocean
  REAL, allocatable :: BASN (:,:)      !  Original basin number
  integer, allocatable :: IBASIN(:,:)  !  Basin number assigned to each ocean grid
  REAL, allocatable :: DX   (:,:)      !  East-West ocean grid cell extent
  REAL, allocatable :: DY   (:,:)      !  North-South ocean grid cell extent

  REAL DEPO (LEVMAX) !  Ocean grid depths (middle)
  REAL DEPOH(LEVMAX) !  Ocean grid depths (bottom)

  REAL :: TMP_TIME(3)          ! Temporary time array (cyear,cday,csec)
  REAL :: M_CLIM_TIME(3,0:13)  ! cyear, cday and csec for the monthly climatological fields

  !  Number of latitude, longitude and vertical points in
  !  the ocean model according to the data description file
  INTEGER NLON_desc, NLAT_desc, NLEV_desc

  !  Depth of the upper ocean layer (m)
  REAL DEPTH

  ! Number of cells which are inland sea/lake points
  INTEGER :: NLAKES = 0

  ! Longitude of lake points
  INTEGER LAKESI(100)

  ! Latitude of lake points
  INTEGER LAKESJ(100)

  integer, parameter :: nf1 = 1
  integer, parameter :: nf4 = 4

  character(len=8) :: dsource ! Data Source
  character(len=8) :: gtype   ! Grid type
  REAL :: ORADIUS ! Radius of the earth

  integer :: nc4to8

  character(len=64) :: ocn_data_description_file

contains

  subroutine lakes_init()
    !--- Initialize variables related to unresolved lakes and inland seas

    logical :: remote
    integer :: i
    integer :: ibuf(8), idat(2*maxx)
    common /iocom/ ibuf,idat

    !--- Define arrays containing atm and ocn coordinate variables

    !--- number of grid cells containing lakes
    nlakes = 40

    !--- Longitude of lake points
    lakesi(1:40) = (/ 15,15,14,19,20,19,11,12,13,14,15,19,98,12,14,19,98,99,98, 6, &
                       7, 5, 7, 8, 8, 9, 8, 9,98,85,86,93,94,97,89,90,92,93,91,92/)

    !--- Latitude of lake points
    lakesj(1:40) = (/ 39,40,41,42,42,47,48,48,48,48,48,48,48,49,49,49,49,49,50,52, &
                      52,53,53,53,54,54,55,56,57,58,58,58,58,58,59,59,59,59,60,60 /)

    !--- AGCM grid
    !--- grid_desc_list(atm_grid_idx) % size = total number of cells in the AGCM grid
    !--- grid_desc_list(atm_grid_idx) % dims(1:2) = (nlon, nlat)
    !--- grid_desc_list(atm_grid_idx) % center_lon(:) contains AGCM lon coords
    !--- grid_desc_list(atm_grid_idx) % center_lat(:) contains AGCM lat coords
!    nlon_atm = grid_desc_list(atm_grid_idx) % dims(1) + 1
    nlon_atm = grid_desc_list(atm_grid_idx) % dims(1)
    nlat_atm = grid_desc_list(atm_grid_idx) % dims(2)
!    if ( lon*lat /= grid_desc_list(atm_grid_idx) % size ) then
!      write(6,*)'lakes_init: Problem with AGCM grid description'
!      write(6,*)'   nlon = ',lon,'  nlat = ',lat,'  size = ',grid_desc_list(atm_grid_idx)%size
!      call flush(6)
!      call xit("lakes_init",-1)
!    endif

    !--- Allocate arrays to contain quantities on the atm grid
    if ( allocated(BETA_LAKES) ) deallocate(BETA_LAKES)
    allocate( BETA_LAKES(nlon_atm,nlat_atm) )

    if ( allocated(BETAA) ) deallocate(BETAA)
    allocate( BETAA(nlon_atm,nlat_atm) )

    if ( allocated(RES_AGCM) ) deallocate(RES_AGCM)
    allocate( RES_AGCM(nlon_atm,nlat_atm) )

    if ( allocated(RES_CLIM) ) deallocate(RES_CLIM)
    allocate( RES_CLIM(nlon_atm,nlat_atm) )

    if ( allocated(M_CLIM_RES) ) deallocate(M_CLIM_RES)
    allocate( M_CLIM_RES(nlon_atm,nlat_atm,0:13) )

    !--- OGCM grid
    !--- grid_desc_list(ocn_grid_idx) % size = total number of cells in the OGCM grid
    !--- grid_desc_list(ocn_grid_idx) % dims(1:2) = (nlon, nlat)
    !--- grid_desc_list(ocn_grid_idx) % center_lon(:) contains OGCM lon coords
    !--- grid_desc_list(ocn_grid_idx) % center_lat(:) contains OGCM lat coords
!    nlon_ocn = grid_desc_list(ocn_grid_idx) % dims(1) + 1
    nlon_ocn = grid_desc_list(ocn_grid_idx) % dims(1)
    nlat_ocn = grid_desc_list(ocn_grid_idx) % dims(2)
!    if ( nlon_ocn*nlat_ocn /= grid_desc_list(ocn_grid_idx) % size ) then
!      write(6,*)'lakes_init: Problem with OGCM grid description'
!      write(6,*)'   nlon_ocn = ',nlon_ocn,'  nlat_ocn = ',nlat_ocn,'  size = ',grid_desc_list(ocn_grid_idx)%size
!      call flush(6)
!      call xit("lakes_init",-2)
!    endif

    !--- Allocate arrays to contain quantities on the ocean grid
    if ( allocated(BETAO) ) deallocate(BETAO)
    allocate( BETAO(nlon_ocn,nlat_ocn) )

    if ( allocated(LONO) ) deallocate(LONO)
    allocate( LONO(nlon_ocn,nlat_ocn) )

    if ( allocated(LONH) ) deallocate(LONH)
    allocate( LONH(nlon_ocn,nlat_ocn) )

    if ( allocated(LATO) ) deallocate(LATO)
    allocate( LATO(nlon_ocn,nlat_ocn) )

    if ( allocated(LATH) ) deallocate(LATH)
    allocate( LATH(nlon_ocn,nlat_ocn) )

    if ( allocated(DELO) ) deallocate(DELO)
    allocate( DELO(nlon_ocn,nlat_ocn) )

    if ( allocated(CPL_ZBOT) ) deallocate(CPL_ZBOT)
    allocate( CPL_ZBOT(nlon_ocn,nlat_ocn) )

    if ( allocated(BASN) ) deallocate(BASN)
    allocate( BASN(nlon_ocn,nlat_ocn) )

    if ( allocated(IBASIN) ) deallocate(IBASIN)
    allocate( IBASIN(nlon_ocn,nlat_ocn) )

    if ( allocated(DX) ) deallocate(DX)
    allocate( DX(nlon_ocn,nlat_ocn) )

    if ( allocated(DY) ) deallocate(DY)
    allocate( DY(nlon_ocn,nlat_ocn) )

!    !--- Assign ocean coordinates from the ocean grid description
!    LONO(:,:) = reshape( grid_desc_list(ocn_grid_idx)%center_lon(:), (/nlon_ocn,nlat_ocn/) )
!    LATO(:,:) = reshape( grid_desc_list(ocn_grid_idx)%center_lat(:), (/nlon_ocn,nlat_ocn/) )

    !--- Identify lake cells on the AGCM grid
    beta_lakes(:,:) = 0.
    do i=1,nlakes
      beta_lakes(lakesi(i),lakesj(i)) = 1.
    end do

    !--- Read data description from a file
!    OPEN(NF1,FILE='OLDCS',FORM='UNFORMATTED')
    ocn_data_description_file='uwl_canesm4_1_1_256x192l40_datadesc'
    call cc_open(nf1,trim(ocn_data_description_file),remote,1)
    CALL READOGI(NF1,NLON_OCN,NLAT_OCN,MAXX,LEVMAX,IBUF,MAXX,DSOURCE,GTYPE, &
                 ORADIUS,LATO,LATH,LONO,LONH,DEPO,DEPOH,CPL_ZBOT,BASN, &
                 IBASIN,NLON_desc,NLAT_desc,NLEV_desc)
    call cc_close(nf1,trim(ocn_data_description_file),remote,1)

write(6,*)'NLON_OCN=',NLON_OCN,'  NLAT_OCN=',NLAT_OCN
write(6,*)'NLON_desc=',NLON_desc,'  NLAT_desc=',NLAT_desc,'  NLEV_desc=',NLEV_desc
call flush(6)

!001:       SUBROUTINE READOGI(NF,IM,JM,IJM,KM,IBUF,MAXX,DSOURCE,GTYPE,
!002:      1                   RADIUS,LAT,LATH,LON,LONH,Z,ZH,ZB,BASN,IBASIN,
!003:      2                   NLON,NLAT,NLEV)
!
!028: C     * DSOURCE = DATA SOURCE (CURRENTLY ONLY OGCM1,2,3 AND OCEANOBS)
!029: C     * GTYPE   = GRID TYPE (CURRENTLY ONLY LL FOR LAT/LON GRID)
!030: C     * RADIUS  = RADIUS OF THE EARTH (DEPENDS ON MODEL)
!031: C     * LAT     = LATITUDES OF FULL INDEX GRID CELL
!032: C     * LATH    = LATITUDES OF HALF INDEX GRID CELL
!033: C     * LON     = LONGITUDES OF FULL INDEX GRID CELL
!034: C     * LONH    = LONGITUDES OF HALF INDEX GRID CELL
!035: C     * Z       = CENTER DEPTH LEVEL OF FULL INDEX GRID CELL
!036: C     * ZH      = CENTER DEPTH LEVEL OF HALF INDEX GRID CELL
!037: C     * GTYPE   = GRID TYPE (CURRENTLY ONLY LL IS VALID)
!038: C     * ZB      = DEPTH LEVEL OF BOTTOM OF THE OCEAN
!039: C     * BASN    = ORIGINAL BASIN NUMBER
!040: C     * IBASIN  = BASIN NUMBER ASSIGNED TO EACH OCEAN GRID CELL
!041: C     * NLON    = NUMBER OF LONGITUDES (INCLUDING CYCLIC ONE)
!042: C     * NLAT    = NUMBER OF LATITUDES
!043: C     * NLEV    = NUMBER OF DEPTH LEVELS

    !--- *  DEPTH OF THE UPPER OCEAN LAYER
    DEPTH=DEPOH(1)

write(6,*)'DEPTH=',DEPTH
call flush(6)

    !--- calculate grid cell area

    !--- GRIDINF parameter list
    !---  input: ORADIUS, NLON, NLAT
    !---  input: LAT(nlon,nlat), LATH(nlon,nlat), LONH(nlon,nlat)
    !--- output: DELO(nlon,nlat), DX(nlon,nlat), DY(nlon,nlat)

    call gridinf(oradius,nlon_ocn,nlat_ocn,lato,lath,lonh,delo,dx,dy)

    !--- * CALCULATE SURFACE BETA ON OCEAN GRID
    CALL BETAINF(NLON_desc,NLAT_desc,DEPTH,0.,CPL_ZBOT,BETAO)

    !--- * CALCULATE SURFACE BETA ON ATMOSPHERE GRID
    CALL O2AGRID(BETAO,LONO,LATO,DELO,BETAO,BETAA)

    !--- Read RES climatology (M_CLIM_RES) from a file and define M_CLIM_TIME
    OPEN(NF4,FILE='RESID',FORM='UNFORMATTED')
    CALL GETFORCING(NF4,12,NLON_ATM,NLAT_ATM,nc4to8(" RES"), M_CLIM_RES, M_CLIM_TIME)
    close(NF4)

write(6,*)'Leaving lakes_init'
call flush(6)

  end subroutine lakes_init

  !=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!
  !=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!

  subroutine interp_res(cday, csec)
    REAL CYEAR, CDAY, CSEC
    TMP_TIME(1)=1.0  !since climatological datasets are defined at year=1
    TMP_TIME(2)=CDAY
    TMP_TIME(3)=CSEC
    CALL CTMINTR(M_CLIM_RES,M_CLIM_TIME,14,RES_CLIM,TMP_TIME,1,NLON_ATM*NLAT_ATM,1)
  end subroutine interp_res

  !=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!
  !=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!

  subroutine add_lakes_to_gt(OGT, OGT_AGCM)
    !--- * Add Lakes OGTs to Ocean OGTs before sending it back to AGCM
    !--- *  OGT is only defined over ocean points
    !--- *  while Lakes points given by BETA_LAKES are only defined
    !--- *  over land-based lake points

    !--- OGT_AGCM is RECEIVED FROM AGCM AND MOFIFIED BY LAKES
    REAL OGT (:,:)
    REAL OGT_AGCM(:,:)

    integer :: i,j

    DO J = 1, NLAT_ATM
      DO I = 1, NLON_ATM
        OGT(I,J)= BETAA(I,J)*OGT(I,J) + BETA_LAKES(I,J)*OGT_AGCM(I,J)
      END DO
    END DO
  end subroutine add_lakes_to_gt

  !=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!
  !=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!=!

      SUBROUTINE LAKES_SUB(RES,RES_LAKES,CDAY,BEG,GC,GT,SIC,ICEMOD,DT)

!=======================================================================
!
!     * LAKES: COMPUTES THERMODYNAMIC ICE FORMATION ON INLAND LAKES 
!     *        POINTS (CHANGES GC AS REQUIRED).
!
!=======================================================================

      IMPLICIT NONE

      REAL BEG  (NLON_ATM,NLAT_ATM)
      REAL GT   (NLON_ATM,NLAT_ATM)
      REAL SIC  (NLON_ATM,NLAT_ATM)

      REAL GC   (NLON_ATM,NLAT_ATM)

      REAL RES  (NLON_ATM,NLAT_ATM)
      REAL RES_LAKES (NLON_ATM,NLAT_ATM)

      REAL CP
      REAL CPW
      REAL DEP
      REAL DT
      REAL GTFSW
      REAL GTMSI
      REAL DM
      REAL AGT

      REAL HF
      REAL DNI
      REAL DNSW
      REAL SICMIN

      INTEGER ICEMOD
      INTEGER I, J, ILAND

      REAL CDAY              ! Compressed time day     (1, 2, 3 ...   364, 365)

! =====================================================================
     
      DATA      CPW,  DEP,   GTFSW,   GTMSI/ &
            4.09E+3,  50.,  271.20,  273.06/

      DATA        HF,   DNI,   DNSW, SICMIN/ &
             3.33E+5,  913.,  1025.,   45.0/


!     * COMPUTE THE TOTAL HEAT CAPACITY OF AN UPPER LAYER CELL

      CP = DNSW*DEP*CPW

 
!     * CLEAR A WORKSPACE ARRAY FOR TEMPORARY STORAGE OF RESIDUALS

      DO J = 1, NLAT_ATM
         DO I = 1, NLON_ATM
            RES_LAKES(I,J) = 0.0
         END DO
      END DO

!     * ONLY DO LAKE POINTS

      DO ILAND = 1, NLAKES
         I = LAKESI(ILAND)
         J = LAKESJ(ILAND)

        IF (ABS(GC(I,J)) .LT. 0.5) THEN

           AGT = GT(I,J)                                   ! save temperature
           GT(I,J) = GT(I,J) + (BEG(I,J)+RES(I,J))*DT/CP

!     * IF GT IS LESS THAN GTFSW THEN PRODUCE ICE

           IF (ICEMOD .GT. 0) THEN
              IF (GT(I,J) .LT. GTFSW) THEN
                 SIC(I,J) = SIC(I,J)+CP*(GTFSW-GT(I,J))/HF
                 GT(I,J) = GTFSW

!     * IF THE AMOUNT OF ICE IS GREATER THAN THE MINIMUM THEN THE
!     * GROUND COVER IS CHANGED TO THE SEA ICE VALUE (GC=1).

                 IF (SIC(I,J) .GT. SICMIN) THEN
                    GC(I,J) = 1.0
                    WRITE(6,6030) SIC(I,J),I,J,INT(CDAY)
                    WRITE(6,6040) GT(I,J),AGT,BEG(I,J),RES(I,J)
                 END IF
              END IF

!     * IF THE TEMPERATURE IS GREATER THAN THE MELTING TEMPERATURE
!     * OF PURE ICE THEN ANY ICE PRESENT MUST BE MELTED AND THE
!     * SEA TEMPERATURE IS ADJUSTED ACCORDINGLY.

              IF (GT(I,J) .GT. GTMSI) THEN
                 IF (SIC(I,J) .GT. 0.0) THEN
                    DM = CP*(GT(I,J)-GTMSI)/HF
                    IF (DM .LT. SIC(I,J)) THEN
                       SIC(I,J) = SIC(I,J)-DM
                       GT(I,J) = GTMSI
                    ELSE
                       GT(I,J) = GT(I,J)-HF*SIC(I,J)/CP
                       SIC(I,J) = 0.0
                    END IF
                 END IF
              END IF
           ELSE
              IF (GT(I,J) .LT. GTFSW) GT(I,J) = GTFSW
           END IF

        END IF

        RES_LAKES(I,J) = RES(I,J)

      END DO 

!     * COMPUTE THE WRAPAROUND BEFORE RETURNING VALUES TO THE COUPLER

      DO J = 1, NLAT_ATM
         RES_LAKES(NLON_ATM,J) = RES_LAKES(1,J)
         GC(NLON_ATM,J)  = GC(1,J)
         GT(NLON_ATM,J)  = GT(1,J)
         SIC(NLON_ATM,J) = SIC(1,J)
      END DO
         

!---------------------------------------------------------------------

 6030 FORMAT(1H0,F9.4,' KG OF SEA ICE FORMED AT I=',I5,' J=',I5, &
             ' ON DAY',I5)
 6040 FORMAT(1H0,'GT+,GT,BEG,RES',4F9.3)

      END SUBROUTINE LAKES_SUB

end module lakes

