! Test runoff spreading for NEMO_ORCA1 coupled to AGCM
!
! NCS, 04/2017
!
! Added Case 4. Global spreading of runoff in subpolar North Atlantic
! D. Yang, Oct/2017
!
! Added Case 5. Global spreading of runoff in western subpolar North Atlantic
! D. Yang, Nov/2017
!
! Added Case 6. Global spreading of runoff in Hudson Bay and adjacent area
! D. Yang, Nov/2017
!
! Added Case 7. Global spreading of runoff north of ~40N
! D. Yang, 10/Nov/2017
!
! Added Case 8. Global spreading of runoff south of ~40N
! D. Yang, 10/Nov/2017
!
! Added Case 9. Global spreading of runoff in subpolar North Pacific
! D. Yang, 22/Nov/2017
!
! Added Case 10. Global spreading of runoff in most of Arctic Ocean
! D. Yang, 22/Nov/2017
!
! Added Case 11. Global spreading of runoff in part of Arctic Ocean, Black and part of Caspian Seas.
! D. Yang, 22/Nov/2017
!
! Added spread_fraction and Case 12. Global spreading of one-half of the runoff north of ~40N
! D. Yang, 15/Dec/2017
!
! Adapt runoff_spreading to eORCA1
! D. Yang, 26/Nov/2024
!
! Adapt runoff_spreading to eORCA025
! D. Yang, 25/Jul/2025


MODULE spreading
    ! Spreads CanAM river runoff to prevent negative salinities in CanNEMO.

    private
    public :: runoff_spreading

    integer, parameter :: dp=8

CONTAINS

  subroutine runoff_spreading(runoff_in, tmask, ocean_areas, runoff_modified)
      !======================================================================
      ! Spreads CanAM river runoff to prevent negative salinities in CanNEMO.
      !
      ! Brute force manual spreading with hard coded cell indices. Global
      ! integral runoff is preserved.
      !
      ! ** NOTE ** Only valid for ORCA1 or eORCA1.
      !
      ! Neil Swart, 04/2017
      !
      !=======================================================================
      IMPLICIT NONE
      REAL(dp), intent (in), DIMENSION(:,:)  :: runoff_in, tmask, ocean_areas
      REAL(dp), intent (out), DIMENSION(:,:) :: runoff_modified
      REAL(dp) glob_runoff_in, glob_runoff_out                                ! Globally integrated input and output runoff
      REAL(dp) :: spr_frac = 1.0_dp                                           ! Spreading fraction
      integer :: imins, imaxs, jmins, jmaxs                                   ! start and end spread source grids
      integer :: imint, imaxt, jmint, jmaxt                                   ! start and end spread target grids
      integer :: iming, imaxg, jming, jmaxg                                   ! start and end global grids

      runoff_modified = runoff_in


      ! Verify this is ORCA1 or eORCA1 grid.
      ! WRITE (6,*) "runoff_in shape = ", SHAPE(runoff_in)

      IF ((SIZE(runoff_in,1) == 362) .AND. (SIZE(runoff_in,2) == 292)) THEN
        ! ### ORCA1 (362X292) ###
        ! Trouble grid-points for runoff
        ! Case 1. ORCA1 Arctic: i=305:313, j=291 - > i=300:304, j=286:291
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/305,313,291,291/), (/300,304,287,291/), spr_frac, runoff_modified)
  
        ! Case 2. ORCA1 Arctic (north fold mirror): i=50:58,, j=291 -> i=59:63, j=287:291
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/50,58,291,291/), (/59,63,287,291/), spr_frac, runoff_modified)
  
        ! Case 3. Global spreading
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/1,362,1,292/), (/1,362,1,292/), runoff_modified)
  
        ! Case 4. Global spreading of runoff in subpolar North Atlantic (north of 39.9278N and 100.5W~20.5E)
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/188,309,207,291/), (/1,362,1,292/), runoff_modified)
  
        ! Case 5. Global spreading of runoff in western subpolar North Atlantic (north of 39.9278N and 100.5W~14.5W)
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/188,274,207,291/), (/1,362,1,292/), runoff_modified)
  
        ! Case 6. Global spreading of runoff in Hudson Bay and adjacent area
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/190,235,213,266/), (/1,362,1,292/), runoff_modified)
  
        ! Case 7. Global spreading of runoff north of ~40N
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/1,362,207,291/), (/1,362,1,292/), runoff_modified)
  
        ! Case 8. Global spreading of runoff south of ~40N
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/1,362,1,206/), (/1,362,1,292/), runoff_modified)
  
        ! Case 9. Global spreading of runoff in subpolar North Pacific
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/33,172,207,245/), (/1,362,1,292/), runoff_modified)
  
        ! Case 10. Global spreading of runoff in most of Arctic Ocean
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/33,172,246,291/), (/1,362,1,292/), runoff_modified)
  
        ! Case 11. Global spreading of runoff in part of Arctic Ocean, Black and part of Caspian Seas
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/310,362,207,291/), (/1,362,1,292/), runoff_modified)
  
        ! Case 12. Global spreading of one-half of the runoff north of ~40N
        !pr_frac = 0.25_dp
        !call weighted_spread(runoff_modified, ocean_areas, tmask, (/1,362,207,291/), (/1,362,1,292/), spr_frac, runoff_modified)
      ELSE IF ((SIZE(runoff_in,1) == 362) .AND. (SIZE(runoff_in,2) == 331)) THEN
        ! ### eORCA1 (362X333): 362X333 is from cpl_define_global_parameters ###
        ! Case 1. Antarctica  spreading of one-half of the runoff south of 60S
        WRITE(6,*) "runoff_spreading on the eORCA1 grid."
        spr_frac = 0.5_dp
        ! spread source and target grids
        imins=2; imaxs=361; jmins=1; jmaxs=96
        imint=2; imaxt=361; jmint=1; jmaxt=96
        ! global valid grid (i.e., excluding the padded grid points)
        iming=2; imaxg=361; jming=1; jmaxg=331
        call weighted_spread(runoff_modified, ocean_areas, tmask, (/imins,imaxs,jmins,jmaxs/), &
          & (/imint,imaxt,jmint,jmaxt/), spr_frac, runoff_modified)
      ELSE IF ((SIZE(runoff_in,1) == 360) .AND. (SIZE(runoff_in,2) == 331)) THEN
        ! ### eORCA1 no olap (360X333): 360X333 is from cpl_define_global_parameters ###
        ! Case 1. Antarctica  spreading of one-half of the runoff south of 60S (jmax?=95 corresponds to nav_lat=-60.76297°S)
        WRITE(6,*) "runoff_spreading on the eORCA1 grid."
        spr_frac = 0.5_dp
        ! spread source and target grids
        imins=1; imaxs=360; jmins=1; jmaxs=95
        imint=1; imaxt=360; jmint=1; jmaxt=95
        ! global valid grid (i.e., excluding the padded grid points)
        iming=1; imaxg=360; jming=1; jmaxg=331
        call weighted_spread(runoff_modified, ocean_areas, tmask, (/imins,imaxs,jmins,jmaxs/), &
          & (/imint,imaxt,jmint,jmaxt/), spr_frac, runoff_modified)
      ELSE IF ((SIZE(runoff_in,1) == 1440) .AND. (SIZE(runoff_in,2) == 1206)) THEN
        ! ### eORCA025 no olap (1440X1206) ###
        ! Case 1. Antarctica  spreading of one-half of the runoff south of 60S (jmax?=379 corresponds to nav_lat=-60.51783°S)
        ! Setting jmax?=379 for eORCA025 aligns north boundary of the T-grid area (or V-grid)
        ! as closely as possible with that in eORCA1, following GS's argument:
        ! gphiv=-60.45625475°S for eORCA025 and gphiv=-60.51783227°S for eORCA1. 
        ! Note that this fine index ajustment has a negligible impact on the model results, 
        ! since the spread runoff is several orders of magnitude smaller than the runoff over the original grid points.
        WRITE(6,*) "runoff_spreading on the eORCA025 grid."
        spr_frac = 0.5_dp
        ! spread source and target grids
        imins=1; imaxs=1440; jmins=1; jmaxs=379
        imint=1; imaxt=1440; jmint=1; jmaxt=379
        ! global valid grid (i.e., excluding the padded grid points)
        iming=1; imaxg=1440; jming=1; jmaxg=1206
        call weighted_spread(runoff_modified, ocean_areas, tmask, (/imins,imaxs,jmins,jmaxs/), &
          & (/imint,imaxt,jmint,jmaxt/), spr_frac, runoff_modified)        
      ELSE
        write(6,*) "runoff_spreading: O_Runoff NOT ORCA1 or eORCA1 or eORCA025 shaped. Exiting"
        STOP 1
      ENDIF
      ! Compute and print the global runoff integrals before and after spreading.
      ! Note that both runoff_in and runoff_modified are masked fields
      glob_runoff_in = SUM(runoff_in(iming:imaxg,jming:jmaxg) * ocean_areas(iming:imaxg,jming:jmaxg))
      glob_runoff_out = SUM(runoff_modified(iming:imaxg,jming:jmaxg) * ocean_areas(iming:imaxg,jming:jmaxg))
      write(6,*)'runoff_spreading: Input runoff (1e9 kg/s) no mask:', glob_runoff_in/1e9_dp
      write(6,*)'runoff_spreading: Out runoff (1e9 kg/s) no mask :', glob_runoff_out/1e9_dp
  end subroutine runoff_spreading

  subroutine weighted_spread(field, areas, mask, sidx, tidx, spr_frac, field_out)
      !
      ! Do a weighted spread, or redistribution, of a field from a source to target
      ! region.
      !
      ! Weights are equivalent to grid-cell areas (that have been masked as appropriate)
      !
      IMPLICIT NONE
      REAL(dp), INTENT(IN), DIMENSION(:,:)   :: field, areas, mask
      REAL(dp), INTENT(OUT), DIMENSION(:,:)  :: field_out
      REAL(dp) :: weights(SIZE(field,1), SIZE(field,2))
      INTEGER, DIMENSION(4)                  :: sidx, tidx  ! Format is:
                                                            ! (imin,imax,jmin,jmax)
      REAL(dp) :: source_integral, spreading_area, target_additive
      REAL(dp) :: spr_frac

      weights = areas * mask
      source_integral = spr_frac * SUM(field(sidx(1):sidx(2), sidx(3):sidx(4))*weights(sidx(1):sidx(2), sidx(3):sidx(4)))
      spreading_area = SUM(weights(tidx(1):tidx(2), tidx(3):tidx(4)))
      target_additive = source_integral / spreading_area
      field_out = field
      ! Remove from the source region
      field_out(sidx(1):sidx(2), sidx(3):sidx(4)) = field_out(sidx(1):sidx(2), sidx(3):sidx(4))  &
      &                                           - spr_frac * field(sidx(1):sidx(2), sidx(3):sidx(4))
      ! Add to the target region
      field_out(tidx(1):tidx(2), tidx(3):tidx(4)) = field_out(tidx(1):tidx(2), tidx(3):tidx(4)) + &
              & target_additive * mask(tidx(1):tidx(2), tidx(3):tidx(4))

  end subroutine

END MODULE spreading
