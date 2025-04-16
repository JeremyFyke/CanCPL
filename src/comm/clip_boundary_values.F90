!> Includes routines that are used to 'clip' physical quantities which might arise due to numerical artifacts or
!! inconsistent physical assumptions
module clip_boundary_values

  implicit none; private

  public :: time_interp_gt_sic_sicn
  public :: apply_clipping_gt_sic_sicn

  logical :: roundoff_safe_interp = .false.
contains

!> Linearly interpolate ground temperature, sea-ice mass, and sea-ice concentration
subroutine time_interp_gt_sic_sicn(gtrow, gtrol, gtrom, sicrow, sicrol, sicrom, sicnrow, sicnrol, sicnrom, flnd, &
  mday, delt, gmt, iday, ilg, il1, il2)
  real, dimension(ilg), intent(inout) :: gtrow    !< Ground temperature at current timestep.
  real, dimension(ilg), intent(in   ) :: gtrol    !< Ground temperature at next physics time.
  real, dimension(ilg), intent(in   ) :: gtrom    !< Ground temperature at previous physics time.
  real, dimension(ilg), intent(inout) :: sicrow   !< Sea-ice mass at current timestep
  real, dimension(ilg), intent(in   ) :: sicrol   !< Sea-ice mass at next physics time
  real, dimension(ilg), intent(in   ) :: sicrom   !< Sea-ice mass at previous physics time.
  real, dimension(ilg), intent(inout) :: sicnrow  !< Sea-ice concentration for current timestep
  real, dimension(ilg), intent(in   ) :: sicnrol  !< Sea-ice concentration at next physics time.
  real, dimension(ilg), intent(in   ) :: sicnrom  !< Sea-ice concentration at previous physics time
  real, dimension(ilg), intent(in   ) :: flnd     !< Fractional land mask
  integer,              intent(in   ) :: mday     !< Date of next mid-month physics.
  real,                 intent(in   ) :: delt     !< Model timestep in seconds.
  real,                 intent(in   ) :: gmt      !< Number of seconds in current day.
  integer,              intent(in   ) :: iday     !< Current julian day.
  integer,              intent(in   ) :: ilg      !< size of longitude slice.
  integer,              intent(in   ) :: il1      !< start of longitude slice.
  integer,              intent(in   ) :: il2      !< end of longitude slice.

  integer :: i, m, n, mm1, mdaym
  real :: dt1, dt2, dt3, day

  integer, parameter :: mmd(12) = (/ 16, 46, 75,106,136,167,197,228,259,289,320,350 /)

  m = 0
  do n = 1,12
   if (mday == mmd(n)) m = n
  enddo

  if (m == 0) stop 'Month of day does not match the specified middle of month'

  mm1 = m-1
  if (mm1 == 0) mm1=12
  mdaym = mmd(mm1)

  ! Compute the time differences.
  day = real(iday)+(gmt+delt)/86400.0
  dt1 = day-real(mdaym)
  dt2 = real(mday)-day
  dt3 = real(mday-mdaym)
  if (dt1 < 0.0) dt1 = dt1 + 365.0
  if (dt2 < 0.0) dt2 = dt2 + 365.0
  if (dt3 < 0.0) dt3 = dt3 + 365.0

  do i = il1,il2
    if (flnd(i) == 1.0) then
      sicnrow(i) = 0.
      sicrow(i)  = 0.
    else
      gtrow(i)   = gtrom(i)   + (gtrol(i)-gtrom(i))*dt1/dt3
      sicnrow(i) = sicnrom(i) + (sicnrol(i)-sicnrom(i))*dt1/dt3
      sicrow(i)  = sicrom(i)  + (sicrol(i)-sicrom(i))*dt1/dt3
    endif
  enddo

end subroutine time_interp_gt_sic_sicn

!> Limit the values of ground temperature, sea-ice mass, and sea-ice concentration
subroutine apply_clipping_gt_sic_sicn(gtrow, gtano, sicrow, sicnrow, flnd, ilg, il1, il2, sic_min, t_freeze)
  real, dimension(ilg), intent(inout) :: gtrow    !< Ground temperature at previous timestep.
  real, dimension(ilg), intent(in   ) :: gtano    !< Anomaly added onto the ground temperatures
  real, dimension(ilg), intent(inout) :: sicrow   !< Sea-ice mass for previous timestep
  real, dimension(ilg), intent(inout) :: sicnrow  !< Sea-ice concentration for previous timestep
  real, dimension(ilg), intent(in   ) :: flnd     !< Fractional land mask
  integer,              intent(in   ) :: ilg      !< size of longitude slice.
  integer,              intent(in   ) :: il1      !< start of longitude slice.
  integer,              intent(in   ) :: il2      !< end of longitude slice.
  real, optional,       intent(in   ) :: sic_min  !< Minimum of sea-ice mass above which a
                                                  !! point is considered to be ice-covered (default: 45 kg)
  real, optional,       intent(in   ) :: t_freeze !< Freezing point of seawater (default: 271.2 Kelvin)

  real :: t_freeze_local
  real :: sic_min_local
  integer :: i

  t_freeze_local = 271.2
  if (present(t_freeze)) t_freeze_local = t_freeze
  sic_min_local  = 45.0
  if (present(sic_min)) sic_min_local = sic_min

  do i = il1,il2
    ! Case 1: over land (note: force sea-ice concentrations to zero)
    if (flnd(i) == 1.0) then
      sicnrow(i) = 0.
      sicrow(i)  = 0.
    else
      ! Clip at freezing point and add anomaly
      gtrow(i) = max(gtrow(i), t_freeze_local) + gtano(i)

      ! convert input SICi(kg/m2 over seaice) to SICio (kg/m2 over seaice+water)
      sicrow(i) = sicrow(i)*sicnrow(i)

      ! clip at (0...1)
      sicnrow(i) = max(0., min(sicnrow(i),1.))

      ! Restrict from below when sicn>0.15
      if(sicnrow(i) > 0.15) then
        sicrow(i) = max(sicrow(i), sic_min)
      else ! Define sic when sicn<=0.15
        sicrow(i) = (sic_min/0.15)*sicnrow(i)
      endif
    endif
  enddo

end subroutine apply_clipping_gt_sic_sicn

end module clip_boundary_values
