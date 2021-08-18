module calendar_mod

use ESMF, only : ESMF_KIND_I

implicit none; private

integer, parameter :: nmonths = 12

!> Define all elements associated with a no-leap year, 365-day calendar
type, public :: noleap_calendar

  character(len=255) :: type = 'noleap' !< The type of calendar, i.e. Julian, Gregorian, no leap

  integer :: seconds_per_minute = 60 !< The number of seconds in a minute
  integer :: seconds_per_hour   = 60*60 !< The number of seconds in an hour
  integer :: seconds_per_day    = 60*60*24   !< The number of seconds in a day
  integer :: seconds_per_year   = 60*60*24*365   !< The number of seconds in a day


  !   JAN   FEB   MAR   APR   MAY   JUN   JUL   AUG   SEP   OCT   NOV   DEC
  !> Yearday corresponding ot the start of the month
  integer(kind=8), dimension(nmonths) :: som_day = &
    [ 0,    31,   59,   90,   120,  151,  181,  212,  243,  273,  304,  334 ]

  !> Yearday associated with the end of the month
  integer(kind=8), dimension(nmonths) :: eom_day = &
    [ 31,   59,   90,   120,  151,  181,  212,  243,  273,  304,  334,  365 ]

  !> Number of days in each month
  integer(kind=8), dimension(nmonths) :: days_in_month = &
    [ 31,   28,   31,   30,   31,   30,   31,   31,   30,   31,   30,   31  ]

  contains

  procedure :: secs2ymd

end type noleap_calendar

contains

!> Determine year, mon, day, hour, min, sec from total seconds assuming a 365 day calander
subroutine secs2ymd(self, secs, year, mon, day, hour, min, sec)

    class(noleap_calendar),    intent(in   ) :: self !< The calendar type
    integer(kind=8),           intent(in   ) :: secs !< Number of total seconds
    integer(kind=ESMF_KIND_I), intent(  out) :: year !< Corresponding year
    integer(kind=ESMF_KIND_I), intent(  out) :: mon  !< Corresponding month
    integer(kind=ESMF_KIND_I), intent(  out) :: day  !< Corresponding day
    integer(kind=ESMF_KIND_I), intent(  out) :: hour !< Corresponding hour
    integer(kind=ESMF_KIND_I), intent(  out) :: min  !< Corresponding minute
    integer(kind=ESMF_KIND_I), intent(  out) :: sec  !< Corresponding second

    !--- Local
    integer(kind=8) :: dt, doy, part_secs
    integer :: idx

    year = secs/self%seconds_per_year

    !--- Set part_secs to the number of seconds in the last partial year
    part_secs = mod(secs, self%seconds_per_year)

    !--- current day of the year, as int
    doy = 1 + part_secs/self%seconds_per_day

    mon=0
    do idx=1,12
      if (doy<=self%eom_day(idx)) then
        mon=idx
        exit
      endif
    enddo
    if (mon<1 .or. mon>12) then
      write(6,'(a)')'secs2ymd: Unable to determine month.'
      call xit("secs2ymd",-1)
    endif

    !--- Determine day of the current month as int
    day = doy - self%som_day(mon)

    !--- Set dt to the number of seconds in the last partial day
    !--- and the determine partial H,M,S for this day
    dt = mod(part_secs, self%seconds_per_day)
    hour = dt/self%seconds_per_hour
    min  = (dt - hour*self%seconds_per_hour)/self%seconds_per_minute
    sec  = dt - hour*self%seconds_per_hour - min*self%seconds_per_minute

end subroutine secs2ymd


end module calendar_mod