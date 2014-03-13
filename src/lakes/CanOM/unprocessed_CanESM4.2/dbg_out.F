#include "CPP_I"

#define QUOTEMAC(x) #x
#define QUOTEMACVAL(x) QUOTEMAC(x)

      subroutine dbg_out(msg, caller, line, year, mon)
c***********************************************************************
c Write coupler debugging output to a text file
c***********************************************************************
      implicit none

      character*(*) :: msg, caller
      integer :: line
      integer, optional :: year, mon

      !--- Local
      character(256),save :: runid=' ', fout=' '
      integer, save :: NFDBG = 557
      logical, save :: first_call=.true.

      character(256) :: usr_home, fname
      character(10)  :: curr_date=' ', curr_time=' '

      !--- Set runid
#  ifdef _RUNID_
      !--- The user has supplied a value for _RUNID_
      runid= QUOTEMACVAL(_RUNID_)
#  else
      runid=' '
#  endif

      if (first_call) then
        first_call = .false.

        !--- Determine the output file name
        if ( present(year) .and. present(mon) ) then
          write(fname,'(a,i4.4,a,i2.2)')'dbg_out_cpl_',year,'_m',mon
        else if ( present(year) ) then
          write(fname,'(a,i4.4)')'dbg_out_cpl_',year
        else if (present(mon) ) then
          write(fname,'(a,i2.2)')'dbg_out_cpl_m',mon
        else
          fname='dbg_out_cpl'
        endif
        if (len_trim(runid).gt.0) then
          fname=trim(fname)//'_'//trim(adjustl(runid))
        endif

        usr_home=' '
        call getenv('HOME', usr_home)
        if (len_trim(usr_home).gt.0) then
          !--- If we can get the value of the environment variable HOME
          !--- then create the debug output file relative to the
          !--- invoking users home dir
          fout=trim(adjustl(usr_home))//'/tmp/'//trim(adjustl(fname))
        else
          !--- Otherwise the debug output file goes into the cwd
          fout=trim(adjustl(fname))
        endif

        !--- Create the output file, overwriting any existing file
        open(NFDBG,file=trim(fout),form='formatted',position='REWIND')
        call date_and_time(curr_date, curr_time)
        write(NFDBG,'(4a)')" DATE: ",curr_date,"   TIME: ",curr_time
        close(NFDBG)

      endif

      open(NFDBG,file=trim(fout),form='formatted',position='APPEND')
      if (len_trim(msg).gt.0) then
        write(NFDBG,'(2a,i6,1x,a)')trim(caller),':',line,trim(msg)
      else
        write(NFDBG,'(2a,i6)')trim(caller),':',line
      endif
      close(NFDBG)

      end

