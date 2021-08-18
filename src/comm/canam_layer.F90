module canam_layer_mod

  implicit none; private

  public format_ibuf

  contains

  !> Return a character string containing a formatted version of ibuf(1:8)
  function format_ibuf(ibuf) result(fmt_ibuf)
    integer(kind=8), intent(in) :: ibuf(8)
    character(len=82) :: fmt_ibuf
    character(len=4) :: cckind, ccname
    integer :: idx

    cckind = " "
    if ( ibuf(1).gt.9999 ) then
      !--- Assume ibuf1 represents a 4 character string
      cckind = transfer(ibuf(1),"XXXX")
      !--- Replace any nulls found in cckind with blanks
      do idx=1,len(cckind)
        if ( cckind(idx:idx) .eq. achar(0) ) cckind(idx:idx) = " "
      enddo
    else if ( ibuf(1).ge.0 ) then
      !--- Write the integer value of ibuf1 (up to 4 digits) to cckind
      write(cckind,'(i4)')ibuf(1)
    else
      !--- This could be an error, but carry on anyway
      cckind = " "
    endif

    ccname = " "
    if ( ibuf(3).gt.9999 ) then
      !--- Assume ibuf3 represents a 4 character string
      ccname = transfer(ibuf(3),"XXXX")
      !--- Replace any nulls found in ccname with blanks
      do idx=1,len(ccname)
        if ( ccname(idx:idx) .eq. achar(0) ) ccname(idx:idx) = " "
      enddo
    else if ( ibuf(3).ge.0 ) then
      !--- Write the integer value of ibuf3 (up to 4 digits) to ccname
      write(ccname,'(i4)')ibuf(3)
    else
      !--- This could be an error, but carry on anyway
      ccname = " "
    endif

    fmt_ibuf = " "
    if ( len_trim(cckind) <= 0 .and. len_trim(ccname) <= 0 ) then
      write(fmt_ibuf,'(i10,1x,i10,1x,i10,5i10)')ibuf(1:8)
    else if ( len_trim(cckind) <= 0 ) then
      write(fmt_ibuf,'(i10,1x,i10,1x,6x,a4,5i10)')ibuf(1),ibuf(2),ccname,ibuf(4:8)
    else if ( len_trim(ccname) <= 0 ) then
      write(fmt_ibuf,'(6x,a4,1x,i10,1x,i10,5i10)')cckind,ibuf(2),ibuf(3),ibuf(4:8)
    else
      write(fmt_ibuf,'(6x,a4,1x,i10,1x,6x,a4,5i10)')cckind,ibuf(2),ccname,ibuf(4:8)
    endif
  end function format_ibuf


end module canam_layer_mod