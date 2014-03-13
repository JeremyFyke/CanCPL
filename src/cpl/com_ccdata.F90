module com_ccdata
  !-----------------------------------------------------------------------------
  !--- Define a container and some associated procedures to store and retrieve
  !--- CCCma logical data records
  !---
  !--- Larry Solheim ...Mar,2014
  !-----------------------------------------------------------------------------

  implicit none

  private

  public :: ccdata, nccdata, max_ccdata

  public :: store_ccdata
  public :: retrieve_ccdata
  public :: init_ccdata
  public :: find_in_ccdata
  public :: print_ccdata

  !--- Define a derived type to hold a CCCma logical record.
  !--- These records consist of an 8 word integer label
  !--- together with a real array containing data
  type ccdata_t
    !--- length of the real data record
    integer :: ndata = 0

    !--- 8 word integer label
    integer, dimension(:), pointer :: ibuf => null()

    !--- data record as real
    real, dimension(:), pointer    :: data => null()
  end type ccdata_t

  !--- Define a container to hold an array of ccdata_t pointers
  type ccdata_array_t
    !--- A string to identify this record (typically ibuf3 but could be anything)
    character(len=32)  :: name = " "

    !--- A string to identify the horizontal grid associated with this record
    character(len=32)  :: grid = " "

    !--- A pointer to the ccdata record
    type(ccdata_t), pointer :: rec => null()
  end type ccdata_array_t

  !--- Maximum number of ccdata records that can be held in memory
  integer, parameter :: max_ccdata = 5000

  !--- An array of ccdata records to hold 
  type(ccdata_array_t), save, dimension(max_ccdata) :: ccdata

  !--- The current number of allocated elements in ccdata
  integer, save :: nccdata = 0

!=============================================================================
  contains
!=============================================================================

  !-----------------------------------------------------------------------------
  !--- Procedure to store CCCma logical records (ibuf+data) in ccdata
  !-----------------------------------------------------------------------------
  subroutine store_ccdata(name, grid, ibuf, data, match, noise)

    implicit none

    !--- The name associated with this record
    character(*), intent(in) :: name

    !--- The grid associated with this record
    character(*), intent(in) :: grid

    !--- The 8 word integer label to strore in this record
    integer, dimension(:), intent(in) :: ibuf

    !--- The real data array to strore in this record
    real,    dimension(:), intent(in) :: data

    !--- match is a space separated string of words to indicate what to match
    !--- when looking for exsiting records similar to the input record
    character(*), intent(in), optional :: match

    !--- noise will control the level of output written to stdout
    integer, intent(in), optional :: noise

    !--- local
    integer :: idx, nwrds, nlist, level
    integer(kind=8) :: time
    logical :: match_level, match_time
    integer :: verbose
    character(len=16) :: list(10)
    character(len=64) :: strng

    if ( present(noise) ) then
      verbose = noise
    else
      verbose = 0
    endif

    time  = ibuf(2)
    level = ibuf(4)
    if ( present(match) ) then
      !--- Split match into a list of sub strings separated by spaces
      !--- Significant sub strings are "level" and "time" (case insensitive)
      !--- Any other sub strings will be ignored
      call split_on_delim(list,nlist,match," ")
      match_time  = .false.
      match_level = .false.
      if ( nlist>0 ) then
       do idx=1,nlist
          !--- Convert this sub string to upper case and test for matches
          strng = " "
          strng = upperc( list(idx) )
          if ( trim(adjustl(strng)) .eq. "TIME" )  match_time  = .true.
          if ( trim(adjustl(strng)) .eq. "LEVEL" ) match_level = .true.
        enddo
      endif
      if ( match_time .and. match_level ) then
        !--- Match name, grid and both level and time
        idx = find_in_ccdata(name=name, grid=grid, level=level, time=time)
      else if ( match_level ) then
        !--- Match name, grid and level
        idx = find_in_ccdata(name=name, grid=grid, level=level)
      else if ( match_time ) then
        !--- Match name, grid and time
        idx = find_in_ccdata(name=name, grid=grid, time=time)
      else
        !--- Match only name and grid
        idx = find_in_ccdata(name=name, grid=grid)
      endif
    else
      !--- Match name, grid, level and time
      idx = find_in_ccdata(name=name, grid=grid, level=level, time=time)
    endif

    if ( verbose > 0 ) then
      write(6,'(2a,T32,2a,T45,a,i8,a,i10)') &
        '   store_ccdata: name=',trim(name), &
        ' grid=',trim(grid),'  level=',level,'  time=',time
    endif

    if ( idx == 0 ) then
      !--- This field on this grid has not been seen before, initialize it
      nccdata = nccdata + 1
      if ( nccdata > max_ccdata ) then
        write(6,'(a)')'store_ccdata: Exceeded maximum size of ccdata array.'
        call xit("STORE_CCDATA",-1)
      endif
      if ( .not. init_ccdata( ccdata(nccdata)%rec, ibuf, data ) ) then
        write(6,'(4a)')'store_ccdata: Unable to initialize  name=', &
            trim(name),'  grid=',trim(grid)
        call xit("STORE_CCDATA",-2)
      endif
      !--- Define name and grid from input values
      ccdata(nccdata)%name = trim(name)
      ccdata(nccdata)%grid = trim(grid)

      if (verbose > 1) then
        call print_ccdata(name=name, grid=grid)
      endif

    else
      !--- Simply assign the input ibuf and data arrays to the existing record
      !--- If the input data array is larger than the internal data record then
      !--- the internal record will be populated with as many words from the input
      !--- array as will fit.
      !--- If the input data array is smaller than the internal data record then
      !--- the job will abort.
      nwrds = ccdata(idx)%rec%ndata
      if ( nwrds > size(data) ) then
        write(6,'(a)')'store_ccdata: Input data array is to small.'
        write(6,'(a,i10)')'store_ccdata:     input size = ',size(data)
        write(6,'(a,i10)')'store_ccdata:  expected size = ',nwrds
        call xit("STORE_CCDATA",-3)
      endif
      ccdata(idx)%rec%ibuf(1:8)     = ibuf(1:8)
      ccdata(idx)%rec%data(1:nwrds) = data(1:nwrds)
    endif

  end subroutine store_ccdata

  !-----------------------------------------------------------------------------
  !--- Procedure to retreive CCCma logical records (ibuf+data) from ccdata
  !-----------------------------------------------------------------------------
  subroutine retrieve_ccdata(name, grid, ibuf, data, level, time, noise)

    implicit none

    character(*), intent(in) :: name
    character(*), intent(in) :: grid
    integer, dimension(:), intent(out) :: ibuf
    real,    dimension(:), intent(out) :: data
    integer, intent(in), optional  :: level
    integer(kind=8), intent(in), optional  :: time

    !--- noise will control the level of output written to stdout
    integer, intent(in), optional :: noise

    !--- local
    integer :: idx, nwrds
    integer :: verbose

    verbose = 0
    if ( present(noise) ) then
      verbose = noise
    endif

    if ( present(level) .and. present(time) ) then
      !--- Retrieve the field at a specific level and time
      idx = find_in_ccdata(name=name, grid=grid, level=level, time=time)
    else if ( present(level) ) then
      !--- Retrieve the field at a specific level
      idx = find_in_ccdata(name=name, grid=grid, level=level)
    else if ( present(time) ) then
      !--- Retrieve the field at a specific time
      idx = find_in_ccdata(name=name, grid=grid, time=time)
    else
      !--- Retrieve the first field that matches name and grid
      idx = find_in_ccdata(name=name, grid=grid)
    endif

    if ( idx == 0 ) then
      !--- There is no internal record for this field on this grid
      if ( present(level) ) then
        write(6,'(5a,i6)')'retrieve_ccdata: No record found for name = ', &
            trim(name),'  grid = ',trim(grid),'  level = ',level
      else
        write(6,'(4a)')'retrieve_ccdata: No record found for name = ', &
            trim(name),'  grid = ',trim(grid)
      endif
      call xit("RETRIEVE_CCDATA",-2)
    endif

    if ( verbose > 0 ) then
      write(6,'(2a,T32,2a,T45,a,i8,a,i10)') &
        'retrieve_ccdata: name=',trim(name), &
        ' grid=',trim(grid),'  level=',ccdata(idx)%rec%ibuf(4), &
        '  time=',ccdata(idx)%rec%ibuf(2)
    endif

    !--- Assign the input ibuf and data arrays from an existing internal record
    !--- If the input data array is larger than the internal data record then
    !--- the input array will be populated with as many words from the internal
    !--- data record as will fit.
    !--- If the input data array is smaller than the internal data record then
    !--- the job will abort.
    nwrds = ccdata(idx)%rec%ndata
    if ( nwrds > size(data) ) then
      write(6,'(a)')'retrieve_ccdata: Input data array is to small.'
      write(6,'(a,i10)')'retrieve_ccdata:     input size = ',size(data)
      write(6,'(a,i10)')'retrieve_ccdata:  expected size = ',nwrds
      call xit("RETRIEVE_CCDATA",-3)
    endif
    ibuf(1:8)     = ccdata(idx)%rec%ibuf(1:8)
    data(1:nwrds) = ccdata(idx)%rec%data(1:nwrds)

  end subroutine retrieve_ccdata

  !-----------------------------------------------------------------------------
  !--- Initialize a ccdata_t record
  !-----------------------------------------------------------------------------
  function init_ccdata(self, ibuf, data) result(initialized)

    implicit none

    type (ccdata_t), pointer :: self
    integer, dimension(:), intent(in) :: ibuf
    real, dimension(:), intent(in), optional :: data
    logical :: initialized

    initialized = .false.

    if ( associated(self) ) then
      write(6,'(a)')'INIT_CCDATA: Attempting to initialize an existing node'
      call xit("INIT_CCDATA",-1)
    endif

    if ( size(ibuf) .lt. 8 ) then
      !--- ibuf must be at least 8 words long
      write(6,'(a,i8)') &
        'init_ccdata: ibuf must be at least 8 words long. current size=',size(ibuf)
      call xit("INIT_CCDATA",-2)
    endif

    !--- Allocate space for this record
    allocate(self)

    !--- Zero data size
    self%ndata = 0

    !--- Assign the user supplied integer label
    allocate( self%ibuf(8) )
    self%ibuf(1:8) = ibuf(1:8)

    !--- The data record is optional
    if ( present(data) ) then
      !--- Assign the data record
      !--- Use ibuf to determine record length
      self%ndata = ibuf(5)*ibuf(6)
      if ( transfer(ibuf(1),"XXXX") .eq. "SPEC" ) then
        !--- Spectral records use double the space
        self%ndata = 2*self%ndata
      endif
      if (self%ndata .eq. 0) then
        !--- In the case that one or both of ibuf(5) or ibuf(6)
        !--- are zero use the input record length for ndata
        self%ndata = size(data)
      endif
      if ( self%ndata .gt. size(data) ) then
        write(6,'(a)')'INIT_CCDATA: Invalid data record length.'
        write(6,'(2(a,i8))')'  ndata = ',self%ndata,' input record length = ',size(data)
        call xit("INIT_CCDATA",-3)
      endif
      allocate( self%data(self%ndata) )
      !--- Pad data with zeros and assign from user input data
      self%data = 0.0
      self%data = data(1:self%ndata)
    else
      nullify( self%data )
      self%ndata  = 0
    endif

    initialized = .true.

  end function init_ccdata

  !-----------------------------------------------------------------------------
  !--- Given a name and optionally grid, level or time, find the first element
  !--- in ccdata that matches these input parameters if matches is not present
  !--- or find all matches if matches is present
  !-----------------------------------------------------------------------------
  function find_in_ccdata(name, grid, level, time, matches) result(idx)

    implicit none

    character(*),           intent(in)              :: name
    character(*),           intent(in),  optional  :: grid
    integer,                intent(in),  optional  :: level
    integer(kind=8),        intent(in),  optional  :: time
    integer, dimension(:), intent(out), optional  :: matches
    integer :: idx

    !--- Local
    integer :: curr_idx
    integer :: max_matches, nmatches
    logical :: name_ok, grid_ok, level_ok, time_ok

    !--- A return value of idx = 0 means the record was not found
    idx = 0

    if ( len_trim(name) <= 0 ) then
      write(6,'(a)')'find_in_ccdata: User input string name is blank.'
      call xit("FIND_IN_CCDATA",-1)
    endif

    if ( present(grid) ) then
      if ( len_trim(grid) <= 0 ) then
        write(6,'(a)')'find_in_ccdata: User input string grid is blank.'
        call xit("FIND_IN_CCDATA",-2)
      endif
    endif

    if ( present(matches) ) then
      !--- Add all matches found in ccdata to the user supplied matches array
      max_matches = size(matches)
      nmatches = 0
      matches(:) = 0
    endif

    !--- nccdata is the current number of allocated members in ccdata
    if (nccdata == 0) return

    !--- Loop over elements in ccdata looking for a match
    !--- The first match is returned unless matches is present,
    !--- in which case all matches are returned in matches
    do curr_idx=1,nccdata

      if ( trim(adjustl(name)) .eq. "ANYTHING" ) then
        !--- allow name to match any record when the value is "ANYTHING"
        name_ok = .true.
      else
        !--- Check if the user supplied value matches the current value
        name_ok = trim(adjustl(name)) .eq. trim(adjustl(ccdata(curr_idx)%name))
      endif

      if ( present(grid) ) then
        !--- Check if the user supplied value matches the current value
        grid_ok = trim(adjustl(grid)) .eq. trim(adjustl(ccdata(curr_idx)%grid))
      else
        !--- If not present then let grid match any record
        grid_ok = .true.
      endif

      if ( present(level) ) then
        !--- Check if the user supplied value matches the current value of ibuf4
        level_ok = level .eq. ccdata(curr_idx)%rec%ibuf(4)
      else
        !--- If not present then let level match any record
        level_ok = .true.
      endif

      if ( present(time) ) then
        !--- Check if the user supplied value matches the current value of ibuf2
        time_ok = time .eq. ccdata(curr_idx)%rec%ibuf(2)
      else
        !--- If not present then let time match any record
        time_ok = .true.
      endif

      if ( name_ok .and. grid_ok .and. level_ok .and. time_ok ) then
        !--- This is a match
        if ( present(matches) ) then
          !--- Add this match to the matches array and continue looking for more matches
          nmatches = nmatches+1
          if (nmatches > max_matches) then
            write(6,'(a)')'find_in_ccdata: matches was supplied but is too small to hold all matches.'
            write(6,'(a,i8)')'find_in_ccdata: Size of input matches is ',max_matches
            call xit("FIND_IN_CCDATA",-2)
          endif
          matches(nmatches) = curr_idx
        else
          !--- Simply define idx and exit the loop
          idx = curr_idx
          exit
        endif
      endif

    enddo

    if ( present(matches) ) then
      !--- Set the function return value to the number of matches found
      idx = nmatches
    endif

  end function find_in_ccdata

  !-----------------------------------------------------------------------------
  !--- Print elements from ccdata according to user supplied constraints
  !-----------------------------------------------------------------------------
  subroutine print_ccdata(name, grid, level, time, noise)

    implicit none

    !--- The criteria used to determine a match, all parameters are optional
    !--- When no parameters are present then every elemnt in ccdata is used
    character(*),    intent(in), optional  :: name
    character(*),    intent(in), optional  :: grid
    integer,         intent(in), optional  :: level
    integer(kind=8), intent(in), optional  :: time

    !--- noise will control the level of output written to stdout
    integer, intent(in), optional :: noise

    !--- local
    integer :: nmatch, match, idx
    integer :: matches(max_ccdata)
    integer :: verbose
    character(len=64) :: clist

    verbose = 1
    if ( present(noise) ) then
      verbose = noise
    endif

    nmatch = 0
    clist = " "

    if ( present(name) .and. present(grid) .and. present(level) .and. present(time) ) then
      !--- Match name, grid, level and time
      nmatch = find_in_ccdata(name=name, grid=grid, level=level, time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(5a,i8,a,i10)') &
        "name=",trim(adjustl(name)),"  grid=",trim(adjustl(grid)), &
        "  level=",level,"  time=",time

    else if ( present(name) .and. present(grid) .and. present(level) ) then
      !--- Match name, grid and level
      nmatch = find_in_ccdata(name=name, grid=grid, level=level, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(5a,i8)') &
        "name=",trim(adjustl(name)),"  grid=",trim(adjustl(grid)),"  level=",level

    else if ( present(name) .and. present(grid) .and. present(time) ) then
      !--- Match name, grid and time
      nmatch = find_in_ccdata(name=name, grid=grid, time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(5a,i10)') &
        "name=",trim(adjustl(name)),"  grid=",trim(adjustl(grid)),"  time=",time

    else if ( present(name) .and. present(level) .and. present(time) ) then
      !--- Match name, level and time
      nmatch = find_in_ccdata(name=name, level=level, time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(3a,i8,a,i10)') &
        "name=",trim(adjustl(name)),"  level=",level,"  time=",time

    else if ( present(grid) .and. present(level) .and. present(time) ) then
      !--- Match grid, level and time
      nmatch = find_in_ccdata(name="ANYTHING", grid=grid, level=level, time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(3a,i8,a,i10)') &
        "grid=",trim(adjustl(grid)),"  level=",level,"  time=",time

    else if ( present(name) .and. present(grid) ) then
      !--- Match name and grid
      nmatch = find_in_ccdata(name=name, grid=grid, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(4a)')"name=",trim(adjustl(name)),"  grid=",trim(adjustl(grid))

    else if ( present(name) .and. present(level) ) then
      !--- Match name and level
      nmatch = find_in_ccdata(name=name, level=level, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(3a,i8)')"name=",trim(adjustl(name)),"  level=",level

    else if ( present(name) .and. present(time) ) then
      !--- Match name and time
      nmatch = find_in_ccdata(name=name, time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(3a,i10)')"name=",trim(adjustl(name)),"  time=",time

    else if ( present(grid) .and. present(level) ) then
      !--- Match grid and level
      nmatch = find_in_ccdata(name="ANYTHING", grid=grid, level=level, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(3a,i8)')"grid=",trim(adjustl(grid)),"  level=",level

    else if ( present(grid) .and. present(time) ) then
      !--- Match grid and time
      nmatch = find_in_ccdata(name="ANYTHING", grid=grid, time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(3a,i10)')"  grid=",trim(adjustl(grid)),"  time=",time

    else if ( present(level) .and. present(time) ) then
      !--- Match level and time
      nmatch = find_in_ccdata(name="ANYTHING", level=level, time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(a,i8,a,i10)')"level=",level,"  time=",time

    else if ( present(name) ) then
      !--- Match name
      nmatch = find_in_ccdata(name=name, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(2a)')"name=",trim(adjustl(name))

    else if ( present(grid) ) then
      !--- Match grid
      nmatch = find_in_ccdata(name="ANYTHING", grid=grid, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(2a)')"grid=",trim(adjustl(grid))

    else if ( present(level) ) then
      !--- Match level
      nmatch = find_in_ccdata(name="ANYTHING", level=level, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(a,i8)')"level=",level

    else if ( present(time) ) then
      !--- Match time
      nmatch = find_in_ccdata(name="ANYTHING", time=time, matches=matches)

      !--- Define a string to use in diagnostic/error messages written to stdout
      write(clist,'(a,i10)')"time=",time

    else
      !--- Print all records in ccdata
      nmatch = find_in_ccdata(name="ANYTHING", matches=matches)

    endif

    if (nmatch > 0) then
      do match=1,nmatch
        idx = matches(match)
        write(6,'(i6,4a,a,i6)')idx,'  name = ',trim(adjustl(ccdata(idx)%name)), &
          '    grid = ',trim(adjustl(ccdata(idx)%grid)), &
          '    ndata = ',ccdata(idx)%rec%ndata
        write(6,'(i6,a,a4,1x,i10,1x,a4,1x,5i8)')idx,'  ibuf = ',ccdata(idx)%rec%ibuf(1:8)
        if ( verbose > 1 ) then
          if ( associated(ccdata(idx)%rec%data) ) then
            write(6,'(i6,a,1p5g12.4)')idx,'  data(1:5) = ',ccdata(idx)%rec%data(1:5)
          endif
        endif
        write(6,*)
      enddo
    else
      if ( len_trim(clist).gt.0 ) then
        !--- The criteria identified in clist failed to return any matches
        write(6,'(2a)')"print_ccdata: No match for ",trim(clist)
      else
        !--- The "match anything" option returned nothing ...ccdata is empty
        write(6,'(2a)')"print_ccdata: No records in ccdata."
      endif
    endif

  end subroutine print_ccdata

  !-----------------------------------------------------------------------------
  !--- Convert all upper case A-Z characters in the input string to lower case
  !-----------------------------------------------------------------------------
  function lowerc(strng) result(lc)
    character(*), intent(in) :: strng
    character( len=1024 ) :: lc
    integer :: idx, ich

    if ( len_trim(strng) > 1024 ) then
      write(6,*)'lowerc: Input string to long.'
      call xit("lowerc",-1)
    endif

    lc = " "
    lc = trim(strng)

    do idx=1,len_trim(strng)
      ich = iachar( lc(idx:idx) )
      if ( ich > 64 .and. ich < 91 ) then
        !--- This is an upper case character
        !--- Convert it to lower case
        lc(idx:idx) = achar( ich+32 )
      endif
    enddo
  end function lowerc

  !-----------------------------------------------------------------------------
  !--- Convert all lower case a-z characters in the input string to upper case
  !-----------------------------------------------------------------------------
  function upperc(strng) result(uc)
    character(*), intent(in) :: strng
    character( len=1024 ) :: uc
    integer :: idx, ich

    if ( len_trim(strng) > 1024 ) then
      write(6,*)'lowerc: Input string to long.'
      call xit("lowerc",-1)
    endif

    uc = " "
    uc = trim(strng)

    do idx=1,len_trim(strng)
      ich = iachar( uc(idx:idx) )
      if ( ich > 96 .and. ich < 123 ) then
        !--- This is a lower case character
        !--- Convert it to upper case
        uc(idx:idx) = achar( ich-32 )
      endif
    enddo
  end function upperc

  !-----------------------------------------------------------------------------
  !--- Split a string into a list of sub-strings
  !--- Sub-strings are delimited by the single character in delim1
  !--- Leading and trailing whitespace is ignored around each sub-string
  !--- Using a space as the delimiter is allowed.
  !--- Multiple adjacent delimiters are treated as a single delimiter
  !--- Copied from nccrip::strings.F90
  !--- Larry Solheim, Aug 2012
  !-----------------------------------------------------------------------------
  subroutine split_on_delim(list,nlist,strng_in,delim1)

    implicit none

    character(*) :: list(:)
    integer :: nlist
    character(*) :: strng_in, delim1

    !--- local
    character(len=1024) :: strng
    character(len=1) :: delim
    integer :: idx1, idx2, idx3
    logical :: ok

    !--- Only the first character from delim1 is used
    delim = delim1(1:1)

    if (len_trim(list(1)) .gt. len(strng)) then
      write(6,*)"split_on_delim: Input list char length exceeds maximum ",len(strng)
      call abort
    endif

    if (len_trim(strng_in) .gt. len(strng)) then
      write(6,*)"split_on_delim: Input string char length exceeds maximum ",len(strng)
      call abort
    endif

    !--- Break the input string into fields separated by delim
    nlist=0
    strng=" "
    strng=trim(adjustl(strng_in))
    idx3=len(strng)
    ok = .true.
    do while (ok)
      idx1 = index(strng,delim)
      if (delim.eq." " .and. len_trim(strng).le.0) exit
      if (idx1.eq.1) then
        !--- "delim" is the first char in strng
        !--- The string either starts with "delim" or there are
        !--- adjacent "delim"s in it
        !--- Ignore these empty list elements
        strng = adjustl(strng(idx1+1:idx3))
        cycle
      else if (idx1.gt.1) then
        !--- Add this field to the list of fields
        nlist=nlist+1
        list(nlist) = " "
        list(nlist) = trim(adjustl(strng(1:idx1-1)))
        strng = adjustl(strng(idx1+1:idx3))
      else
        if (len_trim(strng).gt.0) then
          !--- Add the last field to the list of fields
          nlist=nlist+1
          list(nlist) = " "
          list(nlist) = trim(adjustl(strng))
        endif
        !--- There are no more fields
        exit
      endif
    enddo

  end subroutine split_on_delim

end module com_ccdata
