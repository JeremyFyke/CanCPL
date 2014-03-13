      subroutine get_unique_fname(pfx, fname, wait1, verbose)
c=======================================================================
c Create a file name that begins with the string pfx and is unique in
c the current working directory.
c The file name is returned in the string fname.
c
c If wait1 is true then this subroutine will wait 1 second before
c seeding the random number generator. This will (usually) guarantee
c that a file name that is different than any returned by previous calls
c to get_unique_fname will be returned by the current call.
c Obviously, this will slow things down significantly, but the user may
c want to invoke this if several unique file names are to be generated
c by a single loop, calling get_unique_fname on each iteration.
c
c If verbose is greater than 0 then diagnostic messages will be
c written to stdout.
c
c Larry Solheim ...Dec,2011
c=======================================================================
        character*(*), intent(in)  :: pfx
        character*(*), intent(out) :: fname
        logical, intent(in) :: wait1
        integer, intent(in) :: verbose

        !--- local
        logical :: found, exists
        real :: rnd
        integer :: irnd, idx, sz
        integer, allocatable :: seed(:)

        if (len_trim(pfx).le.0) then
          write(6,*)"get_unique_fname: pfx is empty"
          call xit("GET_UNIQUE_FNAME",-1)
        endif

        found=.false.

        !--- Seed the random number generator
        if (wait1) call system('sleep 1')
        call system_clock( count=idx )
        call random_seed( size=sz )
        allocate( seed(sz) )
        seed = idx
        call random_seed( put=seed )
        deallocate( seed )

        !--- Attempt to find the unique file name
        !--- The file name will usually be found on the first iteration
        !--- Allowing 500 iterations is likely overkill but this number is
        !--- used on the off chance that some edge case will require it
        do idx=1,500
          call random_number(rnd)
          irnd=100000*rnd
          fname=' '
          write(fname,'(a,i6.6)')trim(pfx),irnd
          if (verbose.gt.1) then
            write(6,'(2a)')" get_unique_fname: fname=",trim(fname)
          endif

          !--- If the temporay file already exists then try another name
          inquire(file=trim(fname),exist=exists)
          if (exists) then
            cycle
          else
            found=.true.
            exit
          endif
        enddo

        if (.not.found) then
          !--- Cannot find a file name that does not already exist
          write(6,'(2a)')
     &      ' get_unique_fname: Unable to find a unique file name.'
          call xit("GET_UNIQUE_FNAME",-2)
        endif

      end subroutine get_unique_fname

