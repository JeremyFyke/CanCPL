#include "CPP_I"
      subroutine ccopen(iu,cccfile,remote,verbose)
        !=====================================================================
        ! Attach a file, named in the string cccfile, to unit iu
        ! If the file is not local attempt an access via system command access
        !
        ! remote is returned as .true. if the "access" was invoked
        ! remote is returned as .false. otherwise
        !
        ! When verbose > 0 some diagnostic info is written to stdout
        !
        ! Larry Solheim   May,2010
        !=====================================================================

        implicit none
        integer :: iu, verbose
        character*(*) :: cccfile
        logical :: remote

        !--- local
        character(512) :: strng
        logical :: exists,found

        remote=.false.
        found=.false.

        !--- Attach the CCCma binary file
        inquire(file=trim(cccfile),exist=exists)
        if (exists) then
          !--- Attach this file to unit iu
          open(iu,file=trim(cccfile),form="unformatted")
          found=.true.
        else
          !--- If this file does not exist, try an access
          strng=' '
          strng="access "//trim(cccfile)//" "//trim(cccfile)
          if (verbose.gt.0) write(6,*)trim(strng)
          call system(trim(strng))
          inquire(file=trim(cccfile),exist=exists)
          if (exists) then
            !--- Attach this file to unit iu
            if (verbose.gt.0) then
              write(6,*)'Attached remote file ',trim(cccfile)
            endif
            open(iu,file=trim(cccfile),form='unformatted')
            remote=.true.
            found=.true.
          endif
        endif
        if (.not.found) then
          write(6,*)'Unable to find CCCma binary file ',trim(cccfile)
          call xit("CCOPEN",-1)
        endif
      end subroutine ccopen
