      subroutine cc_access(local_file,rem_file,clobber,
     &                     missing_ok,verbose)
        !=====================================================================
        ! Access the file named in the string rem_file and save it to the
        ! current working directory named as local_file
        !
        ! If clobber is true then overwrite any existing local file of the same name
        !
        ! If missing_ok is true then do not abort when the access fails.
        ! The access normally fails because the remote file does not exist so
        ! setting missing_ok=.true. usually means ignore any missing remote files.
        !
        ! When verbose > 0 some diagnostic info is written to stdout
        !
        ! Larry Solheim   Nov,2011
        !=====================================================================

        implicit none

        character*(*) :: local_file, rem_file
        logical, intent(in) :: clobber, missing_ok
        integer, intent(in) :: verbose

        !--- local
        character(512) :: strng
        logical :: exists
c.......................................................................

        if (verbose.gt.1) then
          write(6,*)'cc_access: local_file=',trim(local_file),
     &      '  rem_file=',trim(rem_file),'  clobber=',clobber,
     &      '  missing_ok=',missing_ok,'  verbose=',verbose
        endif

        !--- Determine if the local file already exists and
        !--- take the appropriate action is if does
        inquire(file=trim(local_file),exist=exists)
        if (exists) then
          !--- Abort unless clobber is true
          if (.not.clobber) then
            write(6,'(3a)')'  cc_access: Local file ',
     &        trim(local_file),' exists.'
            call xit("CC_ACCESS",-1)
          endif

          !--- Delete the local file
          strng=' '
          strng='rm -f '//trim(local_file)
          call system(trim(strng))
          if (verbose.gt.0) write(6,'(2a)')" cc_access: ",trim(strng)
          inquire(file=trim(local_file),exist=exists)
          if (exists) then
            !--- If the file still exists then there was a problem
            !--- with the "rm -f ..." that was attempted above
            write(6,'(2a)')'  cc_access: Cannot remove local file ',
     &        trim(local_file)
            call xit("CC_ACCESS",-2)
          endif
        endif

        !--- Access the remote file
        strng=' '
        strng="access "//trim(local_file)//" "//trim(rem_file)
        if (verbose.gt.0) write(6,'(2a)')" cc_access: ",trim(strng)
        call system(trim(strng))
        inquire(file=trim(local_file),exist=exists)
        if (.not.exists .and. .not.missing_ok) then
          write(6,'(2a)')
     &      '  cc_access: Unable to access remote file ',trim(rem_file)
          call xit("CC_ACCESS",-3)
        endif

      end subroutine cc_access
