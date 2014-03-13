      subroutine cc_delete(rem_file,missing_file_ok,verbose)
        !=====================================================================
        ! Delete the file named in the string rem_file from DATAPATH/RUNPATH
        !
        ! When verbose > 0 some diagnostic info is written to stdout
        !
        ! Larry Solheim   Nov,2011
        !=====================================================================

        implicit none

        character*(*) :: rem_file
        logical, intent(in) :: missing_file_ok
        integer, intent(in) :: verbose

        !--- local
        character(1024) :: strng, local_file
        logical :: exists

        !--- Get the name of a temporary local file
        call get_unique_fname("tmp_cc_delete_", local_file,
     &                            .false., verbose)

        !--- Access the remote file
        strng=' '
        strng="access "//trim(local_file)//" "//trim(rem_file)
        if (verbose.gt.0) write(6,'(2a)')" cc_delete:  ",trim(strng)
        call system(trim(strng))
        inquire(file=trim(local_file),exist=exists)
        if (.not.exists) then
          !--- The access failed for some reason
          !--- Abort unless the user indicates otherwise via missing_file_ok
          if ( missing_file_ok ) then
            !--- Simply return without incident
            return
          else
            !--- Abort when this access fails
            write(6,'(2a)')
     &        ' cc_delete: Unable to access remote file ',trim(rem_file)
            call xit("CC_DELETE",-2)
          endif
        endif

        !--- Delete the remote file
        strng=' '
        strng="delete "//trim(local_file)
        if (verbose.gt.0) write(6,'(2a)')" cc_delete:  ",trim(strng)
        call system(trim(strng))
        inquire(file=trim(local_file),exist=exists)
        if (exists) then
          !--- The delete failed to remove the local file
          write(6,'(2a)')
     &      ' cc_delete: Unable to delete file ',trim(rem_file)
          call xit("CC_DELETE",-3)
        endif

        !--- Release the local file (remove any remaining links)
        strng=' '
        strng="release "//trim(local_file)
        if (verbose.gt.0) write(6,'(2a)')" cc_delete: ",trim(strng)
        call system(trim(strng))

      end subroutine cc_delete
