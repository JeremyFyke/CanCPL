      subroutine cc_save(local_name,saved_name,clobber,append,
     &                     del_local,verbose)
        !=====================================================================
        ! Save the file local_name as saved_name on DATAPATH/RUNPATH
        !
        ! If clobber is true then the most recent edition, if any, of the
        ! saved file will be deleted prior to the save
        !
        ! If append is true then the input file "local_name" will be appended
        ! to the latest edition of a file named "saved_name" found on
        ! DATAPATH/RUNPATH, if it exists. If it does not exist then the file
        ! "saved_name" will be created on DATAPATH/RUNPATH.
        !
        ! clobber and append are mutually exclusive and an error will occur
        ! if they are both true.
        !
        ! If del_local is true then the input file "local_name" will
        ! be deleted after being saved to DATAPATH/RUNPATH
        !
        ! When verbose > 0 some diagnostic info is written to stdout
        !
        ! Larry Solheim   Nov,2011
        !=====================================================================

        implicit none

        character*(*) :: local_name, saved_name
        logical, intent(in) :: clobber, append, del_local
        integer, intent(in) :: verbose

        !--- local
        character(1024) :: strng, tmpf1, tmpf2
        logical :: exists, found, ok, delete_missing_ok=.true.
        logical :: access_clobber=.false., access_missing_ok=.true.
        integer :: newunit, iurem, iuin

        integer, parameter :: maxx=2098176  !--- 1024x2049
        integer :: ibuf(maxx+8)
        common /icom/ ibuf
c.......................................................................

        if (verbose.gt.1) then
          write(6,'(4a,2(a,l1),a,i3)')
     &      ' cc_save: local_name=',trim(local_name),
     &      '  saved_name=',trim(saved_name),
     &      '  clobber=',clobber,'  append=',append,
     &      '  verbose=',verbose
        endif

        if (clobber .and. append) then
          !--- clobber and append are mutually exclusive
          write(6,*)'cc_save: Both clobber and append cannot be true.'
          call xit("CC_SAVE",-1)
        endif

        !--- Ensure the local file exists
        inquire(file=trim(local_name),exist=exists)
        if (exists) then

          if (clobber) then
            !--- Before saving the current file, attempt to delete the remote file
            !--- If the remote files does not exists this call to cc_delete will
            !--- simply return without incident (similar to rm -f)
            call cc_delete(trim(saved_name),delete_missing_ok,verbose)
          endif

          if (append) then
            !--- Append to an existing file, if any

            !--- Determine the name of a temporary file
            call get_unique_fname("tmp_cc_save_", tmpf1,
     &                            .false., verbose)

            !--- Access the remote file as tmpf1 locally
            call cc_access(trim(tmpf1),trim(saved_name),
     &                     access_clobber,access_missing_ok,verbose)

            !--- If the temporay file does not exists then assume that
            !--- the remote file does not yet exist on DATAPATH/RUNPATH
            !--- Otherwise append to the remote file.
            inquire(file=trim(tmpf1),exist=exists)
            if (exists) then
              !--- Append the input file (local_name) to the existing remote file

              !--- The access done above will normally create a link to the
              !--- remote file, which may be owned by another user and will
              !--- certainly have write permission disabled.
              !--- Create a local copy of the remote file so that we can ensure
              !--- that it is owned by the current user and the permissions will
              !--- allow writing to the file.

              !--- We will need another unique file name to do this.
              call get_unique_fname("tmp_cc_save_", tmpf2,
     &                              .true., verbose)

              !--- Copy the file to the cwd
              strng=' '
              strng='cp '//trim(tmpf1)//' '//trim(tmpf2)
              if (verbose.gt.1) write(6,*)trim(strng)
              call system(trim(strng))

              !--- Ensure the file is writable
              strng=' '
              strng='chmod u+w '//trim(tmpf2)
              if (verbose.gt.1) write(6,*)trim(strng)
              call system(trim(strng))

              !--- Release the remote file (remove the link)
              strng=' '
              strng='release '//trim(tmpf1)
              if (verbose.gt.1) write(6,*)trim(strng)
              call system(trim(strng))

              !--- Open the input file (local_name)
              iuin = newunit(20)
              if (verbose.gt.1) then
                write(6,'(3a,i6)')
     &            " cc_save: open ",trim(local_name)," on unit ",iuin
              endif
              open(iuin,file=trim(local_name),form='unformatted')

              !--- Open the remote file (tmpf2), positioned at the EOF
              iurem = newunit(20)
              if (verbose.gt.1) then
                write(6,'(3a,i6)')
     &            " cc_save: open ",trim(tmpf2)," on unit ",iurem
              endif
              open(iurem,file=trim(tmpf2),form='unformatted',
     &             position='append')

              !--- Append records from the input file (local_name) to the
              !--- a local copy of the remote file (tmpf2)
              ok=.true.
              do while (ok)
                call recget(iuin,-1,-1,-1,-1,ibuf,maxx,ok)
                if (.not.ok) exit
                call recput(iurem,ibuf)
                if (verbose.gt.1) then
                  write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')
     &              " cc_save: append ",ibuf(1:8)
                endif
              enddo

              close(iuin)
              close(iurem)

              !--- Delete the remote file before saving the new version
              !--- which has the input file appended to it
              call cc_delete(trim(saved_name),.false.,verbose)

              strng=' '
              strng="save "//trim(tmpf2)//" "//trim(saved_name)
              if (verbose.gt.1) write(6,*)trim(strng)
              call system(trim(strng))

              !--- tmpf2 will remain on disk as a link after the save
              !--- Release tmpf2 to clean up this link
              strng=' '
              strng="release "//trim(tmpf2)
              if (verbose.gt.1) write(6,*)trim(strng)
              call system(trim(strng))

            else
              !--- The remote file does not yet exist
              !--- Simply save local file as saved_name
              strng=' '
              strng="save "//trim(local_name)//" "//trim(saved_name)
              if (verbose.gt.1) write(6,*)trim(strng)
              call system(trim(strng))
            endif

          else
            !--- If not appending to the remote file then simply
            !--- save local file as saved_name
            strng=' '
            strng="save "//trim(local_name)//" "//trim(saved_name)
            if (verbose.gt.1) write(6,*)trim(strng)
            call system(trim(strng))
          endif

          if (del_local) then
            !--- Use release to delete this file so that any links
            !--- created by system calls above are removed
            strng=' '
            strng="release "//trim(local_name)
            if (verbose.gt.1) write(6,*)trim(strng)
            call system(trim(strng))
          endif
            

          if (verbose.gt.0) then
            write(6,'(2a)')'cc_save: saved file ',trim(saved_name)
          endif

        else
          !--- The file to be saved does not exist
          write(6,'(2a)')
     &      'cc_save: Unable to find local file ',trim(local_name)
          call xit("CC_SAVE",-3)
        endif

      end subroutine cc_save
