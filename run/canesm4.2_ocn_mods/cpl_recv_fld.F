#include "CPP_I"
#include "CPP_I_ocean"

#ifdef use_cancpl
      SUBROUTINE x_Recv_fld (array, ibuf, origid, info_arr)
#else
      SUBROUTINE Recv_fld (array, ibuf, origid, info_arr)
#endif
   
#ifdef coupler_cgcm
      USE mpi

      IMPLICIT NONE

#include "coupling.h"
#include "taginfo.h"

!
!     * Notes: info_arr (1) = tagid
!     *        info_arr (2) = CCRN name
!     *        info_arr (3) = max size of the array
!     
      INTEGER (kind=8), INTENT(in) ::  info_arr(3)
      INTEGER (kind=4), INTENT(in) ::  origid
      INTEGER (kind=8), INTENT(out) ::  ibuf(ibuflen)
      REAL (kind=8), INTENT(out) :: array(info_arr(3))

      REAL (kind=8), DIMENSION(:), ALLOCATABLE :: array_in

      INTEGER (kind=8) :: namevar, nsize, machine, i 
     &                   ,nc4to8, me32o64   


      INTEGER (kind=4) :: tagid, nwds, nwds_in, MY_REAL_TYPE 

!     ------------------------------------------------------

! 
!     * Define mpi types depending on type of machine used
!
      machine = me32o64()

      IF      (machine == 1) THEN
               MY_REAL_TYPE    = MPI_DOUBLE_PRECISION
      ELSE IF (machine == 2) THEN
               MY_REAL_TYPE    = MPI_REAL
      ELSE
         CALL                                        xit ('RECV_FLD',-1)
      END IF

 
!
!     * Check to see that I am not trying to receive from
!     * myself.
!      
      CALL MPI_Comm_rank ( MPI_COMM_WORLD, me, ierr )

      IF (me == origid)  CALL                        xit ('RECV_FLD',-2)


!
!     * Get the tagid belonging to the field to be received.
!
      tagid = info_arr(1)
!
!     * Check its validity. Should between 100 and 999 inclusively.
!     * If it fails it might be because the info_arr passed to this
!     * routine was wrong.
!
      IF ((tagid < 100).or.(tagid > 999)) CALL       xit ('RECV_FLD',-3)

!
!     * Get from the table the  CCRN name of the field to be received.
!
      namevar = info_arr(2)
!
!     * Get from the table the size of the array to be received.
!
      nsize = info_arr(3)

!
!     * actual varible to be received will contain its ibuf and the array
!
      nwds_in = nsize+ibuflen

!
!     * Define the size of the incoming array
!
      ALLOCATE(array_in(nwds_in))

!
!     * Now we will receive the 2D field
!     *
!
      CALL MPI_Recv ( array_in, nwds_in, MY_REAL_TYPE, origid, tagid,
     &                 MPI_COMM_WORLD, status,ierr )

      IF (ierr == MPI_SUCCESS) THEN
       WRITE(6,600) member(me), namevar, tagid, member(origid)
      ELSE
         WRITE(6,615)
         WRITE(6,620) member(me)
         WRITE(6,630) member(origid)
         WRITE(6,640) namevar
         WRITE(6,650) tagid

         CALL MPI_Finalize (ierr)

         CALL                                        xit ('RECV_FLD',-4)
      ENDIF  ! (ierr = MPI_SUCCESS)


!
!    * Extract the ibuf
!
      DO i=1,ibuflen
        ibuf(i) = array_in(i)
      ENDDO 

!
!     * Check the correspondance between the CCRN name received
!     *  (in ibuf(3)) and the one that is expected.
!
      IF ((tagid /= 100).and.(tagid /= 200)) THEN
         ! Check that the generic data arrays (100=atmos,200=ocean)
         ! are not being sent before checking ibuf(3).
        IF (ibuf(3) /= namevar) CALL                 xit ('RECV_FLD',-5)
      ENDIF
 
!
!     * Calculate number of elements to expect in the following MPI_Recv
!
      nwds = nsize

!
!     * Check that the size of the "data" to receive is reasonable
!     * i.e. bigger than zero but not more than the max defined in
!     * the info table.
!
      IF ((nwds <= 0).or.(nwds > nsize))  CALL       xit ('RECV_FLD',-6)


!
!     * Extract received 2D field
!

      DO i=1,nwds
        array(i)=array_in(i+ibuflen)
      ENDDO

!
!     * release incoming array
!
      DEALLOCATE(array_in)
     

      CALL FLUSH(6)

!     ------------------------------------------------------

 600  FORMAT('MPI - ',A8,' has received ', I4,  ' with tagid ',I4, 
     &       ' from ', A8)

 610  FORMAT( 'MPI - Recv_fld has failed to received ibuf')
 615  FORMAT( 'MPI - Recv_fld has failed to received data')
 620  FORMAT( 'MPI - The Sender      was: ',A8)
 630  FORMAT( 'MPI - The receiver    was: ',A8)
 640  FORMAT( 'MPI - The field name  was: ',I4)
 650  FORMAT( 'MPI - The field tagid was: ',I4)

#endif
#ifdef use_cancpl
      END SUBROUTINE x_Recv_fld
#else
      END SUBROUTINE Recv_fld
#endif

