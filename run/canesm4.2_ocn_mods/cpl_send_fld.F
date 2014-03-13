#include "CPP_I"
#include "CPP_I_ocean"

#ifdef use_cancpl
      SUBROUTINE x_Send_fld (array, ibuf, destid, info_arr)
#else
      SUBROUTINE Send_fld (array, ibuf, destid, info_arr)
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

      INTEGER (kind=8), INTENT(in) ::  info_arr(3),ibuf(ibuflen)
      INTEGER (kind=4), INTENT(in) ::  destid
      REAL (kind=8), INTENT(in) :: array(1)

      REAL (kind=8), DIMENSION(:), ALLOCATABLE :: array_out
     
      INTEGER (kind=8) :: namevar, nsize, machine 
     &                   ,i,nc4to8, me32o64
     
      INTEGER (kind=4) :: tagid, nsize_mpi, MY_REAL_TYPE
 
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
         CALL                                        xit ('SEND_FLD',-1)
      END IF
!
!     * Check to see that I am not trying to send to myself.
!
      CALL MPI_Comm_rank ( MPI_COMM_WORLD, me, ierr )
      IF (me == destid)  CALL                        xit ('SEND_FLD',-2)

!
!     * Get the tag corresponding to the field to be sent.
!
      tagid = info_arr(1)

!
!     * Check its validity. Should between 100 and 999 inclusively.
!     * If it fails it might be because the info_arr passed to 
!     * this routine was wrong.
!
      IF ((tagid < 100).or.(tagid > 999)) CALL       xit ('SEND_FLD',-3)

!
!     * Get from the table the name of the array to be send.
!
      namevar = info_arr(2)

!
!     * Get from the table the size of the array to be send.
!
      nsize = info_arr(3)
 
!
!     Define the size of the outgoing array  
!
      ALLOCATE(array_out(nsize+ibuflen))
  
!
!     * Transfer the ibuf to be sent into the output variable
!
         DO i=1,ibuflen
           array_out(i)=ibuf(i)
         END DO
!
!     * ibuf(3) will hold the name/tagid of the array to be send.
!
         array_out(3) = namevar

!
!     * Transfer 2D field to be sent into the output variable
!
         DO i=1,nsize
           array_out(ibuflen+i) = array(i)
         ENDDO 

      nsize_mpi = nsize+ibuflen

      CALL MPI_SSend ( array_out, nsize_mpi, MY_REAL_TYPE, destid, 
     &                 tagid, MPI_COMM_WORLD, ierr )

! 
!     * release outgoing array
!
      DEALLOCATE(array_out)



      IF (ierr == MPI_SUCCESS) THEN
         WRITE(6,600) member(me), namevar, tagid, member(destid)
      ELSE
         WRITE(6,610)
         WRITE(6,620) member(me)
         WRITE(6,630) member(destid)
         WRITE(6,640) namevar
         WRITE(6,650) tagid
         
         CALL MPI_Finalize (ierr)
         
         CALL                                        xit ('SEND_FLD',-5)
      ENDIF  ! (ierr = MPI_SUCCESS)

      CALL FLUSH(6)

!     ------------------------------------------------------

 600  FORMAT('MPI -', A8,' has sent     ', I4,  ' with tagid ',I4, 
     &        ' to ', A8)

 610  FORMAT( 'MPI - Send_fld has failed to Send data',/)
 620  FORMAT( 'MPI - The Sender      was: ',A8)
 630  FORMAT( 'MPI - The receiver    was: ',A8)
 640  FORMAT( 'MPI - The field name  was: ',I4)
 650  FORMAT( 'MPI - The field tagid was: ',I4)

#endif      
#ifdef use_cancpl
      END SUBROUTINE x_Send_fld
#else
      END SUBROUTINE Send_fld
#endif
