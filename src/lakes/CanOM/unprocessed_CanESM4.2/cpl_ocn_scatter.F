#include "CPP_I"
#include "CPP_I_ocean"
#ifdef coupler_cgcm

      subroutine coupler_ocn_scatter( 
     &              cpl_obea,cpl_obwa,cpl_oufs,cpl_ovfs
c# if !defined biotic && defined solar_penetr  
#if !defined biotic 
     &             ,cpl_qsol,cpl_sicn
# endif     
# ifdef biotic
     &             ,cpl_xco2,cpl_xkw,cpl_qsol,cpl_p,cpl_sicn
# endif     
     &             ,cpl_chl,cpl_solicemsk
     &             )

#include "top.h"
!=======================================================================
!
!  Subroutine to scatter fields received from the agcm on task 0 of the
!   ogcm to the other ogcm mpi tasks
!   
!=======================================================================
 
#     include "param.h"

#     include "mpi_ocean.h"

      INTEGER :: i,j,k
      
      REAL, DIMENSION(IMC,JMC), INTENT(INOUT) :: 
     &                cpl_obea,cpl_obwa,cpl_oufs,cpl_ovfs
c# if !defined biotic && defined solar_penetr  
#if !defined biotic 
     &               ,cpl_qsol,cpl_sicn
#endif
#ifdef biotic
     &               ,cpl_xco2,cpl_xkw,cpl_qsol,cpl_p,cpl_sicn
#endif
     &               ,cpl_chl,cpl_solicemsk
      
# ifdef biotic
      INTEGER, PARAMETER :: nv=11
c# elif !defined biotic && defined solar_penetr
# elif !defined biotic 
      INTEGER, PARAMETER :: nv=8
c# else
c      INTEGER, PARAMETER :: nv=4
# endif      

      REAL, DIMENSION (imc,jmc,nv) :: sendbuf, recvbuf
      
      INTEGER*4     :: ierr, master, sz


                        
      R_START_
#include "start.h"  /* This contains executable statements */

      master = 0

      sz = nv*imc*jmc
      
! merger the fields to be scattered into one variable for the mpi
! scatter call

      if (mynode == 0) then
      
       do j=1,jmc
        do i=1,imc
           sendbuf(i,j,1)=cpl_obea(i,j)
           sendbuf(i,j,2)=cpl_obwa(i,j)
           sendbuf(i,j,3)=cpl_oufs(i,j)
           sendbuf(i,j,4)=cpl_ovfs(i,j)
c# if !defined biotic && defined solar_penetr  
#if !defined biotic 
           sendbuf(i,j,5)=cpl_qsol(i,j)
           sendbuf(i,j,6)=cpl_sicn(i,j)
           sendbuf(i,j,7)=cpl_chl(i,j)
           sendbuf(i,j,8)=cpl_solicemsk(i,j)
#endif
#ifdef biotic
           sendbuf(i,j,5)=cpl_xco2(i,j)
           sendbuf(i,j,6)=cpl_xkw(i,j)
           sendbuf(i,j,7)=cpl_qsol(i,j)
           sendbuf(i,j,8)=cpl_p(i,j)
           sendbuf(i,j,9)=cpl_sicn(i,j)
           sendbuf(i,j,10)=cpl_chl(i,j)
           sendbuf(i,j,11)=cpl_solicemsk(i,j)
#endif
        enddo
       enddo
       
      endif
      
      call MPI_BCAST(sendbuf, sz, my_real_type,
     &          master,OCN_COMMWRLD, ierr)

      if (mynode /= 0) then
        do j=1,jmc
         do i=1,imc
          cpl_obea(i,j) = sendbuf(i,j,1)
          cpl_obwa(i,j) = sendbuf(i,j,2)
          cpl_oufs(i,j) = sendbuf(i,j,3)
          cpl_ovfs(i,j) = sendbuf(i,j,4)
c# if !defined biotic && defined solar_penetr  
#if !defined biotic 
          cpl_qsol(i,j) = sendbuf(i,j,5)
          cpl_sicn(i,j) = sendbuf(i,j,6)
          cpl_chl(i,j)  = sendbuf(i,j,7)
          cpl_solicemsk(i,j)  = sendbuf(i,j,8)
#endif
#ifdef biotic
          cpl_xco2(i,j) = sendbuf(i,j,5)
          cpl_xkw(i,j)  = sendbuf(i,j,6)
          cpl_qsol(i,j) = sendbuf(i,j,7)
          cpl_p(i,j)    = sendbuf(i,j,8)
          cpl_sicn(i,j) = sendbuf(i,j,9)
          cpl_chl(i,j)  = sendbuf(i,j,10)
          cpl_solicemsk(i,j)  = sendbuf(i,j,11)
#endif
        enddo
       enddo  
      endif  


#include "fini.h"
      R_FINI_
      return
      end
#endif
