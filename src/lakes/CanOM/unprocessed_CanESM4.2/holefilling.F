#include "CPP_I"
#include "CPP_I_ocean"

#ifdef holefilling_global

      subroutine holefill_glob

#include "ocean.h"

c12345678901234567890123456789012345678901234567890123456789012345678901

      real(16) sumhtb, sumdta, tafctr(3:nt)
      real tanew(imt,km,jmt,3:nt)
      real boxfxh, fxh

c reset tanew
c
#if defined openmp && !defined holefill_glob_no_parallel

!$OMP PARALLEL DO
!$OMP+ private(i,k,m)

#endif   /* openmp */

      do j=1,jmt
         do m=3,nt
            do k=1,km
               do i=1,imt
                  tanew(i,k,j,m) = 0.0
               enddo
            enddo
         enddo
      enddo

#if defined openmp && !defined holefill_glob_no_parallel

!$OMP END PARALLEL DO

#endif    /* openmp */


         do m=3,nt            
                  
            sumhtb = 0.0
            sumdta = 0.0
            tafctr(m) = 1.0

#if defined openmp && !defined holefill_glob_no_parallel

!$OMP PARALLEL DO
!$OMP+ private(i,k)
!$OMP+ private(buffer)
!$OMP+ private(fxh, boxfxh)
!$OMP+ reduction(+ : sumhtb)
!$OMP+ reduction(+ : sumdta)
!$OMP+ shared(m)

#endif   /* openmp */

            do j = 1,jmt

               call oget3 (ndiska,buffer,j)

               do i=2,imtm1

                  if (j.eq.jmt) then
                     fxh = csu(jmtm1)*p25*dyt(j)*dxt(i)
                  else
                     fxh =         cst(j)*dyt(j)*dxt(i)
                  endif

                  do k=1,kmt(i,j)
                     boxfxh = fxh*dzt(k)

                     tanew(i,k,j,m) = max(0.0,buffer(i,k,m))
     $                    + epsln*max(0.0, sign(1.0, -buffer(i,k,m)))
                     sumhtb = sumhtb + buffer(i,k,m)*boxfxh
                     sumdta = sumdta +
     $                    (tanew(i,k,j,m)-buffer(i,k,m))*boxfxh

                  enddo  /* k loop */

               enddo  /* i loop */

            enddo  /* j loop */

#if defined openmp && !defined holefill_glob_no_parallel

!$OMP END PARALLEL DO

#endif    /* openmp */
            

c adjust to conserve mass
c
            tafctr(m) = sumhtb / (sumhtb+sumdta)

         enddo  /* m loop */


#if defined openmp && !defined holefill_glob_no_parallel

!$OMP PARALLEL DO
!$OMP+ private(i,k,m)
!$OMP+ private(buffer)
!$OMP+ shared(tafctr) 

#endif   /* openmp */

         do j = 1,jmt
            
            do m=3,nt

               do k=1,km
                  do i=2,imtm1
                     buffer(i,k,m) = tanew(i,k,j,m) * tafctr(m)
                  enddo
                  buffer(1  ,k,m)  = buffer(imtm1,k,m)
                  buffer(imt,k,m)  = buffer(2    ,k,m)
               enddo

            enddo  /* m loop */
            
            if (eots) then
               do m=3,nt
                  do k=1,km
                     do i=1,imt
                        
                        tr_time_avg(i,k,m,j) = tr_time_avg(i,k,m,j)
     $                             + buffer(i,k,m)
#ifdef coupler_cgcm
                        tr_time2_avg(i,k,m,j) = tr_time2_avg(i,k,m,j)
     $                             + buffer(i,k,m)
#endif
                     
                     enddo
                  enddo
               enddo
            endif

            call oput3(ndiska, buffer,j)
            
         enddo  /* j loop */

#if defined openmp && !defined holefill_glob_no_parallel

!$OMP END PARALLEL DO

#endif    /* openmp */
      
      return
      end
      
#endif  /* holefilling_global */


#ifdef holefilling_slab

      subroutine holefill_slab(j)

#include "param.h"
#include "grdvar.h"
#include "levind.h"
#include "slabs.h"


      real sumhtb(nt), sumdta(nt), tafctr(nt)
      real tanew(imt,km,nt)

c reset sums, factors
c
      do m=5,nt            
         sumhtb(m) = 0.0
         sumdta(m) = 0.0
         tafctr(m) = 1.0

c

         do i=2,imtm1
            fxh = cst(j)*dyt(j)*dxt(i)
            
            do k=1,kmt(i,j)
               boxfxh = fxh*dzt(k)
               
               tanew(i,k,m) = max(0.0,ta(i,k,m))
     $              + epsln*max(0.0, sign(1.0, -ta(i,k,m)))
               sumhtb(m) = sumhtb(m) + ta(i,k,m)*boxfxh
               sumdta(m) = sumdta(m) +
     $              (tanew(i,k,m)-ta(i,k,m))*boxfxh
               
            enddo  /* k loop */
         enddo  /* i loop */
         
         if (sumhtb(m).le.0.0) goto 1497
         
c     adjust new ta to conserve mass
c     
         
         tafctr(m) = sumhtb(m) / (sumhtb(m)+sumdta(m))
         
         
         do k=1,kmt(i,j)
            do i=2,imtm1
               ta(i,k,m) = tanew(i,k,m) * tafctr(m)
            enddo
            ta(  1,k,m) = ta(imtm1,k,m)
            ta(imt,k,m) = ta(    2,k,m)
         enddo
         
 1497    continue

      enddo     /* m loop */
      
      
      return
      end
      
#endif  /* holefilling_slab */

