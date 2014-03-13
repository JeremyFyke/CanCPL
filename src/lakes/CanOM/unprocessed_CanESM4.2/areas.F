#include "CPP_I"
#include "CPP_I_ocean"
      subroutine box_areas_tracer
#include "top.h"
c     ===========================

c----------------------------------------------------------------------
c
c   Compute areas of individual tracer-grid boxes and store in the
c   array box_area_t(i,j)
c
c
c     written by   : Nancy Norton
c     date         : July, 1996
c     
c----------------------------------------------------------------------
 
 
#include "param.h"      /* imt, jmt, p25 (pconst)                 */
#include "grdvar.h"     /* cst, csu, dxt, dyt                     */
#include "cregin.h"     /* box_area_t; if [a]biotic: mskocn(i,j), msklnd(i,j) */
#include "levind.h"     /* kmt   (i,j);                           */

      integer j_north,j, dyterm, i 
      
      R_START_
#include "start.h" /* This contains executable statements */
#ifdef northpole
      j_north = jmt
#else 
      j_north = jmtm1
#endif
 
 
c KZ 2000/05/08
c change the j loop to run from 1, not from 2
c

      do j = 1, j_north

c KZ 1999/11/25
c make areas zero if not over ocean; box_area_t is used only 
c in ocean.F and sflx.F, only for ocean points. Now box_area_t can be used for 
c horizontal averaging over the ocean.
c
         if (j .lt. jmt) then
            dyterm =     cst(j)    *dyt(j)
         else
            dyterm = p25*csu(jmtm1)*dyt(j)
         endif
         
c         do i = 2,imtm1
c do the loop from 1 to imt to make sure masks are set up properly
c
         do i = 1,imt
            if (kmt(i,j) .gt. 0) then
               box_area_t(i,j) = dyterm*dxt(i)
 
c#ifdef solar_penetr   
               mskocn(i,j)     = 1  
               msklnd(i,j)     = 0  
c#endif   
#if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
               mskocn(i,j)     = 1
               msklnd(i,j)     = 0
#endif
            else
               box_area_t(i,j) = c0
c#ifdef solar_penetr    
               mskocn(i,j)     = 0  
               msklnd(i,j)     = 1  
c#endif    
#if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
               mskocn(i,j)     = 0
               msklnd(i,j)     = 1
#endif
            endif
         enddo                  ! i
         
      enddo         ! j
      
#include "fini.h"
      R_FINI_
      return
      end
 
c-----------------------------------------------------------------------
c    $Id: areas.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c-----------------------------------------------------------------------
