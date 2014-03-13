#include "CPP_I"
#include "CPP_I_ocean"

      subroutine odam2(lu, nwrs, nfrst, a)
#include "top.h"

c=======================================================================
c
c  odam (ocean direct access manager) is a set of routines which
c       simulates memory/disc data transfer management, using the
c       central memory array, "big" as a virtual disc. this results
c       in a totally memory contained system. the arguments, in terms
c       of normal disc i/o, are:
c         lu   =i/o unit number
c         ntot =length of unit, in words
c         nblk =length of each block on the unit
c         nbuf =number of buffers supplied to the unit
c         nwrs =number of words to transfer
c         nfrst=unit address of the first word to be transferred
c         a    =origination/destination array in memory
c
c       incorporate juliannas latest i/o version    morzel 1/18/95
c       Add Juliannas "pointer" code               njn01  2/12/96
c
c       Note: for the cccma option, all restart info is read from
c             unit 32 only
c             WGL April 6/98
c
c=======================================================================
c
#include "param.h"
#include "iounit.h"
#include "cccslab.h"
      
      real a(*)
      integer lu,jpoint, nwrs, nfrst, ns, ne, n, k, i
      

c-----------------------------------------------------------------------
c     virtual disc-to-memory transfer. used to move contiguous portions
c     of the virtual disk to contiguous portions of memory
c-----------------------------------------------------------------------

      entry oget2(lu,a,jpoint)
      R_START_
#include "start.h"  /* This contains executable statements */
      ns = (ntlev*(jpoint-1)+lu-1)*nslab + 1
      ne = ns + nslab - 1
      do 100 n=ns,ne
         a(n-ns+1) = sdisk(n)
100   continue
#include "fini.h"
      R_FINI_
      return

      entry oget3(lu,a,jpoint)
      R_START_
#include "start.h"  /* This contains executable statements */
      ns = (ntlev*(jpoint-1)+lu-1)*nslab + 1
      ne = ns + nslab - 1
      do 110 n=ns + imt*2*km ,ne - imt*2*km
         a(n-ns+1) = sdisk(n)
 110        continue
#include "fini.h"
      R_FINI_
      return


c---------------------------------------------------------------------
c     memory-to-virtual disc transfer. used to move contiguous portions
c     of memory to contiguous portions of the virtual disc
c---------------------------------------------------------------------

      entry oput2(lu,a,jpoint)
      R_START_
#include "start.h"  /* This contains executable statements */

      ns = (ntlev*(jpoint-1)+lu-1)*nslab + 1
      ne = ns + nslab - 1
      do 200 n=ns,ne
         sdisk(n) = a(n-ns+1)
200   continue

#include "fini.h"
      R_FINI_
      return


      entry oput3(lu,a,jpoint)
      R_START_
#include "start.h"  /* This contains executable statements */

      ns = (ntlev*(jpoint-1)+lu-1)*nslab + 1
      ne = ns + nslab - 1
      do 210 n=ns + imt*2*km ,ne - imt*2*km
         sdisk(n) = a(n-ns+1)
 210        continue

#include "fini.h"
      R_FINI_
      return

      end



 
c
#include "CPP_I"
#include "CPP_I_ocean"

      subroutine xfer (buffer, slab)
#include "top.h"
 
c     transfer contiguous data from the buffer area to non-contiguous
c     locations (variables) in the memory slab window

#include "param.h"
      real slab(imt,km,nslabs,ntau,nvar), buffer(imt,km,nvar)
      integer i, k, n
c
      R_START_
#include "start.h"  /* This contains executable statements */
      do 100 n=1,nvar
        do 90 k=1,km
          do 80 i=1,imt
            slab(i,k,1,1,n) = buffer(i,k,n)
80        continue
90      continue
100   continue
#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: odam.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
