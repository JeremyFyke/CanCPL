#include "CPP_I"
#include "CPP_I_ocean"

c
c     WGL Aug 22, 2002
c     subroutine dahead is used to :
c        (1) copy input restart info to the output files (as necessary)
c        (2) output OCEAN MODEL TIME data
c
c     WGL Sept 3/03 rewind to iout removed so multiple copies of
c         data can be written to the gz file.

      subroutine dahead(irest,iout)
#include "top.h"
  
#include "param.h"
#include "cccma.h"
#include "ctmngr.h"

      character*80  sprlbl
      equivalence (a,sprlbl)
      integer irest, iout
      R_START_
#include "start.h" /* This contains executable statements */

c     ----------------------------------------------------
      rewind irest

c     * read and copy fields until "OCEAN MODEL TIME" superlabel detected

  100 call getfld2(irest ,a, -1 ,0,0,0,ibuf,maxx,ok)

      if (.not.ok)     call                    xit('dahead',-1)
      if (ibuf(1).eq.4HLABL) then
         if (sprlbl(5:20).eq.'OCEAN MODEL TIME') goto 99
      endif

      call putfld2(iout,a,ibuf,maxx)
      
      go to 100

   99 call putfld2(iout,a,ibuf,maxx)

c     ----------------------------------------------------
 
      ibuf(1) = 4HGRID
      ibuf(2) = 0

      ibuf(4) = 0
      ibuf(5) = 1
      ibuf(6) = 1
      ibuf(7) = 0
      ibuf(8) = 1

      ibuf(3) = 4HOSYR
      call putfld2(iout,osyr,ibuf,maxx)

      ibuf(3) = 4HOSDY
      call putfld2(iout,osdy,ibuf,maxx)

      ibuf(3) = 4HOSSC
      call putfld2(iout,ossc,ibuf,maxx)

      ibuf(3) = 4HOBYR
      call putfld2(iout,obyr,ibuf,maxx)

      ibuf(3) = 4HOBDY
      call putfld2(iout,obdy,ibuf,maxx)

      ibuf(3) = 4HOBSC
      call putfld2(iout,obsc,ibuf,maxx)

#include "fini.h"
      R_FINI_
      return
      end
