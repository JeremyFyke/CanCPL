#include "CPP_I"
#include "CPP_I_ocean"

      subroutine reg1st (nunit, wrform, wrvol, wrk, wrmask, rmask)
#include "top.h"


c
c=======================================================================
c
c     Subroutine reg1st is i/o routine for the user defined horizontal
c     and vertical regional masks used in MOM.
c     It is also the i/o routine that can be used to write volume
c     information for the horizontal regions used in calculating
c     volume weighted averages of tracers and surface tracer fluxes.
c     Both formatted and unformatted i/o is supported.
c     (see "cregin.h" for more details on variables).
c
c     The "mskhr" horizontal masks are used in calculations in
c     subroutines clinic, tracer, and region.
c     The "mskvr" vertical masks are used in calculations in subroutines
c     clinic, tracer, and diag2.
c
c     "mskhr","mskvr", "hregnm" &"vregnm"
c     will be read from file "regionmasks" which is assigned to
c     "iormsk" in the same manner as this routine writes that
c     information. ("iormsk" is set in "blkdta.F")
c     alternatively, the horizontal region masks can be specified in
c     "ocean.F", and although a simple, latitude dependent default
c     setting is provided, the user should consider specifying a more
c     appropriate set of masks.
c
c=======================================================================
c
#include "param.h"
#include "cregin.h"
#include "iounit.h"
#include "cccma.h"
      integer nunit
      character*1  outchr(36)
      character*36 otch
      equivalence (outchr,otch)
      integer mask, k, i, linemx, linel, line, nwr, j, n, ia
      integer ib, jj, jjj, kk
c
c  nunit = unit to be written to or read from
c  wrform= true(false) switch for formatted(unformatted) writes
c  wrvol = switch to write volume & area information
c  wrk   = switch to write k-level volume information
c  wrmask= switch to write horizontal region masks field
c  rmask = switch to read horizontal region masks field from specified
c          unit
c  settop, setbot = used in defining level limits for vertical regions
c
      logical  wrform, wrvol, wrk, wrmask, rmask
      logical  settop, setbot
c
      integer ncol(imt)
      R_START_
#include "start.h"  /* This contains executable statements */
c
c-----------------------------------------------------------------------
c     write out regional volume information
c-----------------------------------------------------------------------
c
        if (wrvol) then
          if(wrform) then
            write(nunit,9000)
            if(wrk) then
              write(nunit,9001) (mask,mask=1,nhreg)
              do 700 k=1,km
                write(nunit,9002) k, volgk(k),
     $                           (volbk(mask,k),mask=1,nhreg)
700           continue
            endif
            write(nunit,9003) volgt, (volbt(mask),mask=1,nhreg)
            write(nunit,9004) areag, (areab(mask),mask=1,nhreg)
          else
            if(wrk) write(nunit) volgk, volbk
            write(nunit) volgt, volbt
            write(nunit) areag, areab
          endif
        endif
c
c-----------------------------------------------------------------------
c       read in (write out) horizontal & vertical region masks
c       set linel to length of desired formatted printout line
c-----------------------------------------------------------------------
c
        if (wrmask .or. rmask) then
c
          if(wrform) then
            if (wrmask) write(nunit,9011)
            if (wrmask) write(nunit,9012)
     $         (' domain for hor mask #',i,'=',hregnm(i),i=1,nhreg)
c
            if (rmask) then
              hregnm(1) = 'North Atlantic Ocean'
              hregnm(2) = 'South Atlantic Ocean'
              hregnm(3) = 'North Pacific Ocean'
              hregnm(4) = 'South Pacific Ocean'
              hregnm(5) = 'North Indian Ocean'
              hregnm(6) = 'South Indian Ocean'
              hregnm(7) = 'Arctic Ocean'
              hregnm(8) = 'Mediterranean Sea'
              hregnm(9) = 'Hudsons Bay'
            endif
 
c----------------------------------------------------------------
            
            linemx = 101
            linel  = 106
            line   = linel - 5
            if (line .gt. linemx) line = linemx
            nwr = (imt/line) + 1
c
            do 900 i=1,imt
              ncol(i) = mod(i,10)
900         continue
c
c     Horizontal region files are read in      
c
            if (rmask) then
               if (stdout > 0) write(stdout,*) icccri, maxx
     
               call getfld2(icccri,ccctmp,-1,-1,-1,
     &                  -1,ibuf,maxx,ok)
               IF(.NOT.OK) CALL           XIT('errOREG',-9)
               do 930 j = 1,jmc
                  do 920 i = 1,imc
                     mskhr(i,j) = int(ccctmp(i,j)+0.1)
  920             continue
                  mskhr(imt,j) = mskhr(2,j)
  930          continue
            endif
c
            do 1000 n=1,nwr
              ia = 1 + (line*(n-1))
              ib = ia + line - 1
              if (ib .gt. imt) ib = imt
              if (wrmask) write(nunit,9021) (ncol(i),i=ia,ib)
              do 990 jj=1,jmt
                jjj = jmt - jj + 1
                if (wrmask) write(nunit,9022)jjj,(mskhr(i,jjj),i=ia,ib)
990           continue
1000        continue
c
            if (wrmask) then
               write(nunit,9031)
               write(nunit,9032)
     $         (' domain for ver mask #',i,'=',vregnm(i),i=1,nvreg)
               write(nunit,9034) mskvr
            endif
c
c     define vertical regional zones for cccma models
c
            if ( rmask ) then
               vregnm(1) = ' dpt:  0m to bottom'
c
               do 1050 k = 1,km   
                  mskvr(k) = 1
 1050          continue
            endif
c
          else
            if (wrmask) then
              write(nunit) mskhr, mskvr
              write(nunit) hregnm, vregnm
            endif
            if (rmask) then
              read (nunit) mskhr, mskvr
              read (nunit) hregnm, vregnm
            endif
          endif
        endif
c
c       if vertical masks were read in, set level limits for defining
c       vertical regions in term balance calculations
c
        if (rmask) then
          do 1100 i=1,nvreg
            settop = .false.
            setbot = .false.
            do 1090 k=1,km
              kk = km-k+1
              if (mskvr(k)  .eq. i .and. .not. settop) then
                llvreg(i,1) = k
                settop = .true.
              endif
              if (mskvr(kk) .eq. i .and. .not. setbot) then
                llvreg(i,2) = kk
                setbot = .true.
              endif
1090        continue
1100        continue
        endif

#include "fini.h"
      R_FINI_
      return

997   format (2x, (a40) )
999   format(/' error => bad j-row when reading regionmasks from unit ',
     $       i3,/'   expected',i4,'    read in',i4)
9000  format(/' Horizontal regional volumes [cubic m] and areas [sq m]')
9001  format('    k','  All Regions ',9(1x,i7,5x))
9002  format(1x,i4,10(1x,e12.6))
9003  format('  SUM',10(1x,e12.6))
9004  format(/' AREA',10(1x,e12.6))
9011  format(/' Horizontal regional mask names & domains:')
9012  format(a22,i4,a1,a40)
9013  format(27x,a40)
9021  format('  i=>',101(i1))
9022  format(1x,i3,1x,101(i1))
9031  format(/' Vertical regional mask names & domains:')
9032  format(a22,i4,a1,a20)
9033  format(27x,a20)
9034  format (1x, 45i3)
9099  format(1x)
      end
c--------------------------------------------------------------------------
c    $Id: reg1st.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------

