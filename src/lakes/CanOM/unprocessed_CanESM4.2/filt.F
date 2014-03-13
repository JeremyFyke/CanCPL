#include "CPP_I"
#include "CPP_I_ocean"

      subroutine filt (j)
#include "top.h"
      integer j

#ifdef fourfil 
 
c=======================================================================
c     subroutine filt sets up input needed for fourier filtering
c     (when the "fourfil" ifdef is defined) 
c     of tracers at the specifiied high latitude row "j".
c=======================================================================
c
#include "param.h"
#include "grdvar.h"
#include "index.h"
#include "levind.h"
#include "slabs.h"
#include "temp.h"
      integer jj, isave, ieave, l, k, is, ie, iredo, im, m, n, mm, idx
      integer ism1, iea, i, ieb, ii
c
      R_START_
#include "start.h" /* This contains executable statements */
#  ifdef fourfil
c
c---------------------------------------------------------------------
c     fourier filter tracers at high latitudes
c---------------------------------------------------------------------
c
      if((j.gt.jft1.and.j.lt.jft2) .or. j.lt.jfrst) goto 101
      jj=j-jfrst+1
      if (j.ge.jft2) jj=jj-jskpt+1
c
c    if previous strips were of same length, do not recompute
c    fourier coeffs
c
      isave=0
      ieave=0
      do 100 l=1,lsegf
        do 90 k=1,km
          if(istf(jj,l,k).eq.0) go to 90
          is=istf(jj,l,k)
          ie=ietf(jj,l,k)
          iredo=0
          if(is.ne.isave .or. ie.ne.ieave) then
            iredo=-1
            isave=is
            ieave=ie
            im=ie-is+1
#    ifdef cyclic
            if(im.ne.imtm2.or.kmt(1,j).lt.k) then
              m=1
              n=nint(im*cst(j)*cstr(jft0))
            else
              m=3
              n=nint(im*cst(j)*cstr(jft0)*0.5)
            endif
#    else
            m=1
            n=nint(im*cst(j)*cstr(jft0))
#    endif
          endif
          do 80 mm=1,nt
            idx=iredo+mm
            ism1=is-1
            iea=ie
            if(ie.ge.imt) iea=imtm1
            do 40 i=is,iea
              tempik(i-ism1,k,1)=ta(i,k,mm)
40          continue
            if(ie.ge.imt) then
              ieb=ie-imtm2
              ii=imtm1-is
              do 50 i=2,ieb
                tempik(i+ii,k,1)=ta(i,k,mm)
50            continue
            endif
c
            call filtr (tempik(1,k,1),im,m,n,idx)
c
            do 60 i=is,iea
              ta(i,k,mm)=tempik(i-ism1,k,1)
60          continue
            if(ie.ge.imt) then
              do 70 i=2,ieb
                ta(i,k,mm)=tempik(i+ii,k,1)
70            continue
            endif
80       continue
90      continue
100   continue
101   continue
#  endif

#endif
#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: filt.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
