#include "CPP_I"
#include "CPP_I_ocean"

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_08_2005_start
c         The whole following section copied over from BIll M.'s MBBmod

      subroutine hrz_diff

c-------------------------------------------------------------------------
c
c     the horizontal eddy diffusivity coefficient is set, and the numerical
c     horizontal diffusive stability criterion is checked. if "taperhrzvd"
c     is defined, at latitudes higher than the latitude at which the 
c     diffusive stability criterion is violated, the diffusive coefficients
c     are tapered.
c
c     written by: gokhan danabasoglu
c     date: november 13, 1997
c
cwjm27aug03begin
c
c     modified by bill merryfield to remove references to options
c     "biharmonic", "nlhmix", "sigmac" and "upperocean"
c
cwjm27aug03end
c-------------------------------------------------------------------------
c
#include "param.h"
#include "accel.h"
#include "chmix.h"
#ifdef isopycmix
#include "cisop.h"
#endif
#include "coord.h"
#include "grdvar.h"
#include "scalar.h"

c
c     assign the horizontal eddy diffusivity coefficient
c
#ifdef consthmix
      asubh = ah
#endif

#if defined consthmix || defined isopycmix

c
c     compute the maximum "fzisop" and "dtxcel"
c
# ifdef isopycmix
      fzimax = fzisop(1)
# endif
      xlmax  = dtxcel(1)

      do k=2,km
# if defined isopycmix 
        fzimax = max(fzimax,fzisop(k))
# endif
        xlmax  = max(xlmax,dtxcel(k))
      enddo

c     
c     print out "fzimax" and "xlmax"
c
# ifdef isopycmix 
      write(stdout,*) 
     $   ' hrz_diff: maximum vertical factor for "ahisop" '
     $// 'and "athkdf" = ',fzimax
# endif
      write(stdout,*)
     $   ' hrz_diff: maximum tracer depth acceleration factor = ',xlmax

c
c     initialize "tapert"
c
# ifdef taperhrzvd
      do j=1,jmt
        tapert(j) = c1
      enddo
# endif
       
      dtxl = dtts * xlmax 

      num = 1
      do j=1,jmtm1

        diff_stb_max = c0

        do i=2,imtm1
          dxsq = (dxt(i)*cst(j))**2
          dysq = dyt(j)**2
          dxdy = (c1/dxsq) + (c1/dysq)
# ifdef isopycmix
          if (athkdf .gt. (ah+ahisop)) then
            diff_stb = dtxl * athkdf * fzimax * dxdy
          else
            diff_stb = dtxl * (ah + ahisop * fzimax) * dxdy
          endif
# else
          diff_stb = dtxl * ah * dxdy
# endif
          diff_stb_max = max(diff_stb_max,diff_stb)
        enddo

        if ( diff_stb_max .ge. p25 ) then

# ifdef taperhrzvd

          tapert(j) = max(p25/diff_stb_max,taper_c)

#  ifdef isopycmix
          if (num .eq. 1) then
          write (stdout,90)
     $    '==>Warning(hrz_diff):to obey the lateral diffusive criteria'
     $ //              ' "ah", and/or "ahisop", and "athkdf" were'
     $ //              ' tapered '                                
          num = 0
          endif
 
          write(stdout,
     $      '(4x,a12,f6.2,a3,i3,a8,f7.4,a15,e12.6,  4x,a18,e12.6)')
     $      'at latitude ',yt(j),' j=',j,' tapert=',tapert(j)
     $,    ' ahisop (full)=',ahisop,' ahisop (tapered)='
     $,      ahisop*tapert(j)
#  else
          if (num .eq. 1) then
          write (stdout,90)
     $    '==>Warning(hrz_diff):to obey the lateral diffusive criteria '
     $     //           '"ah" was tapered  '
          num = 0
          endif
 
          write(stdout,
     $      '(4x,a12,f6.2,a3,i3,a8,f7.4,a11,e12.6,  4x,a14,e12.6)')
     $      'at latitude ',yt(j),' j=',j,' tapert=',tapert(j)
     $,    ' ah (full)=',ah,' ah (tapered)=',ah*tapert(j)
#  endif

# else
          write (stdout,90)
#  ifdef isopycmix
     $  '==>Warning(hrz_diff):lateral diffusive criteria exceeded for'
     $ //            ' "ah", "ahisop", and/or "athkdf". use a smaller'
     $ //            ' "dtts", "dtxcel", "fzisop", and/or'
     $ //            ' "ah" + "ahisop" or "athkdf"   ' 
#  else
     $  '==>Warning(hrz_diff):lateral diffusive criteria exceeded for'
     $ //            ' "ah". use a smaller "dtts", "dtxcel", and/or'
     $ //            ' "ah"   '
#  endif
          write (stdout,'(a48,f6.2,a5,i3)') ' at latitude ',yt(j)
     $,                                     ',  j=',j

# endif

        endif

      enddo

# ifdef taperhrzvd
      tapert(jmt) = tapert(jmtm1)
# endif

  90  format (/,(1x,a))  
 
#endif
      return
 
      end


      subroutine hrz_visc

c-------------------------------------------------------------------------
c
c     this subroutine reads in and/or sets the horizontal eddy viscosity
c     coefficients used in the horizontal momentum equations. Contrary to
c     the conventional, single value of the eddy viscosity coefficient
c     used in the earlier versions of the model, namely "am", the model
c     now allows spatially varying viscosity coefficients. if "consthmix",
c     after "viscosity_1/2" is set either from a file or in the model,
c     it is checked for numerical viscous stability violations. 
c     If "taperhrzvd" is defined, at latitudes higher than the latitude 
c     at which the viscous stability criterion is violated, the eddy
c     coefficients are tapered.
c
c     written by: gokhan danabasoglu
c     date: july 30, 1998 
c
cwjm27aug03begin
c
c     modified by bill merryfield to remove references to options
c     "biharmonic", "nlhmix", "sigmac" and "upperocean"
c
cwjm27aug03end
c-------------------------------------------------------------------------
c
#include "param.h"
#include "chmix.h"
#include "coord.h"
#include "grdvar.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"

      if ( am_const ) then


#ifdef consthmix
        write (stdout,'(5x,a16,e12.6)') ' hrz_visc: am = ',am

        do k=1,km
          do j=1,jmt
            do i=1,imt
              viscosity_1(i,j,k) = am
              viscosity_2(i,j,k) = am
            enddo
          enddo
        enddo
#endif
 
      else    ! am_const = .false.

        call create_horizontal_viscosity 

      endif
 

#ifdef consthmix

c
c     numerical horizontal viscous stability criterion is checked. 
c

      num = 1
      do j=1,jmtm1
      
      iklim = imt*km/100
        do i=1,imt
          dxdymn = min((dxu(i)*csu(j))**2,dyu(j)**2)

          do k=1,km
            visc_stb = ( dtuv / dxdymn )
     >                * (viscosity_1(i,j,k) + viscosity_2(i,j,k))
            if ( visc_stb .gt. p25 ) then

# ifdef taperhrzvd

              visc_stb = max(p25/visc_stb,taper_c) 
              viscosity_1(i,j,k) = visc_stb * viscosity_1(i,j,k)
              viscosity_2(i,j,k) = visc_stb * viscosity_2(i,j,k)

              if (num .eq. 1) then
                 write (stdout,90)
     $           '==>Warning(hrz_visc): to obey the lateral viscous '
     $ //        'criteria, "viscosity_1/_2" were tapered  '
                 num = 0
              endif
 
              if (iklim .ge. 0) then
              iklim = iklim - 1
              if (iklim .lt. 0) then
                 write (stdout,91) ' print limit exceeded for '
     $                        //   'latitude ', yu(j)
              else
                 write (stdout,
     $           '(4x,a12,f6.2,a3,i3,a15,f6.2,a3,i3,a11,f10.2,a3,i3)')
     $           'at latitude ',yu(j),' j=',j,'  at longitude '
     $,          xu(i),' i=',i,' and depth ',zt(k),' k=',k 
              endif
              endif

# else

              if (num .eq. 1) then
              write (stdout,90)
     $    '==>Warning(hrz_visc): lateral viscous criteria exceeded'
     $ //               ' for "viscosity_1/2". use a smaller "dtuv"'
     $ //               ' and/or "viscosity_1/2" '
              num = 0
              endif
 
              if (iklim .ge. 0) then
              iklim = iklim - 1
              if (iklim .lt. 0) then
                 write (stdout,91) ' print limit exceeded for '
     $                        //   'latitude ', yu(j)
              else
                 write (stdout,
     $           '(4x,a12,f6.2,a3,i3,a15,f6.2,a3,i3,a11,f10.2,a3,i3)')
     $           'at latitude ',yu(j),' j=',j,'  at longitude '
     $,          xu(i),' i=',i,' and depth ',zt(k),' k=',k
              endif
              endif
# endif
      
            endif
 
          enddo

        enddo

      enddo

# ifdef cyclic 
      do k=1,km
        do j=1,jmt
          viscosity_1(1,j,k)   = viscosity_1(imtm1,j,k)
          viscosity_1(imt,j,k) = viscosity_1(2,j,k)
          viscosity_2(1,j,k)   = viscosity_2(imtm1,j,k)
          viscosity_2(imt,j,k) = viscosity_2(2,j,k)
        enddo
      enddo
# endif

# ifdef taperhrzvd
      do k=1,km
        do i=1,imt
          viscosity_1(i,jmt,k) = viscosity_1(i,jmtm1,k)
          viscosity_2(i,jmt,k) = viscosity_2(i,jmtm1,k)
        enddo
      enddo
# endif

c
c     finally, search for topographic instabilities (based  on the  work of
c     Peter Killworth  ...  eqn 11 from ocean modeling nov 1987)
c

      if ( am_const ) then
        num   = 50
        do j=2,jmtm1
          dysq = dyt(j)**2
          do i=2,imtm1
            if (kmu(i+1,j-1) .ne. 0 .and. kmu(i+1,j) .ne. 0) then
             dxsq = (dxt(i)*cst(j))**2
             clix = viscosity_1(i,j,1) * dtuv / dxsq
             h1   = zw(kmu(i+1,j-1))
             h2   = zw(kmu(i+1,j))
             hx   = (c8*h1*h2/(h1+h2)**2 + dxsq/dysq)/(c4 + dxsq/dysq)
             if ( clix .ge. hx  .and.  num .ge. 0 ) then
               num = num - 1
               write (stdout,'(1x,a,        i4,a1,i4,a1)')
     $         '==>Warning(hrz_visc): Killworth topographic roughness'
     $ //      ' condition exceeded at location (i,j) = (',i+1,',',j,')'
               if (num .eq. 0) then
                 write (stdout,90)
     $           'hrz_visc: Killworth msgs terminated after   '
     $,          ' 50 cases were found                        '
               endif
             endif
            endif
          enddo
        enddo
      endif
 
c     rewind      (iutmp2)
c     write       (iutmp2) viscosity_1
c     write       (iutmp2) viscosity_2
c     call dumpit (iutmp1, '3d_horizontal_viscosity', 'binary')
c      write       (41,*)viscosity_1
c      write       (42,*)viscosity_2
c     close       (iutmp2)

CC     iutmp2 = 52
CC     rewind      (iutmp2)
CC     write       (iutmp2) viscosity_1
CC     write       (iutmp2) viscosity_2
CC     close       (iutmp2)

  90  format ((1x,a  ))
  91  format ((1x,a, F6.2  ))

#endif
      
      return
1100  format (/, '------------------------------------------------'
     $,          '------------------------',/ )
 
      end


      subroutine hrz_visc_diff_factors

c------------------------------------------------------------------------
c
c     computes the factors used in the horizontal viscous and diffusive
c     terms of the momentum and tracer equations, respectively.
c
c     written by: gokhan danabasoglu
c     date: july 30, 1998 
c
cwjm27aug03begin
c
c     modified by bill merryfield to remove references to options
c     "bbl_diff", "biharmonic" and  "sigmac"
c
cwjm27aug03end
c------------------------------------------------------------------------

#include "param.h"
#include "chmix.h"
#include "grdvar.h"
#include "scalar.h"

c
c     compute the eddy viscosity coefficients, also check for
c     viscous stability and taper these coefficients if necessary
c
      call hrz_visc

c
c     assign the horizontal eddy diffusivity coefficient, also check for
c     diffusive stability and compute the tapering coefficients if necessary 
c
      call hrz_diff

c
c     compute the viscous factors for momentum equations. 
c

      do n=1,n_visc_coef
        do j=1,jmt
          visc_coef(j,n) = c0
        enddo
      enddo
       
#ifdef consthmix

      do j=2,jmtm1
        visc_coef(j,1) = p5 * c8 *csur(j) * csur(j) 
        visc_coef(j,2) = p5 * cst(j+1)*dytr(j+1)*dyur(j)*csur(j) 
        visc_coef(j,3) = p5 * cst(j  )*dytr(j  )*dyur(j)*csur(j) 
        visc_coef(j,4) = (c1-tng(j)*tng(j)) / (radius*radius)
        visc_coef(j,5) = tng(j) * csur(j) / radius 
        visc_coef(j,6) = (tng(j) / radius)
     >                   * dyu2r(j)
        visc_coef(j,7) = csur(j) 
     >                   * dyu2r(j)
        visc_coef(j,8) = tng(j) * csur(j) / radius
        visc_coef(j,9) = csur(j) 
      enddo

# ifdef northpole
      visc_coef(jmtm1,9) = c0
# endif

#endif

c
c     compute the diffusive factors for tracer equations 
c
      do j=2,jmtm1
        bbt(j) = asubh*c8*cstr(j)*cstr(j)
        cct(j) = asubh*csu(j  )*dyur(j  )*dytr(j)*cstr(j)
        ddt(j) = asubh*csu(j-1)*dyur(j-1)*dytr(j)*cstr(j)
#ifdef taperhrzvd
        bbt(j) = bbt(j) * tapert(j)
        cct(j) = cct(j) * p5 * (tapert(j+1)+tapert(j  ))
        ddt(j) = ddt(j) * p5 * (tapert(j  )+tapert(j-1))
#endif
      enddo
          
      return
      end 

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG
 
c----------------------------------------------------------------------
c    $Id: var_hmix.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c----------------------------------------------------------------------
