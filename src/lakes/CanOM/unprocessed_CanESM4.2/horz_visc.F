#include "CPP_I"
#include "CPP_I_ocean"

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL Aug_08_2005_start
c         New section added from Bill Merryfield's MBBmod

      subroutine create_horizontal_viscosity

#ifdef consthmix

c-------------------------------------------------------------------------
c
c     create the default, spatially varying, three-dimensional eddy 
c     viscosity coefficient arrays. For now, this subroutine is most 
c     appropriate for "consthmix" option.
c
c     we use the following form for the viscous terms in the momentum
c     equations (shown here in Cartesian coordinates for simplicity):
c
c        U_t = ... + ("viscosity_1" U_x)_x + ("viscosity_2" U_y)_y
c        V_t = ... + ("viscosity_2" V_x)_x + ("viscosity_1" V_y)_y,
c
c     where "viscosity_1" and "viscosity_2" are ("imt","jmt","km") 
c     arrays. Contrary to the conventional, single value of the eddy 
c     viscosity coefficient used in the earlier versions of the model,
c     the model now allows the use of two, spatially varying, 3-d
c     viscosity coefficients. 
c
c     the present forms of "viscosity_1" and "viscosity_2" are:
c
c     "viscosity_1" = 0.5 * visc_vel_scale(z) * max(dx,dy)
c
c     "viscosity_2" = max( bu, bv)
c
c     where
c        bu  = visc_const_1 * ( 1 + visc_const_2 
c             * ( 1 + cos( 2*yu(j)/radian + pi ) ) )
c        bv  = visc_const_3 * beta_f(y) * dx^3
c             * exp( - (visc_const_4 * distance)^2 )
c
c     also
c        beta_f         (y)     = 2 * omega * csu(j) / radius
c        distance       (x,y,z) = actual distance to "visc_const_5" points
c                                 west of the nearest western boundary
c        dx             (x,y)   = dxu(i) * csu(j)          
c        dy             (y)     = dyu(j)
c        visc_vel_scale (z)     = 100.0 * exp(-zt(k)/visc_vel_scale_length)
c        visc_vel_scale_length  = e-folding scale ( = 1500.0e2 cm)
c                                 (defined in "blkdta.F")
c        yu(y)                  = latitude of "u/v" grid points in degrees
c
c     and "visc_const_#" are constants defined in "blkdta.F". note that
c     "visc_const_1" and "visc_const_4" have dimensions of cm^2/s and
c     1/cm, respectively. Also, "visc_const_5" is an INTEGER.
c
c     the viscous stability check and tapering (if "taperhrzvd" defined)
c     are performed in "hrz_visc".
c        
c     written by: gokhan danabasoglu
c     date: july 30, 1998
c     modified by W.G. Large august 25, 1998
c
cwjm27aug03begin
c
c     modified by bill merryfield to remove references to option
c     "sigmac"
c
cwjm27aug03end
c-------------------------------------------------------------------------      

#include "param.h"
#include "chmix.h"
#include "coord.h"
#include "grdvar.h"
#include "levind.h"
#include "scalar.h"

c     define local arrays

      dimension beta_f(jmt), distance(imu), iwp(imu),
     >          nearest_western_point(imu)

c     local data

      data distance_max  / 1.0e10 /      ! maximum distance in cm

c     initialize viscosity arrays

      do k=1,km
        do j=1,jmt
          do i=1,imt
            viscosity_1(i,j,k) = c0
            viscosity_2(i,j,k) = c0
          enddo
        enddo
      enddo

c     compute "beta_f"

      do j=1,jmt
        beta_f(j) = c2 * omega * csu(j) / radius
      enddo

c     start of the main loop

      do k=1,km

        visc_vel_scale = 100.0 * exp(-zt(k)/visc_vel_scale_length)

        do j=1,jmtm1

c     first determine the distance to the nearest western boundary

c     initialize some variables

          ncount = 0
          do i=1,imu
            distance(i)              = distance_max
            iwp(i)                   = 0
            nearest_western_point(i) = 0 
          enddo

c     index of the nearest western boundary

          do i=1,imum1
            if ( (kmu(i,j) .lt. k)  .and.  (kmu(i+1,j) .ge. k) ) then
              ncount      = ncount + 1
              iwp(ncount) = i 
            endif
          enddo

          if ( ncount .gt. 0 ) then
            do n=1,ncount-1
              is = iwp(n)
              ie = iwp(n+1) - 1
              do i=is,ie
                nearest_western_point(i) = is
              enddo
            enddo
# ifdef cyclic
            do i=1,imu
# else
            do i=iwp(ncount),imu
# endif
              if ( nearest_western_point(i) .eq. 0 ) 
     >             nearest_western_point(i) = iwp(ncount)
            enddo
          endif

c     now compute the actual distance to "visc_const_5" points
c     west of the nearest western boundary 
 
          fxa = csu(j)*radius/radian
          do i=1,imu
            index = nearest_western_point(i)
            if ( index .ne. 0 ) then
              indexo = index + visc_const_5
              indexc = indexo - imtm2
              if ( ( i .ge. index  .and.  i .le. indexo ) .or.
     >             ( i .le. indexc ) ) then
                distance(i) = c0
              elseif ( i .gt. indexo ) then
                distance(i) = (xu(i)-xu(indexo)) * fxa
              elseif ( indexc .gt. 0  .and.  i .gt. indexc
     >                 .and.  i .lt. index ) then
                distance(i) = (xu(i)-xu(indexc)) * fxa
              elseif ( indexc .le. 0  .and.  i .lt. index
     >                 .and.  i .lt. indexo ) then
                distance(i) = ( (xu(imtm1)-xu(indexo))
     >                        + (xu(i)-xu(1)) ) * fxa
              else
                write (stdout,9000)
     >           ' ==> Error (create_horizontal_viscosity):       '
     >,          '           "distance" is not set properly.      '
 9000           format (/,(1x,a80))
                stop
              endif
            endif
          enddo

c     finally compute the viscous coefficients

          do i=1,imu
            fxa = dxu(i) * csu(j)
            viscosity_1(i,j,k) = p5 * visc_vel_scale * max(fxa,dyu(j))
            bu  = visc_const_1 * ( c1 + visc_const_2 
     >           * ( c1 + cos((c2*yu(j)/radian)+pi) ) )
            bv  = visc_const_3 * beta_f(j) * (fxa**3)
            fxb = visc_const_4 * distance(i)
            bv  = bv * exp( - fxb * fxb )
            viscosity_2(i,j,k) = max(bu, bv)
 
c------------------------------------------------------------------
c     Ensure viscosity_2 never exceeds viscosity_1
c------------------------------------------------------------------
            viscosity_1(i,j,k) = max(viscosity_1(i,j,k),
     $                               viscosity_2(i,j,k))
 
          enddo

# ifdef cyclic

c     make sure that "cyclic" boundary conditions are satisfied

          viscosity_1(1,j,k)   = viscosity_1(imtm1,j,k)
          viscosity_1(imt,j,k) = viscosity_1(2,j,k)
          viscosity_2(1,j,k)   = viscosity_2(imtm1,j,k)
          viscosity_2(imt,j,k) = viscosity_2(2,j,k)
# endif

        enddo

# ifdef northpole
        do i=1,imu
          viscosity_1(i,jmt,k) = viscosity_1(i,jmtm1,k)
          viscosity_2(i,jmt,k) = viscosity_2(i,jmtm1,k)
        enddo
# endif

      enddo

#endif

      return
      end

c     WGL Aug_08_2005_end
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c--------------------------------------------------------------------------
c     $Id: horz_visc.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
