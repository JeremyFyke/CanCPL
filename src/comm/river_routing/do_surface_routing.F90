!>\file
!>\brief Brief description of the routine purpose.
!!
  subroutine do_surface_routing(going_in,coming_out,previous_depth, &
                              cur_slope,cur_distance,previous_going_in, &
                              cur_depth, vel,cur_width,dtcoup, manningsn)

      implicit none 

      real, intent(in) :: going_in !< Variable description\f$[units]\f$
      real, intent(inout) :: coming_out !< Variable description\f$[units]\f$
      real, intent(in) :: previous_depth !< Variable description\f$[units]\f$
      real, intent(in) :: cur_slope !< Variable description\f$[units]\f$
      real, intent(in) :: cur_distance !< Variable description\f$[units]\f$
      real, intent(in) :: previous_going_in !< Variable description\f$[units]\f$
      real, intent(inout) :: cur_depth !< Variable description\f$[units]\f$
      real, intent(inout) :: vel !< Variable description\f$[units]\f$
      real, intent(in) :: cur_width !< Variable description\f$[units]\f$
      real, intent(in) :: dtcoup !< Variable description\f$[units]\f$
      real, intent(in) :: manningsn
!==================================================================
! physical (adjustable) parameters
!==================================================================

      real :: width
      real :: time_step
      real :: multiplier
      real, dimension(5000) :: inflow
      real, dimension(5000) :: depth
      real :: d1
      real :: d2
      real :: rhs
      real :: rhs2
      real :: river_distance

      integer :: nsteps
      integer :: n
      real :: meandering
      parameter(meandering=1.4)

      width = cur_width
      if(width.lt.10.0)width=10.0

      !  TAKE INTO ACCOUNT THE MEANDERING OF THE RIVER CHANNEL  
      river_distance = cur_distance *1.40

      ! TODO: This part of the code was the old one using the T63 resolution. 
      ! It is here as a reference. 
      ! For now the value of nsteps is fixed to 20 which was found to be stable 
      !  with the offline scheme.
      ! This fixed step should be changed in the future.

      !  FOR STABLE SOLUTION OF THE FORWARD DIFF. EXPLICIT EQN. 
      !  DELTAT/(DISTANCE.WIDTH) MUST BE LESS THAN ABOUT 0.0004 (I FOUND THIS)
      !  AND THEREFORE WE CAN USE THIS TO DETERMINE THE TIME STEPS WE
      !  WILL USE OVER A PERIOD OF A DAY
      ! time_step = 0.0004*river_distance*width
      ! nsteps = (nint(dtcoup/time_step) + 1)

      ! !  HOWEVER, JUST TO BE ON THE SAFER SIDE LETS FIX THE NSTEPS
      ! !  TO A MINIMUM OF 10
      ! if(nsteps.lt.10)nsteps=10

      ! !  BUT DO NOT LET THE NSTEPS INCREASE BEYOND 300
      ! if(nsteps.gt.300)nsteps = 300

      nsteps = 20
      time_step = dtcoup/real(nsteps) 
      multiplier = time_step/(river_distance*width)

      !  INTERPOLATE INFLOW FOR ALL TIME STEPS BETWEEN GOING_IN AND
      !  PREVIOUS_GOING_IN. IF WE HAVE 5 TIME STEPS IN A COUPLING FREQUENCY, THAT 
      !  MEANS WE NEED TO INTERPOLATE 4 VALUES IN BETWEEN PREVIOUS_GOING_IN AND
      !  GOING_IN
      inflow(1) = previous_going_in
      inflow(nsteps+1) = going_in

      do n = 2,nsteps
            inflow(n)=((going_in-previous_going_in)*((n-1.)/ nsteps))+previous_going_in
      enddo

      !  NOW WE GO THRU ALL THE TIME STEPS AND FIND THE DEPTH
      !  OF FLOW AT NSTEPS+1 TIME STEP, WHICH IS THE
      !  DEPTH WE WILL USE TO FIND OUTFLOW

      depth(1) = previous_depth

      do n = 2,(nsteps+1)
            d1 = depth(n-1)

            if (d1 .lt. 1.e-20) d1 = 0.
                  rhs2 = ((width**(5./3.))*(d1**(5./3.))* &
                  (cur_slope**(0.5)))/(manningsn*((width+2*d1)**(2./3.)))    
                  rhs = multiplier*(inflow(n-1)-rhs2)
                  depth(n) = depth(n-1) + rhs

            if (depth(n).lt.0.0)then 
            !   WRITE(*,'(A,I0,A,I0)', advance='no') ' Grid:', I,'-', J    

                  write(*,*)' -VE FLOW DEPTH'
                  call           XIT('DO_SURFACE_ROUTING',-1) 
            endif
      enddo

      !  NOW WE USE THE FINAL DEPTH TO FIND OUTFLOW
      d2 = depth(nsteps+1)
      cur_depth = d2

      vel = (1/manningsn)*(cur_slope**0.5)*(((width*d2)/(width+2*d2))**(2./3.))
      coming_out = vel*(width*d2)

      !  D2 SHOULD NOT BE -VE, DEPTH CANNOT BE -VE, IF THAT HAPPENS
      !  THEN EXIT

      if (d2.lt.0.0) call                  XIT('DO_SURFACE_ROUTING',-2) 

  return
  end
!> \file
