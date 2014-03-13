c====================== include file "switch.h" ========================
c
c     All time dependent decisions are made in time manager "tmngr.F"
c     and communicated elsewhere in the model via logical switches, 
c
c                   ***  EXCEPT ***
c
c     when NCOM is run in coupled mode. Then, the flux-coupler 
c     has the option to send a signal to write history and/or
c     restart files at the end of the day.  See sflx for details.
c
c     Changes from MOM 1.1:
c
c     - Base all time-dependent decisions on "itt" number of time steps.
c       In MOM 1.1, all time-dependent decisions are based on "days"
c       number of days. (Some MOM1.1 switches have been replaced by
c       timestep-number counterparts; former names are noted in 
c       parentheses)
c
c     - Remove references to "snaps" and "snapsts"
c
c     - Include "nflux" for communication with flux coupler 
c
c
c     Inputs: (set through namelist)
c
c     nmix    = number of time steps between time step mixing
c               to damp leap frog time splitting
c
c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c     acor    = (>0, 0) = (implicit, explicit) treatment of coriolis
c               term
c     eb      = (false,true) implies (forward, euler backward) mixing
c               time step
c
c
c     outputs: (set in tmngr.F)
c
c     the following logical switches are set within "tmngr" every
c     time step based on the above requirements.
c
c     eots    = true at the end of a time step (always true, except for 
c               the first pass of an euler backward time step)
c
c     mixts           = (false,true) = (do not do) do mixing timestep
c                                       based on "nmix"
c     mxpas2          = (false,true) = (do not do) do 2nd pass of a mixing
c                                       timestep (if "eb" = true.), 
c                                       set in ocean.F
c     last            = (false,true) = (do not, do) stop the integration 
c                                       when this time step completes; 
c
c     first            = (false,true) = when it (is not,is) the first
 
      logical mixts , mxpas2, eb, last, init, first, miom, eots 
 
c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c     common /switch/ nmix, acor

      common /switch/ nmix 
     $,               mixts, mxpas2, last
     $,               init  ,  first , eb    ,  miom,  eots          
      integer         nmix  
c--------------------------------------------------------------------------
c    $Id: switch.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
