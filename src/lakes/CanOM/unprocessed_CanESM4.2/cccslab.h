c
c---------------------------------------------------------------------
c     "sdisk" is the simulated disk using memory
c---------------------------------------------------------------------
c
      integer, parameter :: nsl=nslab*jmt, ntb=ntlev*nsl, ntsdsk=3

      common /big/ sdisk(ntb)
      real         sdisk

#ifdef slab_equiv
      real slabda(imt,km,nvar,ntsdsk,jmt)

      equivalence (slabda,sdisk)
#endif
