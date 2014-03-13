#include "CPP_I"
#include "CPP_I_ocean"
#ifdef coupler_ghg
      subroutine ghg_split(scenario, iuco2, iuch4, iun2o,
     &                     iucfc11, iucfc12)
c===================================================================
c Read a scenario file and split it into component files containing
c CO2, CH4, N2O, CFC11 and CFC12. These files will be attached to
c units iuco2, iuch4, iun2o, iucfc11 and iucfc12 on return and
c each of these individual files will be positioned at the start
c of the file.
c     Larry Solheim Dec, 2008
c==================================================================

      implicit none

      !--- File name of file containing all GHG constituents
      !--- for the desired scenario
      character(*) scenario
      integer iuco2, iuch4, iun2o, iucfc11, iucfc12

      !--- local
      integer, parameter :: maxx = _MAXX_  !--- defined in CPP_I_coupler
      integer, parameter :: iughg=790    !--- unit attached to scenarios file
      integer :: ios, nc4to8
      logical :: ok
      real :: wrk(maxx)

      !--- cccma io buffer
      integer :: ibuf,idat
      common /icom/ ibuf(8),idat(maxx)

      !--- Open the scenario file for reading
      open(iughg,file=trim(scenario),form='unformatted',iostat=ios)
      if (ios.ne.0) call xit('GHG_SPLIT',-1)
      rewind(iughg)

      !--- open individual GHG constituents files for writing
      !--- overwrite any existing copies
      open(iuco2,file='GHG_CO2',form='unformatted')
      rewind iuco2
      open(iuch4,file='GHG_CH4',form='unformatted')
      rewind iuch4
      open(iun2o,file='GHG_N2O',form='unformatted')
      rewind iun2o
      open(iucfc11,file='GHG_CFC11',form='unformatted')
      rewind iucfc11
      open(iucfc12,file='GHG_CFC12',form='unformatted')
      rewind iucfc12

      ok=.true.
      do while (ok)
        !--- Read a record from the scenario file
        call getfld2(iughg,wrk,-1,-1,-1,-1,ibuf,maxx,ok)
        if (.not.ok) exit

        !--- write it to the appropriate constituent file
        if (ibuf(3).eq.nc4to8(" CO2")) then
          call putfld2(iuco2,wrk,ibuf,maxx)
        else if (ibuf(3).eq.nc4to8(" CH4")) then
          call putfld2(iuch4,wrk,ibuf,maxx)
        else if (ibuf(3).eq.nc4to8(" N2O")) then
          call putfld2(iun2o,wrk,ibuf,maxx)
        else if (ibuf(3).eq.nc4to8("CF11")) then
          call putfld2(iucfc11,wrk,ibuf,maxx)
        else if (ibuf(3).eq.nc4to8("CF12")) then
          call putfld2(iucfc12,wrk,ibuf,maxx)
        endif
        !--- Ignore any records that do not contain a GHG constituent
      enddo

      close(iughg)

      !--- On return all ghg scenario files will be open and positioned
      !--- at the start of the file
      rewind iuco2
      rewind iuch4
      rewind iun2o
      rewind iucfc11
      rewind iucfc12
      end
#endif
