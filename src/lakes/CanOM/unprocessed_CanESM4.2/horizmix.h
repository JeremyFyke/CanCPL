c     WGL Oct 28/05 add WM's tconmed variable
c                   for use in ewmix3

c     WGL Jan 4, 2001 : horizmix.h
c                       (for CPP_I option "ewmix2")

c     nmedmx : number of levels for Atl-Med mixing

c     imedmx : "i" location for Med side of mixing
c     jmedmx : "j" location for Med side of mixing
c     iatlmx : "i" location for Atl side of mixing
c     jatlmx : "j" location for Atl side of mixing
c     tconmed: time constant for Atl - Med mixing

      common /ammix/ nmedmx,   imedmx,   jmedmx,   iatlmx,  jatlmx,
     &               tconmed
      integer        nmedmx,   imedmx,   jmedmx,   iatlmx,  jatlmx
      real           tconmed

