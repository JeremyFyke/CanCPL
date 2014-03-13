c      WGL August 21, 2006
c      pfromk - look-up table of pressure (dbar) by depth level.
c      This is used to replace the earlier MOM/NCOM assumption that
c      pressure in mbars = meters deep
c      Variable pfromk is based on global mean profile of TEMP and SALT.

       common /dencoe/ pfromk(km)
       real pfromk

