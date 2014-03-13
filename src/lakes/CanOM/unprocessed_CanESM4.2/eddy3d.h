c====================== include file " eddy3d.h " =========================


c
c     3D variable used for vertical diffusion
c
c
c     WGL June 22/00 add in 3D vertical eddy diffusivity option 
c         ### Note address slab array as: fkph3d(i,k,j) ###
c
c     fkph3d - 3D array for storing read-in eddy diffusivities.
c
      common /coef3d/ fkph3d(imt,km,jmt)    
      real            fkph3d
c 
c--------------------------------------------------------------------------
