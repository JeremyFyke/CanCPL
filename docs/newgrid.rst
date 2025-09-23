Creating a restart for a new ocean grid
=======================================

This document describes the bootstrap method used to generate the initial conditions for the AGCM when introducing a new
NEMO configuration (i.e. Anything other than ORCA1, eORCA025, and eORCA1). This document assumes that the user has a
general knowledge of running CanESM5.

1. Create a new CanESM5 run in the typical way
2. Modify canesm.cfg with the following
   - Update ``CanNEMO_CONFIG`` to the new configuration
   - Update the runmode to ``CanESM-init``
   - ``debug=on`` to make sure the run directory is retained when the model crashes
3. Run the model in the normal way. The model will likely crash at the end of the first timestep. This is expected
   because the ocean and atmosphere do not agree on the land mask.
4. Navigate to the run directory under ``$CCRNTMP``
5. Copy the ``cpl_fland_info.nc`` file in the directory to a temporary scratch directory
6. From the ``cpl_fland_info.nc`` file create a new file that contains the variable ``SRCF`` which is fraction of ocean in each
   grid cell.

   a. Use python, ncks, etc. to calculate ``1-FLND`` and create a new netCDF file with the variable ``SRCF``

       $ ncap2 -s "SRCF=1-fland_cpl" cpl_fland_info.nc cpl_srcf.nc

   b. use ``ncks`` to expand the ``lon`` dimension to account for the longitudinal cycle. 

       $ ncks -h -O --msa_usr_rdr -d lon,0,127 -d lon,0 cpl_srcf.nc cpl_srcf.nc

   c. Use ``nc2ccc`` to convert this file to a CCCma-style file

       $ nc2ccc var=SRCF cpl_srcf.nc t63_to_eorca1_i_fland_caspian

7. ``save`` the new ``SRCF`` file
8. Update ``CanESM_source_link/CONFIG/ESM/model_run_basefile_defaults.cfg``

    a. Change ``maskfile`` to the saved file with ``SRCF``

9. After all these changes, run the model again. This will run for a year and create a new useable restart.





