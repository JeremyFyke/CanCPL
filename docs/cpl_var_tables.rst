CanCPL variable tables
======================

Definitions
-----------
**Field Sent**: Names of fields before the regrid; received from the component models.
The first entry is the name used in the coupler; the second is the name used in the component model.
Currently, there may be multiple entries for a given field, if the field has multiple destination fields it affects. Later work will reformat the table so that cells can span multiple rows where needed. 
**TODO: add component internal names and review!**

**Field Received**: names of fields after the regrid; passed to the component models. **TODO: add component internal names**

**Field Description**: CanCPL's internal description of the field.

**Rep Area**: Area that the field represents, mainly for flux units in mixed land/ocean/sea ice grid cells. E.g. does m\ :sup:`-2` mean per *total* cell area or per *ocean-only* area?
**needs review from nemo/canam experts!**

 * C = complete area of grid cells (land, open ocean, and sea ice)
 * OI = full non-land component of grid cells (open ocean and sea ice)
 * O = open ocean component of grid cells
 * I = sea ice compoment of grid cells 

**Sign**: For fluxes. Refers to whether positive values are flux into or out of the ocean/atmosphere. **I think? Needs review!**

**Units**: Physical units of the field. A "1" indicates a unitless quantity.

**Time Avg**: Whether the field is passed to/from the component model as a time average
or instantaneous value. **needs review from nemo/canam experts!**

**Pre-proc**: 
Transformations performed on fields before the regrid. The resulting field is the quantity that actually enters the ESMF FieldRegrid operation.
A blank cell under **Pre-proc** indicates that the **Field Sent** is remapped directly.

**Remap Options**: 
flags and options passed to the ESMF FieldRegrid objects. 
 * short hand for the regrid method:

   * cv = conservative
   * cv2 = conserve_2nd
   * bl = bilinear
   * blv = bilinear_vec

 * fracarea (fractional area) refers to the normalization type 

 * src mask and dst mask refer to application of a land/ocean mask to the src grid or dst grid. In most cases, it is applied to the ocean grid, if any. 

 * dyn mask: 

**Post-proc**: Transformations performed on fields after the regrid.

**Destination**: 
corresponding names of fields after the regrid; passed to the component models. 
Note that some **Fields Sent** have multiple **Destination** entries. Transformations and remap settings may differ with destination.  
**add component internal names**

**Source**: Corresponding names of fields before the regrid; received from the component models. **add component internal names**

**Namelist Param**: For NEMO fields. The namelist parameter and value that configure the treatment of the field on the NEMO side. 
See ``namelist_cfg`` and ``namelist_ref``.

.. _heat-budget:

Heat budget correction
----------------------

`Source code for heat budget correction. <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1276>`_

Heat budget (:math:`E-P-R`) is calculated and the excess (deficit) is added to (subtracted from) O_QnsMix. 

The spatially resolved energy budget is given by :math:`E-P-R=Q_{\mathrm{snow}} + Q_{\mathrm{rof}} + Q_{\mathrm{water}}`,
where:

:math:`Q_{\mathrm{snow}}` = -1 * :math:`C_P` * min(0, O_TepIce - 273.15) * OTotSnow,

:math:`Q_{\mathrm{rof}}` = -1 * :math:`C_P` * max(0, O_SSTSST - 273.15) * O_Runoff,

:math:`Q_{\mathrm{water}}` = -1 * :math:`C_P` * max(0, O_SSTSST - 273.15) * (OTotEvap - OTotRain),

and the specific heat of ocean is :math:`C_P` = 3991.86795711963 J K\ :sup:`-1` kg\ :sup:`-1`. The result is 
integrated over the grid as 

:math:`Q_{\mathrm{global}}` = :math:`\sum (E - P -R )` * e1t * e2t * tmask. 
 
We then compute the temperature change needed to zero the heat flux due to :math:`E-P-R`, which is

:math:`\Delta T_{\mathrm{global}}` = :math:`Q_{\mathrm{global}}/C_P` * :math:`\sum` (OTotRain + OTotEvap)

Finally the quantity :math:`Q_{\mathrm{corr}}` is added to O_QnsMix:

:math:`Q_{\mathrm{corr}}` = :math:`C_P \Delta T_{\mathrm{global}}` * (OTotRain + OTotEvap). 

.. _river-route:

River routing process
---------------------

ROF_atm_{YY} and ROFO_atm_{YY} are regridded from Yin/Yang grids to the river grid. 
This is a conservative, fractional area remap, with no masking. As with other remaps 
from Yin/Yang, the resulting field (on the river grid) is taken as the sum of yin and 
yang components, divided by the seam correction. At this point, negative values are 
set to zero. 

The resulting fields, ``total_runoff`` and ``overland_runoff``, are passed to the 
``river_routing`` subroutine, which returns a flux into the oceans, ``output_ocean_flux``.
Finally, ``output_ocean_flux`` is remapped from the river grid to the eORCA grid, using 
conservative and fractional area options and destination (ocean) masking. 


Fields sent by CanAMg
---------------------
.. list-table:: 
   :header-rows: 1

   * - Field Sent
     - Field Description
     - Rep Area
     - Sign
     - Units
     - Grid
     - Time Avg
     - Pre-proc
     - Remap Options
     - Post-proc
     - Destination
     - Comments
   * - | UFSO_atm_{YY}
       | UFSOROL
     - Zonal Atm-Ocn Wind Stress
     - O
     - pos up
     - N m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - -1*UFSO_atm_{YY}
     - | blv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_OTaux1
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L663>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | VFSO_atm_{YY}
       | VFSOROL
     - Meridional Atm-Ocn Wind Stress
     - O
     - pos up
     - N m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - -1*VFSO_atm_{YY}
     - | blv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_OTauy1
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L678>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | UFSI_atm_{YY}
       | UFSIROL
     - Zonal Atm-Ice Wind Stress
     - I
     - pos up
     - N m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - -1*UFSI_atm_{YY}
     - | blv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_ITaux1
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L693>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | VFSI_atm_{YY}
       | VFSIROL
     - Meridional Atm-Ice Wind Stress
     - I 
     - pos up
     - N m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - -1*VFSI_atm_{YY}
     - | blv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_ITauy1
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L708>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | ROF_atm_{YY}
       | ROFROL
     - Total Runoff in land
     - OI
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - :ref:`river-route`
     - | cv, fracarea, src mask = F
       | dst mask = F (riv),
       | dst mask = T (ocn), dyn mask = F
     - River spreading process
     - O_Runoff
     - 
   * - | ROFO_atm_{YY}
       | ROFOROL
     - Surface Runoff in land
     - OI
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - :ref:`river-route`
     - | cv, fracarea, src mask = F
       | dst mask = F (riv),
       | dst mask = T (ocn), dyn mask = F
     - River spreading process
     - O_Runoff
     - 
   * - | FSGO_atm_{YY}
       | FSGOROL
     - Solar Flux over Ocean
     - O
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - | (1-SICN_atm_{YY})*FSGO_atm_{YY} 
       | + SICN_atm_{YY}*FSGI_atm_{YY};
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_QsrMix
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L753>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | FSGO_atm_{YY}
       | FSGOROL
     - Solar Flux over Ocean
     - O
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - | (1-SICN_atm_{YY})*(BEGO_atm_{YY}-FSGO_atm_{YY})
       | + SICN_atm_{YY}*(BEGI_atm_{YY}-FSGI_atm_{YY})
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | (yin + yang) / seam correction
       | :ref:`heat-budget`
     - O_QnsMix
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L811>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | FSGI_atm_{YY}
       | FSGIROL
     - Solar Flux over Sea Ice
     - I 
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - 
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_QsrIce
     - | Source code links: `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | FSGI_atm_{YY}
       | FSGIROL
     - Solar Flux over Sea Ice
     - I
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - | (1-SICN_atm_{YY})*FSGO_atm_{YY} 
       | + SICN_atm_{YY}*FSGI_atm_{YY}
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_QsrMix
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L753>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | FSGI_atm_{YY}
       | FSGIROL
     - Solar Flux over Sea Ice
     - I 
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - BEGI_atm_{YY} - FSGI_atm_{YY}
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_QnsIce
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L775>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | FSGI_atm_{YY}
       | FSGIROL
     - Solar Flux over Sea Ice
     - I 
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - | (1-SICN_atm_{YY})*(BEGO_atm_{YY}-FSGO_atm_{YY})
       | + SICN_atm_{YY}*(BEGI_atm_{YY}-FSGI_atm_{YY})
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | (yin + yang) / seam correction
       | :ref:`heat-budget`
     - O_QnsMix
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L753>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | PMSL_atm_{YY}
       | PMSLROL
     - Mean Sea Level Pressure
     - C
     - N/A
     - hPa
     - Yin/Yang
     - Avg
     - 100 * PMSL_atm_{YY}
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_MSLP
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1219>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | SWMX_atm_{YY}
       | SWAROL
     - 10 meter wind
     - C
     - N/A
     - m s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - 
     - | blv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_Wind10
     - | Source code links: `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | CO2_atm_{YY}
       | XSRFROW(:,iCO2)
     - CO2 Concentration (from ATM)
     - C
     - N/A
     - ppm
     - Yin/Yang
     - Avg
     - | co2_mmr2ppm*CO2_atm_{YY}
       | where co2_mmr2ppm = 10\ :sup:`6` * 28.97/44.0
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_AtmCO2
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1204>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | BEGO_atm_{YY}
       | BEGOROL
     - Total Heat Flux over ocean
     - O
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - | (1-SICN_atm_{YY})*(BEGO_atm_{YY}-FSGO_atm_{YY})
       | + SICN_atm_{YY}*(BEGI_atm_{YY}-FSGI_atm_{YY})
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | (yin + yang) / seam correction
       | :ref:`heat-budget`
     - O_QnsMix
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L753>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | BWGO_atm_{YY}
       | BWGOROL
     - Ocean Freshwater Budget (P-E)
     - O
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - | RAIN_atm_{YY} + SNOW_atm_{YY} - (BWGI_atm_{YY}
       | * SICN_atm_{YY} + BWGO_atm_{YY} * (1-SICN_atm_{YY}))
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - OTotEvap
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L874>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | RAIN_atm_{YY}
       | RAINROL
     - Total liquid precipitation
     - C 
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - 
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | (yin + yang) / seam correction
       | Negative values set to zero
     - OTotRain
     - | Source code links: `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | RAIN_atm_{YY}
       | RAINROL
     - Total liquid precipitation
     - C
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - | RAIN_atm_{YY} + SNOW_atm_{YY} - (BWGI_atm_{YY}
       | * SICN_atm_{YY} + BWGO_atm_{YY} * (1-SICN_atm_{YY}))
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - OTotEvap
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L874>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | RAIN_atm_{YY}
       | RAINROL
     - Total liquid precipitation
     - C
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - | RAIN_atm_{YY} + SNOW_atm_{YY}
       | - BWGI_atm_{YY}
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - OIceEvap
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L907>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | SNOW_atm_{YY}
       | SNOWROL
     - Total solid precipitation
     - C
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - 
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | (yin + yang) / seam correction
       | Negative values set to zero
     - OTotSnow
     - | Source code links: `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | SNOW_atm_{YY}
       | SNOWROL
     - Total solid precipitation
     - C
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - | RAIN_atm_{YY} + SNOW_atm_{YY} - (BWGI_atm_{YY}
       | * SICN_atm_{YY} + BWGO_atm_{YY} * (1-SICN_atm_{YY}))
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - OTotEvap
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L874>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | SNOW_atm_{YY}
       | SNOWROL
     - Total solid precipitation
     - C
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - | RAIN_atm_{YY} + SNOW_atm_{YY}
       | - BWGI_atm_{YY}
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - OIceEvap
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L907>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | BWGI_atm_{YY}
       | BWGIROL
     - Sea Ice Freshwater Budget (P-E)
     - I 
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - | RAIN_atm_{YY} + SNOW_atm_{YY} - (BWGI_atm_{YY}
       | * SICN_atm_{YY} + BWGO_atm_{YY} * (1-SICN_atm_{YY}))
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - OTotEvap
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L874>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | BWGI_atm_{YY}
       | BWGIROL
     - Sea Ice Freshwater Budget (P-E)
     - I
     - pos down 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - Yin/Yang
     - Avg
     - | RAIN_atm_{YY} + SNOW_atm_{YY}
       | - BWGI_atm_{YY}
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - OIceEvap
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L907>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | BEGI_atm_{YY}
       | BEGIROL
     - Total Heat Flux over sea ice
     - I
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - BEGI_atm_{YY} - FSGI_atm_{YY}
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - (yin + yang) / seam correction
     - O_QnsIce
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L775>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | BEGI_atm_{YY}
       | BEGIROL
     - Total Heat Flux over sea ice
     - I
     - pos down
     - W m\ :sup:`-2`
     - Yin/Yang
     - Avg
     - | (1-SICN_atm_{YY})*(BEGO_atm_{YY}-FSGO_atm_{YY})
       | + SICN_atm_{YY}*(BEGI_atm_{YY}-FSGI_atm_{YY})
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | (yin + yang) / seam correction
       | :ref:`heat-budget`
     - O_QnsMix
     - | Source code links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L811>`_,
       | `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_
   * - | SLIM_atm_{YY}
       | SLIMROL
     - | Non-solar sensitivity to 
       | temp over sea ice (dQns/dT)
     - I
     - N/A
     - W m\ :sup:`-2` K\ :sup:`-1`
     - Yin/Yang
     - Avg
     - 
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = T
     - (yin + yang) / seam correction
     - O_dQnsdT
     - | Source code links: `Post-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/1db87e1573adf3da7ed634738045a6445b62b372/src/comm/field_ops.F90#L1483>`_

Note:
All fields above require a seam correction which takes the remapped Yin and Yang fields
and combines them in the overlapping regions using Goddard weights. After each field is 
remapped from YY onto the ocean grid, a second set of remappings of GMSK_atm_{YY} is 
performed to calculate the seam correction. The resulting ocean field 
is then 

{field}_orca = ({field}_from_yin + {field}_from_yang) / seam_correction.

Fields received by CanAMg
-------------------------
.. list-table:: 
   :header-rows: 1

   * - Field Received
     - Field Description
     - Rep Area 
     - Sign
     - Units
     - Grid
     - Time Avg
     - Post-proc
     - Remap Options
     - Pre-proc
     - Source
     - Comments
   * - | GT_atm_{YY}
       | GTROW
     - Ground Temperature 
     - O
     - N/A
     - K
     - Yin/Yang
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - 
     - O_SSTSST
     - 
   * - | GTIO_atm_{YY}
       | ??
     - | Ground Temperature 
       | over the sea-ice 
     - I
     - N/A
     - K
     - Yin/Yang
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = T
     - 
     - O_TepIce
     - 
   * - | SIC_atm_{YY}
       | SICROW
     - Sea Ice Thickness
     - OI
     - N/A
     - kg m\ :sup:`-2`
     - Yin/Yang
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - Negative values set to 0
     - OIceTck
     - 
   * - | SICN_atm_{YY}
       | SICNROW
     - Sea Ice Fraction
     - OI
     - N/A
     - 1
     - Yin/Yang
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - Negative values set to 0
     - OIceFrc
     - 
   * - | SNO_atm_{YY}
       | SNOROT
     - Snow Thickness
     - OI
     - N/A
     - kg m\ :sup:`-2`
     - Yin/Yang
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - | OSnwTck/OIceFrc where OIceFrc > 0
       | 0 where OIceFrc <= 0
       | Negative values set to 0
     - | OSnwTck
       | OIceFrc
     - 
   * - | CO2flx_atm_{YY}
       | FCOOROW
     - CO2 Flux (from Ocn)
     - OI
     - pos down?
     - kg CO\ :sub:`2` m\ :sup:`-2` s\ :sup:`-1`  
     - Yin/Yang
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - -1*O_CO2FLX*0.044011
     - O_CO2FLX
     -     

Other CanAMg fields needed by CanCPL 
------------------------------------
.. list-table:: 
   :header-rows: 1

   * - Field Sent
     - Field Description
     - Rep Area
     - Sign
     - Units
     - Grid
     - Time Avg
     - Pre-proc
     - Remap Options
     - Post-proc
     - Destination
     - Comments
   * - | FLND_atm_{YY}
       | FLNDROW
     - Non ocean fraction (from ATM)
     - C
     - N/A
     - 1
     - Yin/Yang
     - Inst
     - 
     - N/A
     - 
     - N/A
     - | Used to check consistency 
       | with ocean mask
   * - | GMSK_atm_{YY}
       | ??
     - Grid cell mask (from ATM)
     - C
     - N/A
     - 1
     - Yin/Yang
     - Inst
     - 
     - | Same as field that
       | receives seam correction
     - 
     - {field}_crcrn
     - | Used in YY to ORCA 
       | seam correction

Fields sent by NEMO4
--------------------
.. list-table:: 
   :header-rows: 1

   * - Namelist Param
     - Field Sent
     - Field Description
     - Rep Area
     - Sign
     - Units
     - Grid
     - Time Avg
     - Pre-proc
     - Remap Options
     - Post-proc
     - Destination
     - Comments
   * - | sn_snd_temp%cldes =
       | 'oce and ice'
     - O_SSTSST
     - Ocean Surface Temp
     - O
     - N/A
     - K
     - eORCA T
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - 
     - GT_atm_{YY}
     -
   * - | sn_snd_temp%cldes =
       | 'oce and ice'
     - O_TepIce
     - Sea Ice Surface Temp
     - I
     - N/A
     - K
     - eORCA T
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = T
     - 
     - GTIO_atm_{YY}
     -
   * - 
     - OIceFrc
     - Sea Ice Fraction
     - OI
     - N/A
     - 1
     - eORCA T
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - 
     - SICN_atm_{YY}
     -
   * - 
     - OIceFrc
     - Sea Ice Fraction
     - OI
     - N/A
     - 1
     - eORCA T
     - Inst
     - | OSnwTck/OIceFrc where OIceFrc > 0
       | 0 where OIceFrc <= 0
       | Negative values set to 0
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - 
     - SNO_atm_{YY}
     -
   * - | sn_snd_thick%cldes =
       | 'weighted iwe and swe'
     - OIceTck
     - Sea Ice Water Equivalent
     - OI
     - N/A
     - kg m\ :sup:`-2`
     - eORCA T
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - 
     - SIC_atm_{YY}
     -
   * - | sn_snd_thick%cldes =
       | 'weighted iwe and swe'
     - OSnwTck
     - | Snow Water Equivalent
       | over Sea Ice
     - OI
     - N/A
     - kg m\ :sup:`-2`
     - eORCA T
     - Inst
     - | OSnwTck/OIceFrc where OIceFrc > 0
       | 0 where OIceFrc <= 0
       | Negative values set to 0
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - 
     - SNO_atm_{YY}
     -
   * - | sn_snd_co2%cldes = 
       | 'coupled'
     - O_CO2FLX
     - CO2 Flux (from Ocn)
     - OI
     - pos down?
     - mol C m\ :sup:`-2` s\ :sup:`-1`
     - eORCA T
     - Inst
     - 
     - | cv, fracarea, src mask = T
       | dst mask = F, dyn mask = F
     - 
     - CO2flx_atm_{YY}
     -

Fields received by NEMO4
------------------------
.. list-table:: 
   :header-rows: 1

   * - Namelist Param
     - Field Received
     - Field Description
     - Rep Area
     - Sign
     - Units
     - Grid
     - Time Avg
     - Post-proc
     - Remap Options
     - Pre-proc
     - Source
     - Comments
   * - | sn_rcv_tau%cldes
       | 'oce and ice'
     - O_OTaux1
     - | Atm-Ocn Wind Stress 
       | (x component)
     - O
     - pos down
     - N m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - -1*UFSO_atm_{YY}
     - UFSO_atm_{YY}
     -
   * - | sn_rcv_tau%cldes
       | 'oce and ice'
     - O_OTauy1
     - | Atm-Ocn Wind Stress
       | (y component)
     - O
     - pos down
     - N m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - -1*VFSO_atm_{YY}
     - VFSO_atm_{YY}
     -
   * - | sn_rcv_tau%cldes
       | 'oce and ice'
     - O_ITaux1
     - | Atm-Ice Wind Stress
       | (x component)
     - I
     - pos down
     - N m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - -1*UFSI_atm_{YY}
     - UFSI_atm_{YY}
     -
   * - | sn_rcv_tau%cldes
       | 'oce and ice'
     - O_ITauy1
     - | Atm-Ice Wind Stress 
       | (y component)
     - I
     - pos down
     - N m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | bl, fracarea,| src mask = F
       | dst mask = T, dyn mask = F
     - -1*VFSI_atm_{YY}
     - VFSI_atm_{YY}
     -
   * - | sn_rcv_qsr%cldes =
       | 'conservative' 
     - O_QsrIce
     - Solar Heat Flux Over Ice
     - I
     - pos down
     - W m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - 
     - FSGI_atm_{YY}
     - 
   * - | sn_rcv_qsr%cldes =
       | 'conservative' 
     - O_QsrMix
     - | Mixed Solar Heat Flux
       | Over Ocean and Ice
     - OI
     - pos down
     - W m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | (1-SICN_atm_{YY})*FSGO_atm_{YY}
       | + SICN_atm_{YY}*FSGI_atm_{YY}
     - | FSGO_atm_{YY}, FSGI_atm_{YY},
       | SICN_atm_{YY}
     -
   * - | sn_rcv_qns%cldes = 
       | 'conservative'
     - O_QnsIce
     - Non-Solar Heat Flux Over Ice
     - I
     - pos down
     - W m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - BEGI_atm_{YY} - FSGI_atm_{YY}
     - | BEGI_atm_{YY}
       | FSGI_atm_{YY}
     -
   * - | sn_rcv_qsr%cldes =
       | 'conservative' 
     - O_QnsMix
     - | Mixed Non-Solar Heat 
       | Flux Over Ocean and Ice
     - OI
     - pos down
     - W m\ :sup:`-2`
     - eORCA T
     - Avg
     - | (yin + yang) / seam correction
       | :ref:`heat-budget`
     - | cv2, fracarea, src mask = F
       | dst mask = T,| dyn mask = F
     - | (1-SICN_atm_{YY})*(BEGO_atm_{YY}-FSGO_atm_{YY}) 
       | + SICN_atm_{YY}*(BEGI_atm_{YY}-FSGI_atm_{YY})
     - | FSGO_atm_{YY}, FSGI_atm_{YY}, BEGO_atm_{YY},
       | BEGI_atm_{YY}, SICN_atm_{YY}
     - | Source links: `Pre-proc <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/v6.0_release/src/comm/field_ops.F90#L811>`_
       | `Heat budget correction <https://gitlab.science.gc.ca/CanESM/CanCPL/-/blob/v6.0_release/src/comm/field_ops.F90#L1276>`_ 
   * - | sn_rcv_emp%cldes = 
       | 'conservative'
     - OTotRain
     - | Total Liquid Precip 
       | Over Ocean (rain)
     - C
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - eORCA T
     - Avg
     - | (yin + yang) / seam correction
       | Negative values set to zero
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - 
     - RAIN_atm_{YY}
     - 
   * - | sn_rcv_emp%cldes = 
       | 'conservative'
     - OTotSnow
     - | Total Solid Precip 
       | Over Ocean (snow)
     - C
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - eORCA T
     - Avg
     - | (yin + yang) / seam correction
       | Negative values set to zero
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - 
     - SNOW_atm_{YY}
     -
   * - | sn_rcv_emp%cldes = 
       | 'conservative'
     - OTotEvap
     - Total Evaporation Over Ocean
     - OI
     - pos up
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | RAIN_atm_{YY} + SNOW_atm_{YY} - (BWGI_atm_{YY}
       | * SICN_atm_{YY} + BWGO_atm_{YY} * (1-SICN_atm_{YY}))
     - | RAIN_atm_{YY}, SNOW_atm_{YY}, BWGO_atm_{YY},
       | BWGI_atm_{YY}, SICN_atm_{YY}
     -
   * - | sn_rcv_emp%cldes = 
       | 'conservative'
     - OIceEvap
     - | Solid Evaporation Over 
       | Ice (sublimation)
     - I
     - pos up
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | RAIN_atm_{YY} + SNOW_atm_{YY}
       | - BWGI_atm_{YY}
       | Set to 0 below 10\ :sup:`-10`
     - | RAIN_atm_{YY}, SNOW_atm_{YY},
       | BWGI_atm_{YY}, SICN_atm_{YY}
     -
   * - | sn_rcv_w10m%cldes = 
       | 'coupled'
     - O_Wind10
     - | 10 Meter Wind 
       | Speed Over Ocean
     - C
     - N/A
     - m s\ :sup:`-1`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - 
     - SWMX_atm_{YY}
     -
   * - | sn_rcv_dqnsdt%cldes =
       | 'coupled'
     - O_dQnsdT
     - | Non-solar sensitivity 
       | to temp over sea ice
     - I
     - N/A
     - W m\ :sup:`-2`
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = T
     -
     - SLIM_atm_{YY}
     -
   * - | sn_rcv_rnf%cldes =
       | 'coupled'
     - O_Runoff
     - Runoff Into Ocean
     - OI
     - pos down
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - eORCA T
     - Avg
     - :ref:`river-spread`
     - | cv, fracarea, src mask = F
       | dst mask = F (riv),
       | dst mask = T (ocn), dyn mask = F
     - River spreading process
     - | ROF_atm_{YY}
       | ROFO_atm_{YY}
     -
   * - | sn_rcv_co2%cldes =
       | 'coupled'
     - O_AtmCO2
     - CO2 Concentration (from Atm)
     - C
     - N/A
     - ppm
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | cv, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - | co2_mmr2ppm*CO2_atm_{YY}
       | where co2_mmr2ppm = 10\ :sup:`6` * 28.97/44.0
     - CO2_atm_{YY}
     -
   * - | sn_rcv_mslp%cldes = 
       | 'coupled'
     - O_MSLP
     - Mean Sea Level Pressure
     - C
     - N/A
     - atm
     - eORCA T
     - Avg
     - (yin + yang) / seam correction
     - | bl, fracarea, src mask = F
       | dst mask = T, dyn mask = F
     - PMSL_atm_{YY}*100
     - PMSL_atm_{YY}
     -
 
Note:
All fields above require a seam correction which takes the remapped Yin and Yang fields
and combines them in the overlapping regions using Goddard weights. After each field is 
remapped from YY onto the ocean grid, a second set of remappings of GMSK_atm_{YY} is 
performed to calculate the seam correction. The resulting ocean field 
is then 

{field}_orca = ({field}_from_yin + {field}_from_yang) / seam_correction.

Other NEMO fields needed by CanCPL 
----------------------------------
.. list-table:: 
   :header-rows: 1

   * - Namelist Param
     - Field Sent
     - Field Description
     - Rep Area
     - Sign
     - Units
     - Grid
     - Time Avg
     - Pre-proc
     - Remap Options
     - Post-proc
     - Destination
     - Comments
   * -
     - GTICE_ocn
     - | Sea Ice Surface Temp 
       | (Interp from Atm)
     - I 
     - N/A
     - K
     - eORCA T
     - Inst
     - 
     - | cv2, fracarea, src mask = F
       | dst mask = T, dyn mask = F?
     - 
     - N/A
     - Not in use?
   * -
     - tmask
     - Ocean mask on ORCA T
     - C
     - N/A
     - 1
     - eORCA T
     - Inst
     - 
     - | cv, fracarea, src mask = F
       | dst mask = F, dyn mask = F
     - 
     - N/A
     - | Used for masking on eORCA T
       | Remapped for land frac validation
   * -
     - glamt
     - Longitudes on ORCA T
     - C
     - N/A
     - deg
     - eORCA T
     - Inst
     - 
     - N/A
     - 
     - N/A
     - | Used for masking on eORCA T
       | Longitudes of cell centers
   * -
     - gphit
     - Latitudes on ORCA T
     - C
     - N/A
     - deg
     - eORCA T
     - Inst
     - 
     - N/A
     - 
     - N/A
     - | Used for masking on eORCA T
       | Latitudes of cell centers
   * -
     - glamf
     - Longitudes on ORCA F
     - C
     - N/A
     - deg
     - eORCA F
     - Inst
     - 
     - N/A
     - 
     - N/A
     - | Used for masking on eORCA T
       | Longitudes of cell corners
   * -
     - gphif
     - Latitudes on ORCA F
     - C
     - N/A
     - deg
     - eORCA F
     - Inst
     - 
     - N/A
     - 
     - N/A
     - | Used for masking on eORCA T
       | Latitudes of cell corners
   * -
     - e1t
     - | Horizontal scale 
       | factor on ORCA T
     - C
     - N/A
     - m
     - eORCA T
     - Inst
     - 
     - N/A
     - 
     - N/A
     - | Used for masking on eORCA T
       | Cell area = e1t*e2t
   * -
     - e2t
     - | Horizontal scale 
       | factor on ORCA T
     - C
     - N/A
     - m
     - eORCA T
     - Inst
     - 
     - N/A
     - 
     - N/A
     - | Used for masking on eORCA T
       | Cell area = e1t*e2t