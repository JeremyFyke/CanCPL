CanCPL variable tables
======================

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
   * - UFSO_atm_{YY}
     - Zonal Atm-Ocn Wind Stress
     - 
     - 
     - N m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_OTaux1
     - 
   * - VFSO_atm_{YY}
     - Meridional Atm-Ocn Wind Stress
     - 
     - 
     - N m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_OTauy1
     - 
   * - UFSI_atm_{YY}
     - Zonal Atm-Ice Wind Stress
     - 
     - 
     - N m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_ITaux1
     - 
   * - VFSI_atm_{YY}
     - Meridional Atm-Ice Wind Stress
     - 
     - 
     - N m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_ITauy1
     - 
   * - ROF_atm_{YY}
     - Total Runoff in land
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_Runoff
     - 
   * - ROFO_atm_{YY}
     - Surface Runoff in land
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_Runoff
     - 
   * - FSGO_atm_{YY}
     - Solar Flux over Ocean
     - 
     - 
     - W m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - | O_QsrMix
       | O_QnsMix
     - 
   * - FSGI_atm_{YY}
     - Solar Flux over Sea Ice
     - 
     - 
     - W m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - | O_QsrIce
       | O_QsrMix
       | O_QnsIce
       | O_QnsMix
     - 
   * - PMSL_atm_{YY}
     - Mean Sea Level Pressure
     - 
     - 
     - hPa
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_MSLP
     - 
   * - SWMX_atm_{YY}
     - 10 meter wind
     - 
     - 
     - m s\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_Wind10
     - 
   * - CO2_atm_{YY}
     - CO2 Concentration (from ATM)
     - 
     - 
     - ppm
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_AtmCO2
     - 
   * - BEGO_atm_{YY}
     - Total Heat Flux over ocean
     - 
     - 
     - W m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_QnsMix
     - 
   * - BWGO_atm_{YY}
     - Ocean Freshwater Budget (P-E)
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - OTotEvap
     - 
   * - RAIN_atm_{YY}
     - Total liquid precipitation
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - | OTotRain
       | OTotEvap
       | OIceEvap
     - 
   * - SNOW_atm_{YY}
     - Total solid precipitation
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - | OTotSnow
       | OTotEvap
       | OIceEvap
     - 
   * - BWGI_atm_{YY}
     - Sea Ice Freshwater Budget (P-E)
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - | OTotEvap
       | OIceEvap
     - 
   * - BEGI_atm_{YY}
     - Total Heat Flux over sea ice
     - 
     - 
     - W m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - | O_QnsIce
       | O_QnsMix
     - 
   * - SLIM_atm_{YY}
     - Non-solar sensitivity to temp over sea ice (dQns/dT)
     - 
     - 
     - W m\ :sup:`-2` K\ :sup:`-1`
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_dQnsdT
     - 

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
   * - GT_atm_{YY}
     - Ground Temperature 
     - 
     - 
     - K
     - atm_{YY}
     - 
     - 
     - 
     - 
     - O_SSTSST
     - 
   * - GTIO_atm_{YY}
     - Ground Temperature over the sea-ice 
     - 
     - 
     - K
     - atm_{YY}
     - 
     - 
     - 
     - Set dynamic mask = 0 ??
     - O_TepIce
     - 
   * - SIC_atm_{YY}
     - Sea Ice Thickness
     - 
     - 
     - kg m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - Negative values set to 0
     - OIceTck
     - 
   * - SICN_atm_{YY}
     - Sea Ice Fraction
     - 
     - 
     - 1
     - atm_{YY}
     - 
     - 
     - 
     - Negative values set to 0
     - OIceFrc
     - 
   * - SNO_atm_{YY}
     - Snow Thickness
     - 
     - 
     - kg m\ :sup:`-2`
     - atm_{YY}
     - 
     - 
     - 
     - | OSnwTck/OIceFrc where OIceFrc > 0
       | 0 where OIceFrc <= 0
       | Negative values set to 0
     - | OSnwTck
       | OIceFrc
     - 
   * - CO2flx_atm_{YY}
     - CO2 Flux (from Ocn)
     - 
     - 
     - | kg m\ :sup:`2` s\ :sup:`-1`  
       | (should m2 be m-2?)
     - atm_{YY}
     - 
     - 
     - 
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
   * - FLND_atm_{YY}
     - Non ocean fraction (from ATM)
     - 
     - 
     - 1
     - atm_{YY}
     - 
     - 
     - 
     - 
     - 
     - called atm_fland_{YY} in CanCPL
   * - GMSK_atm_{YY}
     - Grid cell mask (from ATM)
     - 
     - 
     - 1
     - atm_{YY}
     - 
     - 
     - 
     - 
     - 
     - called atm_panel_weights_{YY} in CanCPL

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
   * -
     - O_SSTSST
     - Ocean Surface Temp
     - 
     - 
     - K
     - ocn
     - 
     - 
     - 
     - 
     - GT_atm_{YY}
     -
   * -
     - O_TepIce
     - Sea Ice Surface Temp
     - 
     - 
     - K
     - ocn
     - 
     - 
     - 
     - 
     - GTIO_atm_{YY}
     -
   * -
     - OIceFrc
     - Sea Ice Fraction
     - 
     - 
     - 1
     - ocn
     - 
     - 
     - 
     - 
     - | SICN_atm_{YY}
       | SNO_atm_{YY}
     -
   * -
     - OIceTck
     - Sea Ice Water Equivalent
     - 
     - 
     - kg m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - 
     - SIC_atm_{YY}
     -
   * -
     - OSnwTck
     - Snow Water Equivalent over Sea Ice
     - 
     - 
     - kg m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - 
     - SNO_atm_{YY}
     -
   * -
     - O_CO2FLX
     - CO2 Flux (from Ocn)
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1` -Check units!
     - ocn
     - 
     - 
     - 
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
   * -
     - O_OTaux1
     - Atm-Ocn Wind Stress (x component)
     - 
     - 
     - N m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - -1*UFSO_atm_{YY}
     - UFSO_atm_{YY}
     -
   * -
     - O_OTauy1
     - Atm-Ocn Wind Stress (y component)
     - 
     - 
     - N m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - -1*VFSO_atm_{YY}
     - VFSO_atm_{YY}
     -
   * -
     - O_ITaux1
     - Atm-Ice Wind Stress (x component)
     - 
     - 
     - N m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - -1*UFSI_atm_{YY}
     - UFSI_atm_{YY}
     -
   * -
     - O_ITauy1
     - Atm-Ice Wind Stress (y component)
     - 
     - 
     - N m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - -1*VFSI_atm_{YY}
     - VFSI_atm_{YY}
     -
   * -
     - O_QsrIce
     - Solar Heat Flux Over Ice
     - 
     - 
     - W m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - 
     - FSGI_atm_{YY}
     - 
   * -
     - O_QsrMix
     - Mixed Solar Heat Flux Over Ocean and Ice
     - 
     - 
     - W m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - | (1-SICN_atm_{YY})*FSGO_atm_{YY}
       | + SICN_atm_{YY}*FSGI_atm_{YY}
     - | FSGO_atm_{YY}
       | FSGI_atm_{YY}
       | SICN_atm_{YY}
     -
   * -
     - O_QnsIce
     - Non-Solar Heat Flux Over Ice
     - 
     - 
     - W m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - | BEGI_atm_{YY} 
       | - FSGI_atm_{YY}
     - | BEGI_atm_{YY}
       | FSGI_atm_{YY}
     -
   * -
     - O_QnsMix
     - Mixed Non-Solar Heat Flux Over Ocean and Ice
     - 
     - 
     - W m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - | (1-SICN_atm_{YY})*(BEGO_atm_{YY}-FSGO_atm_{YY}) 
       | + SICN_atm_{YY}*(BEGI_atm_{YY}-FSGI_atm_{YY})
     - | FSGO_atm_{YY}
       | FSGI_atm_{YY}
       | BEGO_atm_{YY}
       | BEGI_atm_{YY}
       | SICN_atm_{YY}
     -
   * -
     - OTotRain
     - Total Liquid Precip Over Ocean (rain)
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - ocn
     - 
     - 
     - 
     - 
     - RAIN_atm_{YY}
     - 
   * -
     - OTotSnow
     - Total Solid Precip Over Ocean (snow)
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - ocn
     - 
     - 
     - 
     - 
     - SNOW_atm_{YY}
     -
   * -
     - OTotEvap
     - Total Evaporation Over Ocean
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - ocn
     - 
     - 
     - 
     - | RAIN_atm_{YY} + SNOW_atm_{YY}
       | - (BWGI_atm_{YY}*SICN_atm_{YY}
       | + BWGO_atm_{YY}*(1-SICN_atm_{YY}))
     - | RAIN_atm_{YY}
       | SNOW_atm_{YY}
       | BWGO_atm_{YY}
       | BWGI_atm_{YY}
       | SICN_atm_{YY}
     -
   * - 
     - OIceEvap
     - Solid Evaporation Over Ice (sublimation)
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - ocn
     - 
     - 
     - 
     - | RAIN_atm_{YY} + SNOW_atm_{YY}
       | - BWGI_atm_{YY}
       | Set to 0 below 10\ :sup:`-10`
     - | RAIN_atm_{YY}
       | SNOW_atm_{YY}
       | BWGI_atm_{YY}
       | SICN_atm_{YY}
     -
   * - 
     - O_Wind10
     - 10 Meter Wind Speed Over Ocean
     - 
     - 
     - m s\ :sup:`-1`
     - ocn
     - 
     - 
     - 
     - 
     - SWMX_atm_{YY}
     -
   * - 
     - O_dQnsdT
     - Non-solar sensitivity to temp over sea ice
     - 
     - 
     - W m\ :sup:`-2`
     - ocn
     - 
     - 
     - 
     - Set dynamic mask = 0
     - SLIM_atm_{YY}
     -
   * -
     - O_Runoff
     - Runoff Into Ocean
     - 
     - 
     - kg m\ :sup:`-2` s\ :sup:`-1`
     - ocn
     - 
     - 
     - 
     - **understand how/why this is remapped differently**
     - | ROF_atm_{YY}
       | ROFO_atm_{YY}
     -
   * - 
     - O_AtmCO2
     - CO2 Concentration (from Atm)
     - 
     - 
     - ppm
     - ocn
     - 
     - 
     - 
     - | co2_mmr2ppm*CO2_atm_{YY}
       | where co2_mmr2ppm = **value**
     - CO2_atm_{YY}
     -
   * -
     - O_MSLP
     - Mean Sea Level Pressure
     - 
     - 
     - atm
     - ocn
     - 
     - 
     - 
     - PMSL_atm_{YY}*100
     - PMSL_atm_{YY}
     -
Notes: 
Heat budget is calculated and the excess (deficit) is added to (subtracted from) O_QnsMix. **MORE HERE**

All ocean fields are the combination of Yin and Yang atmosphere field and a 
seam correction is applied for the overlapping regions. Negative values set to zero?
 **MORE HERE**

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
     - Sea Ice Surface Temp (Interp from Atm)
     - 
     - 
     - K
     - ocn
     - 
     - 
     - 
     - 
     - 
     - 