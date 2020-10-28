Workflow
========
The programmatic workflow of CanCPL behaves differently depending on the type of configuration of CanESM. The
following provide a detailed explanation of each of the major run-types that use CanCPL. The AGCM always uses the
coupler to receive its boundary conditions regardless of whether it is being run in an atmoshere-only mode or coupled to
a fully dynamic ocean/ice model.

Event-based timing
~~~~~~~~~~~~~~~~~~
CanCPL uses the alarm and clock functionalities of NCAR's Earth System Model Framework to define 'events' that
define the receipt and sending of fields needed to drive the ocean and atmosphere. The following are brief descriptions
of each of these terms

Event
  Defined in the code using ``event_t`` type in ``com_cpl.F90``. Stores the name of the sending and receiving component,
  variable name in each component, coupling frequencing, regridding options, and id of alarm associated with the event.
Alarm
  (From the ESMF manual): The ESMF Alarm class represents an event that occurs at a particular time (or set of times). It is like an alarm on a real alarm clock except that in order to determine whether it is "ringing", an ESMF Alarm is "read" by an explicit application action. An Alarm is associated with a particular Clock.
Clock
  (From the ESMF manual): Clock is an ESMF class that tracks the passage of time and reports the current time instant,
  like a real clock. An ESMF Clock is stepped forward in increments of a time step, and can be associated with one or
  more Alarms.

Each transfer of fields between components and in both directions has an associated array of events defined and added to
the main event list in ``com_cpl.F90``:

- ``add_events_cpl_to_nemo``
- ``add_events_nemo_to_cpl``
- ``add_events_cpl_to_atm``
- ``add_events_atm_to_cpl``

The order in which these four subroutines are called define the overall ordering of the events.

Atmosphere/Ocean/Ice
~~~~~~~~~~~~~~~~~~~~
CanESM5 represents a fully-coupled configuration where the AGCM (land/atmosphere) is fully coupled to NEMO/LIM2
(ice/ocean). The AGCM-CanCPL interaction in the fully-coupled configuration is essentially the same as
atmosphere-only, data ice/ocean configurations (e.g. AMIP). This is not true of data atmosphere, ice-ocean-only
simulations using NEMO/LIM2 (which does not currently use the coupler).

The ocean is largely driven by fluxes calculated in the AGCM's parameterizations of the atmospheric boundary layer
(averaged over the coupling frequency of the AGCM) (e.g. average shortwave radiaton over 3 hours) whereas the
atmosphere is driven primarily by instantaneous vlaues of the prognostic state variables (e.g. sea-surface
temperature at the end of a coupling call). The primary exception to this is CO\ :sub:`2`-- the atmosphere passes
the instantaneous, surface CO\ :sub:`2` concentrations and the ocean calculates the ocean/atmosphere flux.

The fluxes are calculated on the atmospheric grid which is coarser than the ocean grid. In CanESM5, the heat and water
fluxes are calculated using a conservative remapping scheme, which can result in 'blocky' structures in various ocean
quantities. This was particularly evident in the ``p1`` variant of the model in which the sharp transitions between AGCM
grid cells of wind stress resulted in spurious divergence of oceanic currents. The ``p2`` variant instead used a
bilinear remapping scheme.

Atmosphere only
~~~~~~~~~~~~~~~