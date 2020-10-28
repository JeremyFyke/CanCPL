Communicationing between components
===================================
CanESM5 runs in a multiple-program, multiple-domain paradigm where each component (atmosphere, ocean, and coupler) run
their own executables and communicate using MPI. All MPI tasks within one component form their own `MPI_COMM_WORLD`
CanCPL itself is run on a single MPI task (and has no further parallelization within it). This page details how fields
are sent between components and the transformations that occur.

Routines
~~~~~~~~
All three components compile `com_cpl.F90` containing all

Organization of MPI communications
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Each `MPI_COMM_WORLD` associated with