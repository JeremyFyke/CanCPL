# This file contains AGCM specific build flags for the gnu compiler in
#   the canesm container
#========================================================================
#
# Note that this file is used in combination with the main mkmf.template
#   that gets extracted from `CanESM/CONFIG/PLATFORM/${PLATFORM}` at configuration
#   time.

# FFLAGS
COMPONENT_FFLAGS_DEFAULT = -static -lnetcdf
COMPONENT_FFLAGS_OPT =
COMPONENT_FFLAGS_DEBUG =
COMPONENT_FFLAGS_REPRO = 

# INCLUDE FLAGS
COMPONENT_INCLUDE_FLAGS = -I/usr/include -I/usr/local/include -I/usr/local/mod

# LINK FLAGS
COMPONENT_LDFLAGS = -lnetcdf -I/usr/include -L/usr/local/lib -lesmf -L/usr/lib -lnetcdff -Wl,-Bsymbolic-functions -Wl,-z,relro -Wl,-z,now -lnetcdf -lnetcdf -static-libgfortran -flinker-output=exec

