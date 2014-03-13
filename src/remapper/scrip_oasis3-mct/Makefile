
# Define an "all" target before $(write_rule) is used below
.PHONY: all
all: libscrip.a

# Find all fortran source files in directories specified by SRC_DIRS
# These files will be assigned to the variable FSRC by make_defs_cccma.mk
# and this list will be ordered according to module and include dependenies
# (least dependent first).
# Only the basename of each file will appear in FSRC.
# make_defs_cccma.mk will also write dependency rules into the current makefile
# for any of the files in FSRC that have module or include dependencies
SRC_DIRS := .

# If FSRC is defined here then it is assumed to contain the list of source files
# for which dependencies are to be determined and SRC_DIRS is ignored
# If defined here, file names in FSRC must contain any necessary directory components
# (relative or absolute) to be visible from the directory containing this makefile.
# After being processed by make_defs_cccma.mk FSRC will contain only the
# basename part for each file name in the list.
FSRC := 

# Define commonly used variables
# make_defs_cccma.mk will define the following variables
#   MACH_TYPE    ...kernel type on invoking machine
#   MACH_NAME    ...name of invoking machine
#   LOCATION     ...physical location of invoking machine (e.g. cccma, cmc)
#   MODVER       ...the AGCM model version (e.g. gcm16, gcm17, ...)
#   UP2CPP_OPTS  ...command line options to be used with up2cpp
#   FC           ...the name of the fortran compiler (e.g. pgf90, mpxlf90, ...)
#   FFLAGS       ...fortran compiler options to use with FC
#   FIXED        ...FC option used to indicate fixed format fortran source
#   FREE         ...FC option used to indicate free format fortran source
#   LISTSRC      ...FC option used to produce a source listing at compile time
#   NETCDF_INCS  ...FC options used to locate netcdf includes
#   NETCDF_LIBS  ...FC options used to locate netcdf libraries
#   STAMP        ...a date/time string suitable for appending to file names
#   VPATH        ...initialized with CCCma source directories
include ../../make_defs_cccma.mk

# Get a list of object files from FSRC
# Note that $(FSRC) will contain just the basename of each source file
# while $(RAW_FSRC) will contain any pathname information that is available
OBJS := $(patsubst %.f,%.o, $(patsubst %.F,%.o, $(FSRC)))
OBJS := $(patsubst %.f90,%.o, $(patsubst %.F90,%.o, $(OBJS)))

SRCS1 =  $(wildcard *.F90)
OBJS1 =  $(patsubst %.F90, %.o, $(SRCS1))

SRCS3   = $(wildcard *.F)
OBJS3   = $(patsubst %.F, %.o, $(SRCS3))

SRCS4 =  $(wildcard *.f)
OBJS4 =  $(patsubst %.f, %.o, $(SRCS4))

AR := ar
ARFLAGS := -r

FFLAGS += -DTREAT_OVERLAY

LIBRARY	= libscrip.a

all: $(LIBRARY)

$(LIBRARY): $(OBJS)
	$(AR) $(ARFLAGS) $(LIBRARY) $(OBJS)

.PHONY: clean
clean:
	rm -f i.* *.o *.mod
