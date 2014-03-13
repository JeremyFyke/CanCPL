#
# Create the remap library containing the remapper module
#
# The following variables may be defined either in the invoking environment
# or on the make command line of the makefile that includes this file.
# These user supplied variables will affect the values of the variables defined above
# All these variables have default values.
#   modver  ...AGCM model version                                (default gcm17)
#   mpi     ...used to define the the update token "MPI"            (default on)
#   coupled ...used to define the the update token "COUPLED"        (default on)
#   cppdefs ...the name of a file containing cpp preprocessor directives
#              (default is CPP_I if that file exists in cwd, undef otherwise)
#   float1  ...used in the determination of the default compiler (default undef)
#              float1=on is the only value that will have any effect
#   openmp  ...used in the determination of the default compiler (default undef)
#              openmp=on is the only value that will have any effect
#   FC      ...the name of the fortran compiler
#              (default depends on other parameters such as float1, openmp, ...)
#   FFLAGS  ...fortran compiler options
#              (default depends on other parameters such as float1, openmp, ...)
#   netcdf  ...used to set compiler options for using netcdf libraries (default on)
#   p5lib   ...used to set compiler options that force the use of a particular set
#              of libraries compatible with an old power5 system       (default off)
#   xlfqinitauto ...used to set compiler options that cause automatic arrays to be
#                   initialzed or not initialized                      (default on)
#                   Other compiler options are also affected by xlfqinitauto
#   xlfimp  ...used to keep or remove the "-qflttrap=imprecise" option from
#              xlf compiler command line options                       (default on)
#   xlflarge...used to add size load options for the xlf compiler      (default off)
#   libdiag ...used to link against the compiled library libLOSUB_diag.a, or variant
#              in addition to other standard compiled libraries        (default off)
#   show_dep_ccrnsrc ...when show_dep_ccrnsrc=on then a list of files from CCRNSRC
#              that are required for the current build will be written to stdout
#              and the program will then stop                          (default off)
#
# Larry Solheim Feb,2014

ifeq ($(MAKECMDGOALS),regrid)
  # The regrid target cannot use mpi
  # This means the regrid (or install_regrid) and remapper targets
  # must be built on separate make invocations
  override mpi := off
  override coupled := off
  # Set xlfimp = off (here or on the make command line) for debugging
  # xlfimp := off
endif
ifeq ($(MAKECMDGOALS),install_regrid)
  # The install_regrid target cannot use mpi
  override mpi := off
  override coupled := off
  # Set xlfimp = off (here or on the make command line) for debugging
  # xlfimp := off
endif

# Define an "all" target before $(write_rule) is used below
.PHONY: all
all: remapper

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
include ../make_defs_cccma.mk

# To link against ESMF libs we need some ESMF specific defs
# ESMFMKFILE is defined in make_defs_cccma.mk
include $(ESMFMKFILE)

# Redefine FSRC here to eliminate programs that have targets below
# Note that $(FSRC) will contain just the basename of each source file
HAVE_TARGETS := remapper.F90 regrid.F90
FSRC := $(filter-out $(HAVE_TARGETS), $(FSRC))

# Get a list of object files from FSRC
# Note that $(FSRC) will contain just the basename of each source file
# while $(RAW_FSRC) will contain any pathname information that is available
OBJS := $(patsubst %.f,%.o, $(patsubst %.F,%.o, $(FSRC)))
OBJS := $(patsubst %.f90,%.o, $(patsubst %.F90,%.o, $(OBJS)))

# Add the strings module to OBJS
# OBJS := ccc_io.o strings.o grid_desc.o $(OBJS)

# Define a location to install the library once compiled
# This may be overridden by a command line or env definition
install_dir := ../..

# Name the file containing the remap library to be created
# This lib will contain the remapper module
REMAP_LIB  := libremap.a

# The dir containing scrip routines
# SCRIP_DIR := scrip_oasis3-mct
# SCRIP_LIB := libscrip.a

# SCRIP_DIR := scrip_lanl-v1.5
# SCRIP_LIB := libscrip15.a

# The location of the dir containing comm routines, modules, etc
COMM_DIR := ../comm

# Identify required modules from ../comm
COMM_MODS := ccc_io.mod strings.mod grid_desc.mod

# REMAP_MODS will list all module files required by the remap library
REMAP_MODS :=  $(COMM_MODS) remapper.mod

# override is required here because the user may supply a value for INCS on the command line
# override INCS := -I$(COMM_DIR) $(INCS)

# Identify CCCma fortran source files that are required for this build
# A current value for CCCFSRC will be shown on stdout after
# typing "make ccrnsrc_action=show" on the command line.
# These dependencies may also be determined using the make target "remapper.F90_dep"
ifndef CCCFSRC
  CCCFSRC := xit2.cdk trigl.f betainf.f ordleg.f rdbuf.f reverse.f rdskip.f bf1i64b.f bf2i64b.f cf1i64c.f sbytesb.f gbytesb.f prtlab.f bf1bi64.f bf2bi64.f cf1ci64.f wrtbuf.f gaussg.f me32o64.f inteflt.f lendian.f nc4to8.f lblchk.f recget.f ieeeup.f decodr2.f paccrn.f recup2.f getfld2.f recpk2.f recput.f ieeepk.f encodr2.f putfld2.f
endif

# Generate a list of CCCma object files that may need to be compiled
CCCOBJS := $(patsubst %.F,%.o, $(patsubst %.f,%.o,$(CCCFSRC)))
CCCOBJS := $(patsubst %.cdk,%.o, $(patsubst %.dk,%.o,$(CCCOBJS)))

.PHONY: debug
debug:
	@echo "LIBS    = $(LIBS)"
	@echo "INCS    = $(INCS)"
	@echo "FSRC    = $(FSRC)"
	@echo "OBJS    = $(OBJS)"
	@echo "CCCOBJS = $(CCCOBJS)"

remapper.o: remapper.F90
	$(ESMF_F90COMPILER) -c $(ESMF_F90COMPILEOPTS) $(FFLAGS) $(ESMF_F90COMPILEPATHS) \
	    $(ESMF_F90COMPILEFREECPP) $(ESMF_F90COMPILECPPFLAGS) $<

#	$(FC) -c $(FREE) $(FFLAGS) $< $(INCS) -o $*.o

# Create the remap library
remapper: $(COMM_MODS) $(OBJS) $(CCCOBJS) remapper.o
	ar -r $(REMAP_LIB) *.o

install: remapper
	[ -d $(install_dir) ] && cp $(REMAP_LIB) $(REMAP_MODS) $(install_dir) && \
	cd $(install_dir) && chmod a+r $(REMAP_LIB) $(REMAP_MODS)

regrid: $(COMM_MODS) remapper
	$(ESMF_F90COMPILER) -c $(ESMF_F90COMPILEOPTS) $(FFLAGS) $(ESMF_F90COMPILEPATHS) \
	    $(ESMF_F90COMPILEFREECPP) $(ESMF_F90COMPILECPPFLAGS) regrid.F90
	$(ESMF_F90LINKER) $(ESMF_F90LINKOPTS) $(ESMF_F90LINKPATHS) \
	    $(ESMF_F90LINKRPATHS) -o regrid regrid.o $(REMAP_LIB) $(LIBS) $(ESMF_F90ESMFLINKLIBS)

#	$(FC) $(FREE) $(FFLAGS) $(INCS) regrid.F90 $(REMAP_LIB) $(LIBS) -o regrid

install_regrid: regrid
	[ -d $(install_dir) ] && cp regrid $(install_dir) && chmod a+rx $(install_dir)/regrid

# $(SCRIP_LIB):
#	$(MAKE) -C $(SCRIP_DIR) $@    && \
#	cp $(SCRIP_DIR)/$(SCRIP_LIB) . && \
#	cp $(SCRIP_DIR)/*.mod .

# Invoke SECONDEXPANSION to allow the use of "$(patsubst ..)" and "$@" in
# the dependency list of targets that appears after this line
.SECONDEXPANSION:

# A dependeny on one of these *.mod targets will cause the module to be built in
# $(COMM_DIR) and the resulting .o and .mod files to be copied into the current dir
ccc_io.mod strings.mod grid_desc.mod: $$(patsubst %.mod,%.o, $$@)
	cp $(COMM_DIR)/$@ $(COMM_DIR)/$(patsubst %.mod,%.o, $@) .

ccc_io.o strings.o grid_desc.o:
	@$(MAKE) -C $(COMM_DIR) $@

.PHONY: clean veryclean
clean:
	-rm -f xit2.F *.o *.lst *.mod

veryclean: clean
	-rm -f $(REMAP_LIB)
