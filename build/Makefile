# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the Coupler
CPP_CONFIG_FILE ?=
CPP_SIZES_FILE ?=
COMPONENT_TEMPLATE ?= 
MKMF_TEMPLATE ?= 
CPL_EXE ?= CPL
JOBS ?= 16

.PHONY = clean
.DEFAULT_GOAL := CPL

MKMFDIR = $(abspath ../../CCCma_tools/mkmf/)
MKMF = $(MKMFDIR)/bin/mkmf -v
CPL_INCLUDE_DIR = $(abspath ./include)

TARGETS_DEPS = include/cppdef_config.h include/cppdef_sizes.h mkmf.template mkmf.cpl.template

# warn if no cpp/template files were given
ifndef CPP_CONFIG_FILE
$(warning For all targets but 'clean' CPP_CONFIG_FILE must be given to the make call)
endif
ifndef CPP_SIZES_FILE
$(warning For all targets but 'clean' CPP_CONFIG_FILE must be given at the make call)
endif
ifndef COMPONENT_TEMPLATE
$(warning For all targets but 'clean' COMPONENT_TEMPLATE must be given at the make call)
endif
ifndef MKMF_TEMPLATE
$(warning For all targets but 'clean' MKMF_TEMPLATE must be given at the make call)
endif

# link in cpp header files to the include directory
include/cppdef_config.h: $(CPP_CONFIG_FILE)
	ln -sf $(<) $(@)
include/cppdef_sizes.h:  $(CPP_SIZES_FILE)
	ln -sf $(<) $(@)

# link in the general mkmf template along with the component specific one
mkmf.template: $(MKMF_TEMPLATE)
	ln -sf $(<) $(@)
mkmf.cpl.template: $(COMPONENT_TEMPLATE)
	ln -sf $(<) $(@)

# build CanDIAG dependencies
libdiag.a Makefile.CanDIAG: $(TARGETS_DEPS)
	$(MKMF) -t mkmf.template -p libdiag.a -m Makefile.CanDIAG -o "-I$(CPL_INCLUDE_DIR)" path_names_diag
	make -j$(JOBS) -f Makefile.CanDIAG COMPONENT_TEMPLATE=mkmf.cpl.template COMPILE_32BIT=0

# build AGCM dependencies
libAGCMdeps.a Makefile.AGCMdeps: $(TARGETS_DEPS)
	$(MKMF) -t mkmf.template -p libAGCMdeps.a -m Makefile.AGCMdeps -o "-I$(CPL_INCLUDE_DIR)" path_names_agcm
	make -j$(JOBS) -f Makefile.AGCMdeps COMPONENT_TEMPLATE=mkmf.cpl.template COMPILE_32BIT=0

# build coupler executable with 64bit flags
CPL: libdiag.a libAGCMdeps.a $(TARGETS_DEPS)
	$(MKMF) -t mkmf.template -p $(CPL_EXE) -m Makefile.CPL -l "-L./ -ldiag -lAGCMdeps" -o "-I$(CPL_INCLUDE_DIR)" path_names_cplr
	make -j$(JOBS) -f Makefile.CPL COMPONENT_TEMPLATE=mkmf.cpl.template COMPILE_32BIT=0

clean:
	rm -f Makefile.CPL Makefile.AGCMdeps Makefile.CanDIAG *.o *.mod *.lst *.a CPL *.lst.db
