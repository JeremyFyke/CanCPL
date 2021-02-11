# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the Coupler
CPP_CONFIG_FILE ?=
CPP_SIZES_FILE ?=
COMPONENT_TEMPLATE ?= mkmf.cpl.template
MKMF_TEMPLATE ?= mkmf.template
CPL_EXE ?= CPL
JOBS ?= 16

.PHONY = clean
.DEFAULT_GOAL := CPL

MKMFDIR = $(abspath ../../CCCma_tools/mkmf/)
MKMF = $(MKMFDIR)/bin/mkmf -v
CPL_INCLUDE_DIR = $(abspath ./include)

TARGETS_DEPS = include/cppdef_config.h include/cppdef_sizes.h

# bail if no cpp files were given
ifndef CPP_CONFIG_FILE
$(error CPP_CONFIG_FILE must be given at the make call)
endif
ifndef CPP_SIZES_FILE
$(error CPP_CONFIG_FILE must be given at the make call)
endif

include/cppdef_config.h: $(CPP_CONFIG_FILE)
	ln -sf $(<) $(@)

include/cppdef_sizes.h:  $(CPP_SIZES_FILE)
	ln -sf $(<) $(@)

# build CanDIAG dependencies
libdiag.a Makefile.CanDIAG:
	$(MKMF) -t $(MKMF_TEMPLATE) -p libdiag.a -m Makefile.CanDIAG -o "-I$(CPL_INCLUDE_DIR)" path_names_diag
	make -j$(JOBS) -f Makefile.CanDIAG COMPONENT_TEMPLATE=$(COMPONENT_TEMPLATE)

# build AGCM dependencies
libAGCMdeps.a Makefile.AGCMdeps: 
	$(MKMF) -t $(MKMF_TEMPLATE) -p libAGCMdeps.a -m Makefile.AGCMdeps -o "-I$(CPL_INCLUDE_DIR)" path_names_agcm
	make -j$(JOBS) -f Makefile.AGCMdeps COMPONENT_TEMPLATE=$(COMPONENT_TEMPLATE)

# build coupler executable with 64bit flags
CPL: libdiag.a libAGCMdeps.a
	$(MKMF) -t $(MKMF_TEMPLATE) -p $(CPL_EXE) -m Makefile.CPL -l "-L./ -ldiag -lAGCMdeps" -o "-I$(CPL_INCLUDE_DIR)" path_names_cplr
	make -j$(JOBS) -f Makefile.CPL COMPONENT_TEMPLATE=$(COMPONENT_TEMPLATE)

clean:
	rm -f Makefile.CPL Makefile.AGCMdeps Makefile.CanDIAG *.o *.mod *.lst *.a CPL *.lst.db
