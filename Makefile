#
# rsync files in this dir with install locations on remote machines
#
# Larry Solheim Feb,2014

# Determine kernel type and machine name
MACH_TYPE := $(shell uname -s|tr '[A-Z]' '[a-z]')
MACH_NAME := $(word 1,$(subst ., ,$(shell uname -n|awk -F'.' '{print $1}' -)))

ifeq ($(MACH_TYPE), linux)
  # Determine dns domain name
  DOMAIN := $(subst int.cmc.,cmc.,$(shell dnsdomainname))
endif

ifeq ($(MACH_TYPE), aix)
  # Determine dns domain name
  DOMAIN := $(subst int.cmc.,cmc.,$(word 2,$(shell grep -E 'search|domain' /etc/resolv.conf)))
endif

# Determine location, typically either cccma or cmc
LOCATION := $(word 1,$(subst ., ,$(DOMAIN)))
ifndef LOCATION
  $(error Unable to determine a value for LOCATION.)
endif

# INSTALL_SRC names the directory on the remote machine
# into which the files will be installed via rsync
INSTALL_SRC := '/users/tor/acrn/rls/src/coupler'

# A list of files/dirs to be copied to the remote location
SRCFILES := canesm4.2_ocn_mods run src/cpl src/mpi src/interpolation

all: sync

.PHONY: debug
debug:
	@echo DOMAIN = $(DOMAIN)
	@echo LOCATION = $(LOCATION)
	@echo INSTALL_SRC = $(INSTALL_SRC)

sync:
ifeq ($(LOCATION), cccma)
	@# the remote machine will always be joule in this case
	@rsync -CavR --delete-excluded --chmod=Dg+rx,Fg+r,g+X \
	  --exclude '*.lst' --exclude '*.mod' --exclude '*.o' --exclude '*.a' \
	  --exclude 'scrip_in' --exclude 'scrip_out' --exclude 'test_remapper' \
	  --exclude '/scrip' --exclude '*_xxx' \
	  $(SRCFILES) joule:$(INSTALL_SRC)
else
	@echo "rsync is only allowed when originating in Victoria"
endif
