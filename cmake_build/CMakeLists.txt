cmake_minimum_required(VERSION 3.10)
project("CanCPL-GEM")
set(CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR} ${CMAKE_MODULE_PATH}) # make CMAKE search for additional *.cmake files 
                                                                  # along side the CMakeLists.txt file
# Load Compiler Specs
include(compiler_definitions)
enable_language(Fortran)

# Set ESMF locations
set(ESMF_INCLUDE_DIRS
    /home/scrd102/site7/ESMF/esmf-8.8.0/mod/modO/Linux.intel.64.intelmpi.default)
include_directories(${ESMF_INCLUDE_DIRS})
set(ESMF_LIBRARY_DIRS
    /home/scrd102/site7/ESMF/esmf-8.8.0/lib/libO/Linux.intel.64.intelmpi.default)
link_directories(${ESMF_LIBRARY_DIRS})

# Add NETCDF locations 
# NOTE: this is probably not the best way to do this and may not be portable but looking online, adding netcdf
#   support within CMake seems STUPIDLY complex. Will need to consider this more later..
# Currently, NETCDF_FORTRAN_BASE_DIR is populated when we load the netcdf ssm package
set(NETCDF_INCLUDE_DIRS $ENV{NETCDF_FORTRAN_BASE_DIR}/include)
include_directories(${NETCDF_INCLUDE_DIRS})
set(NETCDF_LIBRARY_DIRS $ENV{NETCDF_FORTRAN_BASE_DIR}/lib)
link_directories(${NETCDF_LIBRARY_DIRS})

# Load source list and define exec/libs
include(sourcelist)
add_executable(cancpl_gem ${coupler_source})
add_library(libagcm ${agcm_source})
add_library(libdiag ${diag_source})
include_directories(${PROJECT_SOURCE_DIR})
target_link_libraries(cancpl_gem PUBLIC
                        libdiag     # diag routines
                        libagcm     # agcm routines
                        esmf        # esmf library
                        netcdff     # NETCDF libs (below)
                        netcdf
                        hdf5_hl
                        hdf5
                        sz
                        z
                        curl
                        m)

