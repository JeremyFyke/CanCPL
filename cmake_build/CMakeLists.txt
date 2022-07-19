cmake_minimum_required(VERSION 3.10)
project(cancpl_chatter)
enable_language(Fortran)
add_executable(cancpl_chatter
                chatter_test_main.F90
                com_cpl.F90
                mpi_types.F90 )
target_include_directories(cancpl_chatter PUBLIC
                            "{PROJECT_BINARY_DIR}")

set(CMAKE_Fortran_FLAGS "-convert big_endian -align array32byte -assume byterecl -fp-model source -fpe0 -traceback -stand f08" CACHE STRING "Fortran compiler flags" FORCE)
set(CMAKE_Fortran_FLAGS_DEBUG "-g -ftrapuv")
set(CMAKE_Fortran_FLAGS_RELEASE "-O2")

