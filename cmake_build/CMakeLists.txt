cmake_minimum_required(VERSION 3.10)
project("CanCPL-GEM")
set(CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR} ${CMAKE_MODULE_PATH}) # make CMAKE search for additional *.cmake files 
                                                                  # along side the CMakeLists.txt file
# Load Compiler Specs
include(compiler_definitions)
enable_language(Fortran)

# Load source list and define exec
include(sourcelist)
add_executable(cancpl_chatter ${coupler_source})
target_include_directories(cancpl_chatter PUBLIC
                            ${PROJECT_SOURCE_DIR})

