cmake_minimum_required(VERSION 3.18)
project(miniapp_avbp_gradient Fortran)

# Set the Fortran compiler and flags
enable_language(Fortran)

# Compiler options
set(CMAKE_Fortran_COMPILER amdflang)

# Set build type to Release by default
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Set compiler flags for different build types
set(CMAKE_Fortran_FLAGS_RELEASE "-fopenmp --offload-arch=gfx942 -O3 -fconvert=big-endian -cpp")
set(CMAKE_Fortran_FLAGS_DEBUG "-g -v -cpp")

# Create a directory to store all module files
set(MOD_DIR ${CMAKE_BINARY_DIR}/mod)
file(MAKE_DIRECTORY ${MOD_DIR})
set(CMAKE_Fortran_MODULE_DIRECTORY ${MOD_DIR})

# Gather all sources (Fortran 90)
file(GLOB_RECURSE MODULES_SRC MODULES/*.f90)
file(GLOB_RECURSE SUBR_SRC SUBR_FUNC/*.f90)
file(GLOB_RECURSE PROG_SRC PROG/test.f90)

# Combine all source files
set(ALL_SOURCES
    ${MODULES_SRC}
    ${SUBR_SRC}
    ${PROG_SRC}
)

# Create the executable
add_executable(test ${ALL_SOURCES})

# Include the module directory for finding .mod files during build
target_include_directories(test PRIVATE ${MOD_DIR})

