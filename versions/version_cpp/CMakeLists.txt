cmake_minimum_required(VERSION 3.10)
project(avbp_gradient_cpp)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find MPI package
find_package(MPI REQUIRED)
find_package(OpenMP REQUIRED)

# Include directories
include_directories(${MPI_INCLUDE_PATH})
include_directories(${CMAKE_SOURCE_DIR}/include)

# Add source files
set(SOURCES
    src/main.cpp
    src/ngrad.cpp
)

# Create executable
add_executable(test ${SOURCES})

# Link libraries
target_link_libraries(test PRIVATE ${MPI_CXX_LIBRARIES} OpenMP::OpenMP_CXX)

# Set compiler flags
target_compile_options(test PRIVATE
    -Wall
    -Wextra
    -O3
    ${OpenMP_CXX_FLAGS}
)

# Install target
install(TARGETS test DESTINATION bin) 