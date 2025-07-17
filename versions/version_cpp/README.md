# AVBP Gradient Computation - C++ Version

This is a C++ implementation of the AVBP gradient computation code, translated from the original Fortran version. The code computes gradients for various quantities (velocity, species, pressure, temperature) on an unstructured grid.

## Requirements

- C++17 compatible compiler
- CMake (>= 3.10)
- MPI library
- OpenMP support

## Building the Code

```bash
mkdir build
cd build
cmake ..
make
```

This will create the `test` executable in the build directory.

## Code Structure

- `include/`: Header files
  - `type_defs.hpp`: Data structure definitions
  - `param_defs.hpp`: Parameter definitions and constants
  - `grid.hpp`: Grid class definition
  - `ngrad.hpp`: Gradient computation declarations

- `src/`: Source files
  - `main.cpp`: Main program
  - `ngrad.cpp`: Gradient computation implementations

## Features

- OpenMP parallelization for performance
- MPI support for distributed computing
- Modern C++ implementation using STL containers
- Equivalent functionality to the original Fortran version

## Performance Measurements

The code measures and reports timing for different components:
- Gradient computation for velocity (w)
- Gradient computation for species (w_spec)
- Gradient computation for pressure
- Gradient computation for temperature
- Conservative tensor operations

Each operation's timing is broken down into:
- Gather operations
- Gradient computations
- Scaling operations
- Scatter operations

## Usage

Run the executable with:

```bash
mpirun -np <num_processes> ./test
```

The program will perform gradient computations and output timing results. 