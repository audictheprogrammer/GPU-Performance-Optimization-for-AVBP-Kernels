# MiniApp AVBP Gradient

## Description
This repository represents a mini-app that reproduces the gradient computation code inside AVBP. This mini-app was extracted from the test case PRECCINSTA burner(3M~ cells). This code uses the GPU programming model OpenACC. This repo was itinitally made in the context of the Internship "GPU Performance Optimization for AVBP kernels", conducted at Cerfacs by Audic XU, in 2025.

The repository is structured as follows:
- **`data/`**: Contains input data for performing gradient operations.
- **`results/`**: Contains files with execution times for different runs.
- **`versions/`**: Includes a OpenACC version of the code.

## Branches
- **`naive`**: Initial code, `Naive`.
- **`xu`**: Tuned OpenACC's parallel parameters (num_workers, vector_length) + collapsed loops, `Naive Optimized`.
- **`acc_loop_v1`**: `Kernel Fusion V1` implementation.
- **`acc_loop_v2`**: `Kernel Fusion V2` implementation.
- **`acc_loop_v3`**: `Kernel Fusion V3` implementation.
- **`coloring`**: Used the coloring approach to eliminate atomic operations, `Coloring`.
- **`bandiwdth`**: Contains the exact formula used to compute memory bandwidth.

## Getting Started
### Prerequisites
- A compatible compiler (e.g., NVIDIA HPC SDK for OpenACC)
- Make utility

### Compilation
Depending on the compiler and programming model you want to use, modify the `Makefile` accordingly and then compile the code:
```sh
make
```
This will generate the `exe_NV` executable.

### Running the Test
Once compiled, execute the miniapp as follows:
```sh
./exe_NV
```
This will run the gradient computation using the provided data.

## Repository Usage Policy
This repository is private and restricted to authorized users who have been granted access. The following conditions apply:
- **Non-commercial usage only**: The software and its contents cannot be used for commercial purposes.
- **Restricted distribution**: Only users with access to this repository are allowed to use and modify the code.
- **No public sharing**: Redistribution or public dissemination of this code is not permitted.

## License
This project is licensed under a **restricted-use license**. Permission is granted solely to authorized users within the repository. Unauthorized distribution, modification, or commercial use is strictly prohibited.

## Contribution
Contributions are welcome from authorized users. If you would like to contribute:
1. Fork the repository (if permitted).
2. Create a new branch.
3. Make your modifications.
4. Submit a merge request.

For major changes, please discuss with the maintainers before making modifications.

## Contact
For any questions or issues, please reach out to the repository maintainers via GitLab.

