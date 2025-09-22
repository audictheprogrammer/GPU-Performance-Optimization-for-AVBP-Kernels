#!/bin/bash
#SBATCH --job-name=NCU_ACC_LOOP_V3
#SBATCH --output=output_%j.txt
#SBATCH --error=error_%j.txt
#SBATCH --partition=gpua30
#SBATCH --gres=gpu:01
#SBATCH --time=6:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

export SLURM_UNBUFFEREDIO=1

echo "Job started on $(hostname) at $(date)"

module load avbp/7.X_nvhpc-24.1-gpu

cd /scratch/coop/xu/miniapp_avbp_gradient_lfs/versions/openacc_version

# Compile
make clean
make

echo "Compilation finished at $(date)"

# Run executable
ncu --set full -f -o ncu_benchmark_acc_loop_v3 ./exe_NV > ncu_benchmark_acc_loop_v3.txt
# nsys profile --trace=cuda,openacc,osrt --force-overwrite true -o nsys_benchmark_acc_loop_v3 ./exe_NV > nsys_benchmark_acc_loop_v3.txt
# ncu --set roofline -f -o ncu_benchmark_acc_loop_v3_roofline ./exe_NV > ncu_benchmark_acc_loop_v3_roofline.txt