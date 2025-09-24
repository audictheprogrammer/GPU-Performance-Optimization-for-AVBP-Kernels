#!/bin/bash
#SBATCH --job-name=NCU_COLOR_COLOR_first_colors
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
# ncu --set full -f -o ncu_benchmark_color_color_atomic ./exe_NV > ncu_benchmark_color_color_atomic.txt
# ncu --set full -f -o ncu_benchmark_color_color ./exe_NV > ncu_benchmark_color_color.txt
# ncu --set full -f -o ncu_benchmark_color_color_atomic_first_colors ./exe_NV > ncu_benchmark_color_color_atomic_first_colors.txt
ncu --set full -f -o ncu_benchmark_color_color_first_colors ./exe_NV > ncu_benchmark_color_color_first_colors.txt

# nsys profile --force-overwrite true -o ncu_benchmark_color_color_v3 ./exe_NV >ncu_benchmark_color_color_v3.txt