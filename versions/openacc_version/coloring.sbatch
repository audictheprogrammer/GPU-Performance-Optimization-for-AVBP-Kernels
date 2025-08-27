#!/bin/bash
#SBATCH --job-name=COLORING_NCU_REPEAT10
#SBATCH --output=output_%j.txt
#SBATCH --error=error_%j.txt
#SBATCH --partition=rome
#SBATCH --gres=gpu:01
#SBATCH --time=16:00:00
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
ncu -o ncu_coloring_ngrad_repeat10 ./exe_NV > ncu_coloring_ngrad_repeat10.txt
