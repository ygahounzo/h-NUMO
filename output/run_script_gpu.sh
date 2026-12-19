#!/bin/bash

#SBATCH --job-name="test"
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH -t 10:00
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH -o out.log
#SBATCH -e err.log
#SBATCH --mail-type=NONE

# --- bfs-v13-skynet (COAPS): NVHPC 26.11 installed in $HOME/nvhpc ---
source /usr/share/Modules/init/bash
module use /unity/f1/ygahounzo/nvhpc/modulefiles
module load nvhpc/26.11
unset OMPI_FC OMPI_CC

# --- Other cluster (RCC): uncomment these and the ada4500/backfill2 lines instead ---
##SBATCH --gres=gpu:ada4500:1
##SBATCH -A backfill2
# NV=/gpfs/research/software/NVHPC/26.5/Linux_x86_64/26.5
# export PATH=$NV/comm_libs/mpi/bin:$NV/compilers/bin:$PATH
# export LD_LIBRARY_PATH=$NV/compilers/lib:$NV/cuda/lib64:$LD_LIBRARY_PATH

cp /unity/f1/ygahounzo/h-NUMO/bin/numo3d .

# srun -n 2 ./numo3d
mpirun -np 1 ./numo3d
