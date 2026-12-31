#!/bin/bash
#
#SBATCH --job-name=Kp0.80
#SBATCH --output=console.log
#SBATCH -n 1                    # Request 1 task
#SBATCH -N 1                    # Request 1 node
#SBATCH --tasks-per-node=1      # Request 1 task per node
#SBATCH --cpus-per-task=36      # Request 18 cores (2 threads) for 1 task
#SBATCH --time=11:40:00
#SBATCH -p express3
#SBATCH --mail-type=ALL

# Set the number of OpenMP threads to 36 (for multi-threading)
export OMP_NUM_THREADS=36
date
./organl.o prog0_1296000.obj DGO LIP
date
