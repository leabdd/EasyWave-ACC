#!/bin/bash

# Do not forget to select a proper partition if
# the default one is no fit for the job!

#SBATCH --output=out.%j
#SBATCH --error=err.%j
#SBATCH --nodes=1          # number of nodes
#SBATCH --ntasks=1         # number of processor cores (i.e. tasks)
#SBATCH --exclusive
#SBATCH --time=00:10:00    # walltime
#SBATCH --gres=gpu:1

# Good Idea to stop operation on first error.
set -e

# Load environment modules for your application here.
source /etc/profile.d/modules.sh
module purge
module load nvhpc

# Actual work starting here.
# srun ../bin/easyWaveACC -grid g08r1Medi.btm -source uz.piHellenicW.84_21_09.grd -time 180 -poi poiMedi.poi
srun make all
