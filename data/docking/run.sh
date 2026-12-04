#!/bin/bash

#SBATCH --partition red




module load gromacs/2023.3

gmx mdrun -deffnm md -nb gpu -update gpu
