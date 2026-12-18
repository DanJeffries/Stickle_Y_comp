#!/bin/bash

#----------------------
#SBATCH --account=paygo
#SBATCH --wckey=IEE_EVOL_FITNESS
#----------------------

#SBATCH --partition=bdw
#SBATCH --time=12:00:00 
#SBATCH --nodes=1
#SBATCH --tasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --export=NONE
#SBATCH --job-name=TRF_Gw
#SBATCH --output=%x_%A-%a.out
#SBATCH --error=%x_%A-%a.err

module load TRF/4.09.1-GCC-10.3.0

REF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/00_Assembly_Annotation/Gw.AX_Y.fasta

trf $REF 2 7 7 80 10 50 500 -f -d -m -h -ngs



