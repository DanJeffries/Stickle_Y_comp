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
#SBATCH --job-name=BEDTOOLS_ATrichness
#SBATCH --output=%x_%A-%a.out
#SBATCH --error=%x_%A-%a.err

REF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/00_Assembly_Annotation/Gw.AX_Y.fasta
GFILE=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/08_repeats_analysis/AT_richness/Gw.AX_Y.gfile
OUTPREFIX=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/08_repeats_analysis/AT_richness/Gw.AX_Y.ATrichness

# Create 1kb windows across the genome
# genome.file should be a tab-delimited file: "chrName size"
bedtools makewindows -g $GFILE -w 10000 > ${OUTPREFIX}.bed

# Calculate AT/GC content
# -fi is your reference FASTA, -bed is the windows you just made
bedtools nuc -fi $REF -bed ${OUTPREFIX}.bed > ${OUTPREFIX}.nuc.out

