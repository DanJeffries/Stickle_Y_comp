#!/bin/bash

#----------------------
#SBATCH --account=paygo
#SBATCH --wckey=IEE_EVOL_FITNESS
#----------------------

#SBATCH --partition=bdw
#SBATCH --time=02:00:00 
#SBATCH --nodes=1
#SBATCH --tasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --export=NONE
#SBATCH --job-name=VCFtools_mask
#SBATCH --output=%x_%A-%a.out
#SBATCH --error=%x_%A-%a.err

module load VCFtools/0.1.16-GCC-10.3.0

VCF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/VCFs/masked/Ga_FEMALES_Gw_Phased_hybrids_Miss80_IDs.vcf.gz

REPEATMASKER_GFF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/08_repeats_analysis/2_repeatmasker_softmask/Gw.AX_Y.fasta.out.gff
MASK=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/08_repeats_analysis/2_repeatmasker_softmask/Gw.AX_Y.fasta.out.gff

EXCLUDE_BED=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/VCFs/masked_reps_and_hemizyg/mask_reps_and_1n_1kb_windows.bed

if [ ! -f "$EXCLUDE_BED" ]; then
  grep -v '#' $MASK | cut -f1,4,5 > $EXCLUDE_BED
fi

MASKED_VCF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/VCFs/masked_reps_and_hemizyg/Ga_FEMALES_Gw_Phased_hybrids_Miss80_Rep1nMASKED.vcf.gz

vcftools --gzvcf $VCF \
	 --exclude-bed $EXCLUDE_BED \
	 --recode \
	 --out $MASKED_VCF


