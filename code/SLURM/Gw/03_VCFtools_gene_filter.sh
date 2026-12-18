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

VCF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/VCFs/masked/Ga_FEMALES_Gw_Phased_hybrids_Miss80_MASKED.vcf.gz

## gene locations taken from the gff: /storage/research/iee_evol/StickleYproject_DJandZY_20241016/00_Assembly_Annotation/Gw.braker.annotation.gff 
## grep 'gene' Gw.braker.annotation.gff | grep 'chr' | cut -f1,4,5 > genes.txt

INCLUDE_BED=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/00_Assembly_Annotation/genes.txt

MASKED_GENIC_VCF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/VCFs/masked/Ga_FEMALES_Gw_Phased_hybrids_Miss80_MASKED_GENESonly

vcftools --gzvcf $VCF \
	 --bed $INCLUDE_BED \
	 --recode \
	 --out $MASKED_GENIC_VCF


