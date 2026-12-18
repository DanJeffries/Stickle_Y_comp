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
#SBATCH --job-name=VCFtools_stats_unfiltered
#SBATCH --output=%x_%A-%a.out
#SBATCH --error=%x_%A-%a.err

module load VCFtools/0.1.16-GCC-10.3.0


VCF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/13_popgen/Sardell_hybrid_call_tests/wheatlandi.masked.chrXIX.minQ999.mindepth26.maxdepth52.minGQ20.recode.vcf

KEEP=/storage/homefs/dj20y461/Stickleback/Stickle_Y_comp/code/SLURM/Gw/keep_hyb_Females.list


STATS_DIR=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/13_popgen/Sardell_hybrid_call_tests

if [ ! -d "$STATS_DIR" ]; then
  mkdir $STATS_DIR
fi

STATS_OUT=$STATS_DIR/wheatlandi.masked.chrXIX.minQ999.mindepth26.maxdepth52.minGQ20

vcftools --gzvcf $VCF \
	 --site-depth \
	 --out $STATS_OUT

#vcftools --gzvcf $VCF \
#         --site-mean-depth \
#         --out $STATS_OUT

#vcftools --gzvcf $VCF \
#         --site-quality \
#         --out $STATS_OUT

#vcftools --gzvcf $VCF \
#         --missing-indv \
#         --out $STATS_OUT

#vcftools --gzvcf $VCF \
#         --missing-site \
#         --out $STATS_OUT


#vcftools --gzvcf $VCF \
#	 --keep $KEEP \
#         --hardy \
#         --out $STATS_OUT


###
#MAX_MISS=0.90 # 0.98 
#MIN_DP=15 # 20

#vcftools --gzvcf $VCF \
#	 --maf 0.1 \
#	 --remove-indels \
#	 --hwe 0.05 \
#	 --max-missing 0.90 \
#	 --minDP 15 \
#	 --recode \
#	 --out $FILTERED_OUT


