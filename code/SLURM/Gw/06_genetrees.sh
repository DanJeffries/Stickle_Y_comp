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
#SBATCH --job-name=make_gene_trees
#SBATCH --output=%x_%A-%a.out
#SBATCH --error=%x_%A-%a.err

module load SAMtools/1.13-GCC-10.3.0 
module load VCFtools/0.1.16-GCC-10.3.0
module load Nextflow/24.04.4


## Gw reference without the Y 
REF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/00_Assembly_Annotation/Gw.AX.fasta
REF_INDEX=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/00_Assembly_Annotation/Gw.AX.fasta.fai

## index the reference if needed
if [ ! -f "$REF_INDEX" ]; then
  samtools faidx $REF
fi

## VCF with phased genotypes
VCF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/13_popgen/Gw_VCF/phased.haploid.diploid.vcf
#FILTERED_VCF=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/13_popgen/Gw_VCF/phased.haploid.diploid.miss80

MAX_MISS=0.8

## Filter the VCF if needed. There is no info in here regarding GT quality so I am just filtering based on missingness
#if [ ! -f "${FILTERED_VCF}.recode.vcf" ]; then
#  vcftools --vcf $VCF \
#           --max-missing $MAX_MISS \
#           --recode \
#           --out $FILTERED_VCF 
#fi

## compress and index the VCF

#GZVCF_FILTERED=${FILTERED_VCF}.recode.vcf.gz
#GZVCF_INDEX=${FILTERED_VCF}.recode.vcf.gz.tbi

## now using phased Gw genotypes combined with the Ga females.
GZVCF_FILTERED=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/VCFs/masked_reps_and_hemizyg/Ga_FEMALES_Gw_Phased_hybrids_Miss80_Rep1nMASKED.vcf.gz
GZVCF_INDEX=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/VCFs/masked_reps_and_hemizyg/Ga_FEMALES_Gw_Phased_hybrids_Miss80_Rep1nMASKED.vcf.gz.tbi


## compress the VCF if needed
#if [ ! -f "$GZVCF_FILTERED" ]; then
#  bgzip ${FILTERED_VCF}.recode.vcf 
#fi
#
### index the VCF if needed
#
#if [ ! -f "$GZVCF_INDEX" ]; then
#  tabix -p vcf $GZVCF_FILTERED
#fi

## Make the consensus sequences for each sample

SAMPLES=$(bcftools query -l $GZVCF_FILTERED)

echo $SAMPLES

CONSENSUS_OUTDIR=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/GaFEM_GwHYB_Rep1nMASKED_consensuses

if [ ! -d "$CONSENSUS_OUTDIR" ]; then
  mkdir $CONSENSUS_OUTDIR
fi

CHROM=chr12

for SAMPLE in $SAMPLES; do
    if [ ! -f "$CONSENSUS_OUTDIR/${SAMPLE}_${CHROM}.fasta" ]; then
    	samtools faidx $REF $CHROM | bcftools consensus -s $SAMPLE $GZVCF_FILTERED > $CONSENSUS_OUTDIR/${SAMPLE}_${CHROM}.fasta
    fi
done

## I renamed the sequences in the resulting files so that the sample name was in there (using sed), then I concatenated (using cat) them into a single fasta. 
## see one liner here: for i in *; do j=$(echo $i | cut -f-3 -d '_'| sed 's/_chr12.fasta//g'); echo $j; sed -i "s/>chr12/>${j}_chr12/g" $i; done 

CONCAT_ALIGNMENT=$CONSENSUS_OUTDIR/Ga_Gw_all_phased_${CHROM}_Rep1nMASKED.fasta

## Now run the Automated-Window-Sliding nextflow pipeline. 

NF_OUT=/storage/research/iee_evol/StickleYproject_DJandZY_20241016/17_gene_trees/NF_window_trees_GwGa_Rep1nMASKED_100kb

if [ ! -d "$NF_OUT" ]; then
  mkdir $NF_OUT
fi

export NXF_HOME=${NF_OUT}/.nextflow
export NXF_PLUGINS_DIR=${NF_OUT}/.nextflow/plugins

nextflow run \
	 ggruber193/automated-window-sliding \
 	 -profile singularity \
	 -w $NF_OUT \
	 --input $CONCAT_ALIGNMENT \
	 --window_size 100000 \
	 --step_size 10000 \
	 --outdir $NF_OUT 
