#PATH TO INPUT FILES
# PREFIX=CA330_hardy_weinberg_noGroup2
# WD=/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v1/NGSadmix/hardy_weinberg/noGroups2
# MODEL=estimateHardyWeinberg
#
PREFIX=CA330_indReps_noGroup
WD=/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v1/NGSadmix/indReps/noGroup2
MODEL=estimateIndReps
#
## the rest shul be da same
DATA=/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v1/data/
VCF=CA330_m100_bi_u_TIGER.vcf.gz
SAMPLE_GROUPS=CA330_m100_bi_u_sample_groups.txt
#PATH TO SOFTWARE
TIGER=/home/antares/Tiger/tiger
VCFTOOLS=/home/antares/vcftools/vcftools_0.1.13/cpp/vcftools
NGSADMIX=/home/antares/ngsadmix/NGSadmix
#Infer the probability distributions of all parameters, i.e. error rates, alpha, beta and the allele frequencies.
gunzip ${DATA}${VCF}
${TIGER} task=${MODEL} vcf=${DATA}$(basename ${VCF} .gz) groups=${DATA}${SAMPLE_GROUPS} batches=${DATA}${SAMPLE_GROUPS} algo=MLE
mv ${DATA}/$(basename ${VCF} .vcf.gz)_errorRates.txt .
mv ${DATA}/$(basename ${VCF} .vcf.gz)_individualGenotypeFrequencies.txt .
#The mean of the posterior distribution for alpha and beta are in file test_alphaBeta.txt. The error rates for the two simulated depths are in file test_errorRates.txt.
#Adjust PL
#This command will adjust the PL values in the VCF file with the error rate estimated from both homozygous and heterozygous sites
${TIGER} task=adjustPL vcf=${DATA}$(basename ${VCF} .gz) errorRates=$(basename ${VCF} .vcf.gz)_errorRates.txt errorModel=1

#This command produces the file test_adjustedPL.vcf.gz, where the PL values have been corrected to reflect the genotyping error. This is the file that should be used in subsequent analyses.
mv ${DATA}/$(basename ${VCF} .vcf.gz)_adjustedPL.vcf.gz . 
gunzip $(basename ${VCF} .vcf.gz)_adjustedPL.vcf.gz
${VCFTOOLS} --vcf $(basename ${VCF} .vcf.gz)_adjustedPL.vcf --out ${PREFIX} --BEAGLE-PL --chr 0
for K in {2..11}; do
    ${NGSADMIX} -likes ${PREFIX}.BEAGLE.PL -K ${K} -P 8 -o ${PREFIX}_${K}
done