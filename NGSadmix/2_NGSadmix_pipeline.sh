#PATH TO INPUT/OUTPUT FILES
PREFIX=WCA470_min50
DATA=WCA470_NGSready.vcf.gz
OUTPUT=/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/${PREFIX}/
mkdir -p $OUTPUT
cd $OUTPUT

#PATH TO SOFTWARE
VCFTOOLS=/home/antares/vcftools/vcftools_0.1.13/cpp/vcftools
NGSADMIX=/home/antares/ngsadmix/NGSadmix
#RUN THE pipeline
#modify vcf so all #CHROM = 0
#awk 'BEGIN{FS="\t"; OFS="\t"} /^#/ {print} !/^#/ {$1="0"; print}' $DATA > $PREFIX.tmp
# REname GL as PL for BEAGLE formating to work...
#sed 's/ID=GL,/ID=PL,/; s/:GL/:PL/' $PREFIX.tmp > $PREFIX.ready.vcf
#rm $PREFIX.tmp

${VCFTOOLS} --gzvcf ${DATA} --out ${PREFIX} --BEAGLE-PL --chr 0
## compute missingees per individual in the dataset
${VCFTOOLS} --gzvcf ${DATA} --out ${PREFIX} --missing-indv


for K in {1..15}; do
    for i in {1..10}; do
        ${NGSADMIX} -likes ${PREFIX}.BEAGLE.PL -P 4 -o ${PREFIX}_${K}_rep${i} \
        -K $K \
        -misTol 0.05 \
        -minMaf 0.05 \
        -minInd $(( 470 * 6/15 )) \
        -tol 0.000010 \
        -tolLike50 0.1 \
        -maxiter 10000
    done
done
# -misTol 0.2 \

echo "K rep likelihood" > best_like_allK.txt
for K in {1..15}; do
    for i in {1..10}; do
        echo "$K $i $(cat ${PREFIX}_${K}_rep${i}.log | grep 'best like'| cut -d= -f2 | cut -d' ' -f1)" >> best_like_allK.txt
    done
done