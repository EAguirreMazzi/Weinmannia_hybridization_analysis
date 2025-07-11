#filesystem
#1st convert to plink format
#for --geno: missing_proportion = 1-(min_individuals/total_individuals)  

plink --vcf ../WCA420_NGSready.vcf --make-bed --maf 0.05 --geno 1 --recode --out WCA420 --double-id
plink --vcf ../WCA420_NGSready.vcf --make-bed --maf 0.05 --geno 0.6666666666666667 --recode --out WCA420 --double-id
plink --vcf ../WCA420_NGSready.vcf --make-bed --maf 0.05 --geno 0.5 --recode --out WCA420 --double-id

#
PREFIX=WCA420
INPUT=${PREFIX}.bed
#software
admixture=/storage1/fs1/christine.e.edwards/Active/aguirre/conda/pkgs/admixture-1.3.0-0/bin/admixture
#run admixture
for K in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 
do
echo "starting K=$K at $(date)"
$admixture --cv ${INPUT} ${K} > log${K}.out
echo "finished K=$K at $(date)"
echo "OM MANI PADME HUM"
done
grep -h CV log*.out > CV_report.txt
