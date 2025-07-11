

#data and WD
vcf="vcf_renamed_loci.vcf.gz"
species_tree="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/phylogeny/phy10X/species_tree/phy10X_ML_speciesTree_rooted.nw"
PREFIX="phyALL"
WD="/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/admixtools/${PREFIX}/"
cd $WD
#scripts and program
plink="/home/antares/plink/plink"

#rename crom to 0 (not needed since we did in R already)
#zcat $vcf | awk '{if ($1 !~ /^#/) $1="0"; print}' OFS='\t' | gzip > data.vcf.gz

#run plink
$plink --vcf $vcf --biallelic-only strict --make-bed --out $PREFIX --double-id
