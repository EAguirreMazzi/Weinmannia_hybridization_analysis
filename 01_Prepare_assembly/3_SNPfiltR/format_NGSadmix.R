rm(list = ls())
library(vcfR)
convert_gl_to_pl <- function(gl_string) {
  if (is.na(gl_string)) return(NA) # Handle NA values
  gl_values <- as.numeric(unlist(strsplit(gl_string, ","))) # Split and convert to numeric
  max_gl <- max(gl_values, na.rm = TRUE) # Maximum GL
  pl_values <- -10 * (gl_values - max_gl) # Convert to PL
  pl_values <- round(pl_values) # Round to nearest integer
  paste(pl_values, collapse = ",") # Recombine as a string
}
vcfR<-read.vcfR("2_hybridization/central_andes/v5/v1/WCA470.SNPfiltr.usnps.vcf.gz")
#remove outgroups for NGS admix and other analisis
#vcfR@gt<-vcfR@gt[,-which(colnames(vcfR@gt) %in% c("fuen_21999_1", "fuen_22001_1", "sego_1_2", "sego_2_1", "sego_4_1"))]

#calculate PL from GL and append it to VCF
GT <-  extract.gt(vcfR, element = "GT")
GL <-  extract.gt(vcfR, element = "GL")
# Apply the function to the matrix
PL <- apply(GL, c(1, 2), convert_gl_to_pl)
# View result
head(GL[,1:3])
head(PL[,1:3])
dim(GT)==dim(PL)

# make new @gt with GT and PL
new_gt <-  matrix(
  mapply(function(x, y) paste(x, y, sep = ":"), GT, PL),
  nrow = nrow(GT)
)
new_gt<-gsub("NA:NA", NA, new_gt)
head(new_gt[,1:3])
original_colnames<- colnames(vcfR@gt)
vcfR@gt  <- cbind(rep("GT:PL", nrow(vcfR@gt)), new_gt)
colnames(vcfR@gt) <- original_colnames

#Now lets rename loci so that they are all 0 and create an index file for all loci so that each has unique CHROM:POS combination in BEAGLE
fix<-vcfR@fix
fix[,1]<-0
fix[,2]<- 1:nrow(vcfR@fix)
vcfR@fix<-fix
#
vcfR@meta<-c(vcfR@meta[1:7],
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=PL,Number=1,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">",
    vcfR@meta[14]
)



#WRITE file in the location for analisis  with NGSADMIX
#dir.create("2_hybridization/central_andes/v5/NGSadmix/")
write.vcf(vcfR,
  "2_hybridization/central_andes/v5/NGSadmix/WCA470/WCA470_NGSready.vcf.gz")
#R.utils::gunzip("2_hybridization/central_andes/v4/NGSadmix/W420CA/WCA420_NGSready.vcf.gz", overwrite=TRUE)



