rm(list = ls())
library(vcfR)
library(admixtools)
library(tidyverse)
library(ape)
#admixtools::run_shiny_admixtools()
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")
path_to_vcf <- "2_hybridization/central_andes/v6/phylogenomics/indiv_ALL/populations.snps.vcf"

#dir.create(fpath,recursive = T)
#First edit vcf so that we can put in in plink and define linkage for each loci
vcf<-read.vcfR(path_to_vcf)
#vcf<-SNPfiltR::distance_thin(vcf, min.distance = 36)
#first keep only individuals to use
popmap<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
popmap<-popmap[!popmap$species %in% c("boliviensis", "tinctoria", "mauritiana"),]
vcf@gt <- vcf@gt[,colnames(vcf@gt) %in% c("FORMAT", popmap$Sequence_ID)]


# since all loci have to be assigned to CHRM = 0 I will put all the SNPS of each loci them in a "window" within 100 bp the 
#next loci will be 500 bp beyond,
#this way i can define linkage blok of 100 later in admixtools and keeping each rad-loci independent, tricky but does the job
snp_per_loci<-aggregate(vcf@fix[,2],list(loci=vcf@fix[,1]), FUN=length)
max<-500
LDblock <- (0:100)
loci<-vcf@fix[,1]
position<-vcf@fix[,2]
for(i in seq_along(snp_per_loci$loci)){
  LDblock <- LDblock+max
  curr_loci_snps<-sum(loci == snp_per_loci$loci[i])
  curr_loci_snps_i<-which(loci == snp_per_loci$loci[i])
  position[curr_loci_snps_i] <- sample(LDblock, curr_loci_snps)
}
vcf@fix[,1]<- 0
vcf@fix[,2]<- position
write.vcf(vcf, paste0(fpath, "vcf_renamed_loci.vcf.gz"))


#NOW RUN PLINK IN DEBIAN WSL....
# ... do that first them
#EDIT THE .FAM FILE (produced by plink) to include populations in the phenotype field ($1)
fam<-read.table(paste0(fpath,"All_and_trich.fam"))
#since
popmap$Sequence_ID == fam$V1
#then
fam$V1 <- popmap$species
write.table(fam,paste0(fpath,"All_and_trich.fam"), row.names = F, col.names = F, quote = F, sep = "\t")
