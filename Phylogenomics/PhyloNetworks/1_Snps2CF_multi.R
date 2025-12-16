#IMPORTAT NOTE this approach MULTI using vcf2Phylip, has problems:
#for some reason not all SNPquartets are writen 


# load libraries
library(pegas)
library(foreach)
library(doMC)
library(vcfR)

toy<-"yes"
#
source("C:/Users/aedua/Documents/Weinmannia/PROJECTS/SNPs2CF/functions_v1.6.R");
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"phylogenomics/PhyloNetworks/multi/")
#dir.create(fpath)
vcfR <- read.vcfR("2_hybridization/central_andes/v6/phylogenomics/RAxML/filt_10X/species_tree/populations.snps.vcf")
imap <-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
imap<- imap[imap$Sequence_ID %in% colnames(vcfR@gt)[-1],]
imap <- imap[!imap$species %in% c("tinctoria","boliviensis","mauritiana"),] 


#all snps
vcfR@gt <- vcfR@gt[,c("FORMAT",imap$Sequence_ID)]
vcfR <- SNPfiltR::distance_thin(vcfR , min.distance = 36)

#rename samples
colnames(vcfR@gt) <- c("FORMAT",imap$index)
vcfR::write.vcf(vcfR, paste0(fpath, "usnps.vcf.gz"))
wd1<-getwd()
vcf2phylip(wd=fpath, vcf.name="usnps.vcf.gz", total.SNPs=2144, replace.missing=T, random.phase=TRUE,cores=4,output.name="random_phase_on.phy")
vcf2phylip(wd=fpath, vcf.name="usnps.vcf.gz", total.SNPs=2144, replace.missing=T, random.phase=FALSE,cores=4,output.name="random_phaseo_off.phy")
setwd(wd1)


#Load Imap and remove all but one outgroup species
write.table(cbind(alleles=paste0(rep(imap$index, each=2), c("_0", "_1")),species=rep(imap$species, each=2)),
file = paste0(fpath, "imap_species_multi.txt"), row.names = F, col.names = T, quote=F, sep="\t")
# subset specimens for a toy dataset

source("/storage1/fs1/christine.e.edwards/Active/aguirre/SNPs2CF/functions_v1.6.R");
SNPs2CF(seqMatrix=paste0(fpath, "random_phase_on.phy"),
                  ImapName=paste0(fpath, "imap_species_multi.txt"),
                 bootstrap=TRUE,between.sp.only = T,n.quartets="all",
                 outputName=paste0(fpath, "SNPs2CF_random_phase_between_sp.csv"),
                  save.progress=TRUE, cores=8);
args(SNPs2CF)

#It would be interesting to try all one day (see below, but it is computationally really expensive!)

# SNPs2CF(seqMatrix="random_phase_on.phy",
#                  ImapName="imap_species_multi.txt",
#                 bootstrap=TRUE,between.sp.only = F, # if between.sp.only = F, then n.quartets will be treated as = all
#                  max.quartets =62117055,
#                  outputName="SNPs2CF_random_phase_all.csv",
#                  save.progress=TRUE);



#put his command on a scrpt and run

bsub -G compute-christine.e.edwards -q general -R "rusage[mem=32GB]" \
     -a "docker(r-base:4.0.3)" /bin/bash -c \
     "Rscript SNPs2CF.R"

args(SNPs2CF)
docker run -it -p 80:80 -v ${PWD}:/mnt/ --rm eduar2/phylonetworks:0
## Once this has run we need to merge al concordance factors for quartets since we use save.progress


args(combine.CF.table)

combine.CF.table(wd = "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/multi/",
    folder.names = c("temp_12-56-30"), pattern = ".temp.csv$",
    output = "multi_SNPs2CF_ALL.csv")



#subset quartets there ~34 million is just too much.

 all_quartets_CF<- read.csv("multi_SNPs2CF_ALL.csv")

quartet_names<-paste(all_quartets_CF$t1,all_quartets_CF$t2,all_quartets_CF$t3,all_quartets_CF$t4 , sep = "_")


