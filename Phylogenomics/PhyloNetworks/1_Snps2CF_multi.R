# load libraries
library(pegas)
library(foreach)
library(doMC)
library(vcfR)

#
source("C:/Users/aedua/Documents/Weinmannia/PROJECTS/SNPs2CF/functions_v1.6.R");
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"phylogenomics/PhyloNetworks/")
#dir.create(fpath)
#all snps

library(ape)
nexus<-read.nexus.data("2_hybridization/central_andes/v6/phylogenomics/SVDQ/All_notaxpar/All_notaxpar.nex")

#Load Imap and remove all but one outgroup species
imap <-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
imap <- imap[!imap$species %in% c("tinctoria","boliviensis","mauritiana"),] 
species<-unique(imap$species)
nexus<- nexus[imap$Sequence_ID]

#

row.names(pre_phy)
dim(pre_phy)
pre_phy<-do.call(rbind,nexus)
pre_phy<-pre_phy[,colSums(pre_phy=="?")/nrow(pre_phy) >= 0.25]

phy_header=paste0(nrow(pre_phy)," ",ncol(pre_phy))
pre_phy<-cbind(row.names(pre_phy),apply(pre_phy, 1, paste0, collapse = ""))

imap<- imap[imap$Sequence_ID %in% row.names(pre_phy),]

dim(pre_phy)
#
sink(paste0(fpath, "vcf2phy_multi.phy"))
write.table(phy_header,col.names = F, row.names = F, quote = F)
write.table(pre_phy, row.names = F, col.names = F,quote = F, sep = "     ")
sink()

write.table(cbind(traits=imap$Sequence_ID,species=imap$species), file = paste0(fpath, "imap_species_multi.txt"), row.names = F, col.names = T, quote=F, sep="\t")


args(SNPs2CF)
output <- SNPs2CF(seqMatrix=paste0(fpath, "vcf2phy_multi.phy"),
                  outgroup="trichosperma",
                  ImapName=paste0(fpath, "imap_species_multi.txt"),
                  max.SNPs = 7241 , bootstrap=TRUE,between.sp.only = T,
                  outputName=paste0(fpath, "SNPs2CF_allquartets_bootstrap_multi.csv"),
                  save.progress=FALSE, cores=1);

fpath
docker run -it -p 80:80 -v ${PWD}:/mnt/ --rm eduar2/phylonetworks:0
