# load libraries
library(pegas)
library(foreach)
library(doMC)
library(vcfR)

#
source("C:/Users/aedua/Documents/Weinmannia/PROJECTS/SNPs2CF/functions_v1.6.R");
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"phylogenomics/PhyloNetworks/2alleles/")
dir.create(fpath)
#all snps
path_vcf <-"2_hybridization/central_andes/v6/phylogenomics/indiv_ALL/populations.snps.vcf"
vcfR<- read.vcfR(path_vcf)
vcfR<-SNPfiltR::distance_thin(vcfR = vcfR, min.distance = 36)

#Load Imap and remove all but one outgroup species
imap <-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
imap <- imap[!imap$species %in% c("tinctoria","boliviensis","mauritiana"),] 
species<-unique(imap$species)
# remove those from vcf file as well
vcfR@gt<-vcfR@gt[,colnames(vcfR@gt) %in% c("FORMAT",imap$Sequence_ID)]


# Make a consensus sequence for each species retaining BOTH THE MOST common AND THE ALTERNATE allele in each species (population), NOT using IUPAC ambiguities
alleles<- t(extract.gt(vcfR, return.alleles = T))

pre_phy <- matrix(NA, ncol = ncol(alleles) ,nrow = length(species)*2, 
                 dimnames= list(paste0(rep(species, each=2), c("_0","_1")), colnames(alleles)))



dim(pre_phy)
for(sp in seq_along(species)){
    for(loci in seq_along(colnames(alleles))){
        print(paste0( sp," ", loci, " OM MANI PADME HUM "))
        curr_sp        <- species[sp]
        curr_specimens <- imap$Sequence_ID[imap$species %in% curr_sp]
        curr_loci      <-  colnames(alleles)[loci]
        a<-alleles[curr_specimens,curr_loci]
        allele_count<-aggregate(unlist(strsplit(a, "/")), list(A=unlist(strsplit(a, "/"))), FUN=length)
        allele_count<-allele_count[order(allele_count$x, decreasing = TRUE),]
        if(nrow(allele_count)==0){
            pre_phy[paste0(curr_sp, "_0"),curr_loci] <- pre_phy[paste0(curr_sp, "_1"),curr_loci] <- "?" 
        }else {
            if(nrow(allele_count)==1){
            pre_phy[paste0(curr_sp, "_0"),curr_loci] <- pre_phy[paste0(curr_sp, "_1"),curr_loci] <- allele_count$A
            }else{
                pre_phy[paste0(curr_sp, "_0"),curr_loci] <- allele_count$A[1]
                pre_phy[paste0(curr_sp, "_1"),curr_loci] <- allele_count$A[2]
            }
            }
        }
    }


#remove loci that ended up missing in all populations (because we removed some specimens from original VCF)

pre_phy <-pre_phy[, !colSums(pre_phy=="?") == length(species)]



Nloci <- ncol(pre_phy)
hist(colSums(pre_phy=="?")/11)

phy_header=paste0(nrow(pre_phy)," ",Nloci)
pre_phy<-apply(pre_phy, 1, paste0, collapse = "")
pre_phy<-cbind(names(pre_phy),pre_phy)
dim(pre_phy)
#


sink(paste0(fpath, "vcf2phy.phy"))
write.table(phy_header,col.names = F, row.names = F, quote = F)
write.table(pre_phy, row.names = F, col.names = F,quote = F, sep = "     ")
sink()

write.table(
  cbind(alleles=paste0(rep(species, each=2), c("_0","_1")),
        species=rep(species, each=2)),
  file = paste0(fpath, "imap_species.txt"), row.names = F, col.names = T, quote=F, sep="\t")



output <- SNPs2CF(seqMatrix=paste0(fpath, "vcf2phy.phy"),
                  ImapName=paste0(fpath, "imap_species.txt"),
                  between.sp.only = T,n.quartets="all",
                  max.SNPs = Nloci , bootstrap=TRUE,
                  outputName=paste0(fpath, "SNPs2CF_2alleles_allQ_bootstrap.csv"),
                  save.progress=FALSE);

sink(paste0(fpath, "RAxML_bestTree_pruned.nw"))
write.table("(crassifolia,((((subsessiliflora,lechleriana),ovata),(reticulata,yungasensis)),(((trichosperma),sorbifolia),(fagaroides,hirtella))),bangii);", col.names = F, row.names = F, quote = F)
sink()
CF<-read.csv(paste0(fpath, "SNPs2CF_2alleles_allQ_bootstrap.csv"))
dim(CF)
names(CF)
summary(CF$genes)
boxplot(CF$genes)
##
length(unique(paste(CF$t1,CF$t2, CF$t3, CF$t4))) == 330


#docker run -it -p 80:80 -v ${PWD}:/mnt/ --rm eduar2/phylonetworks:0




