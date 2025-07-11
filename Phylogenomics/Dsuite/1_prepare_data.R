rm(list = ls())
library(SNPfiltR)
library(vcfR)
library(ape)
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"Dsuite/")
#dir.create(fpath, recursive=TRUE)
#vcfR<-read.vcfR("2_hybridization/central_andes/v5/raw_vcf/min40_vcf/populations.snps.vcf")
vcfR<-read.vcfR("2_hybridization/central_andes/v6/phylogenomics/indiv_ALL/populations.snps.vcf")
#Keep ingroup + 1 outgroup (trichosperma)
#first keep only individuals to use
popmap<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", sep = "\t", header = T)
popmap<-popmap[!popmap$species %in% c("boliviensis", "tinctoria", "mauritiana"),]
vcfR@gt <- vcfR@gt[,colnames(vcfR@gt) %in% c("FORMAT", popmap$Sequence_ID)]

#FILTER DATASET A BIT
vcfR<-hard_filter(vcfR=vcfR, depth = 3) #gq = 10)
vcfR<-filter_allele_balance(vcfR,min.ratio = 0.1 ,max.ratio = 0.9 )
#vcfR<-max_depth(vcfR, maxdepth = 100) #18.5 instead?
vcfR <- missing_by_sample(vcfR=vcfR, cutoff = 0.6)
vcfR <- missing_by_snp(vcfR = vcfR, cutoff = 1/3)
vcfR<-min_mac(vcfR, min.mac = 1)
#write.vcf(vcfR, paste0(wd,"Dsuite/phyALL_SNPfiltr.allsnps.vcf.gz"))
vcfR.thin<-distance_thin(vcfR, min.distance = 36)
write.vcf(vcfR.thin,paste0(wd,"Dsuite/ALL248_7919_SNPfiltr.usnps.vcf.gz"))

popmap<-popmap[popmap$Sequence_ID %in% colnames(vcfR.thin@gt)[-1],]

aggregate(popmap$Sequence_ID, list(popmap$species), FUN=length)

#Prepare phylogenies for Dsuite
path_to_topologies<- c(
  raxml = "2_hybridization/central_andes/v6/phylogenomics/RAxML/filt_10X/species_tree/RAxML_bestTree.species_tree_booster_rooted.nw",
  svdq = "2_hybridization/central_andes/v6/phylogenomics/SVDQ/filt_10X/RAxML_result.svd_boot_ML_BL_booster",
  snaqma = "2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/net1_majtree_rooted.nw",
  snaqmi ="2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/net1_mintree_rooted.nw"
)
#Check if they have BS ans BL
trees<-lapply(path_to_topologies, FUN=read.tree)
lapply(trees,function(x){x$node.label})
lapply(trees,function(x){x$edge.length })
#to better compare topologies drop outgroups except one
trees<-drop.tip.multiPhylo(trees, c("tinctoria", "mauritiana"))
#rroot raxml and svdq tree
#trees$raxml$tip.label <- group_species$species[match(trees$raxml$tip.label,group_species$abbreviation)]
trees<-root.multiPhylo(trees, c( "trichosperma"), resolve.root=TRUE)
is.rooted(trees)
trees<-lapply(trees, function(x){ladderize(x, right = FALSE)})

#Export these topologies
for(i in seq_along(trees)){
    trees[[i]]$tip.label[trees[[i]]$tip.label=="trichosperma"]<- "Outgroup"
    trees[[i]]$node.label<- NULL
    trees[[i]]$edge.length<- NULL
    dir.create(paste0(fpath, names(trees)[i]), recursive = TRUE)
    write.tree(trees[[i]], file =paste0(fpath, names(trees)[i],"/tree.nwk"))
    write.table(trees[[i]]$tip.label, row.names = F, col.names = F, quote = F,file=paste0(fpath, names(trees)[i],"/tree_order.txt"))
}
#open these tres in figtree and root them there, otherwise R creates downstream problems

SETS<- cbind.data.frame(
    Sequence_ID=popmap$Sequence_ID,
    species= gsub("trichosperma","Outgroup",popmap$species)
    )
sink(paste0(fpath, "SETS.txt"))
write.table(SETS,
    row.names = F, col.names = F, quote = F, sep = "\t")
sink()

list.files(fpath)
