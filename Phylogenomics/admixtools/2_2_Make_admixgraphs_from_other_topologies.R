rm(list = ls())
library(tanggle)
library(phangorn)
library(ape)
library(igraph)
library(admixtools)
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")
topologies<- c("raxml", "svdq", "snaqma")#, "snaqmi"
outpath<-paste0(fpath, "topologies_graphs")


read.graph<- function(x){read.table(x, header = T) %>% edges_to_igraph()}

#LOAD GENOTYPE DATA
genotype_data <- paste0(fpath, "All_and_trich")
#
f2_blocks <- f2_from_geno(pref=genotype_data, format = "plink",
  maxmiss = 1, minmaf = 0, maxmaf = 1, blgsize = 100)
pops <- dimnames(f2_blocks)[[1]]

#Read networks from phylonetworks and convert to igraph (make sure tip labels match!!!)
n<-read.evonet("2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/net1_rooted.nw")
ggevonet(n, layout = "rectangular") + geom_tiplab() + geom_nodelab()
#
edges <-data.frame(rbind(n$edge, n$reticulation))
edges <-merge(edges, cbind.data.frame( taxa=c(n$tip.label, 12:(14+n$Nnode-1)),X2=c(1:11,12:(14+n$Nnode-1))))
edges <- as.matrix(edges[,2:3])
phylonetworks<-qpgraph(f2_blocks,graph_from_edgelist(edges))


#Load assumed topologies make them admixture graphs with nadmix=0 with different hypothesis
trees<-lapply(paste0("2_hybridization/central_andes/v6/Dsuite/", topologies, "/tree_figtree.nwk"),read.tree);names(trees)<- topologies
is.rooted.multiPhylo(trees)

topologies_graphs <- list()
for(tree in names(trees)){
    tmp<-trees[[tree]]
    #tmp$tip.label <- substr(tmp$tip.label,1,4)
    tmp$tip.label[tmp$tip.label=="Outgroup"] <- "trichosperma"
    edges <-data.frame(tmp$edge)
    edges <-merge(edges, cbind.data.frame( taxa=c(tmp$tip.label, 12:(12+tmp$Nnode-1)),X2=c(1:11,12:(12+tmp$Nnode-1))))
    edges <- as.matrix(edges[,2:3])
    topologies_graphs[[tree]] <-qpgraph(f2_blocks,graph_from_edgelist(edges))
}
topologies_graphs[["phylonetworks"]] <- phylonetworks
save(topologies_graphs, file = paste0(fpath, "Phylogenies_as_graph.RData"))

