rm(list = ls())
library(tanggle)
library(phangorn)
library(ape)
library(igraph)
library(admixtools)



NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
source("2_hybridization/central_andes/scripts/Phylogenomics/admixtools/useful_functions.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")
outpath<-paste0(fpath, "topologies_graphs")

#LOAD GENOTYPE DATA
genotype_data <- paste0(fpath, "All_and_trich")
#
f2_blocks <- f2_from_geno(pref=genotype_data, format = "plink",
  maxmiss = 1, minmaf = 0, maxmaf = 1, blgsize = 100)
pops <- dimnames(f2_blocks)[[1]]




#define paths to PhyloNet, Phylonetworks and RAxML and SVDQuartets
path2_edges<-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/admixtools/phylo2edges/"
path2_edges_f<- paste0(path2_edges, list.files(path2_edges))
topologies_graphs <- vector(mode = "list", length = length(path2_edges_f))
names(topologies_graphs) <- gsub("_edges.txt","",list.files(path2_edges))



for(i in seq_along(topologies_graphs)){
  curr_topology <- names(topologies_graphs)[i]
  edge_df<-read.csv(path2_edges_f[i], header = T)
  #rename internal node or tips
  edge_df$parent<-gsub(" ","",edge_df$parent)
  edge_df$child[edge_df$node_labels %in% pops] <- edge_df$node_labels[edge_df$node_labels %in% pops]
  edge_m<- as.matrix(edge_df[,c("parent","child")])
  topologies_graphs[[curr_topology]] <- qpgraph(f2_blocks,graph_from_edgelist(edge_m))
}

#remove SNAQ h3 and h4 that have the exact same topology as h2 (admixtools will estimate new edges and hybrid proportions)
topologies_graphs[["snaq_h3"]] <- NULL
topologies_graphs[["snaq_h4"]] <- NULL
topologies_graphs[["phylonet_levelk_h0"]] <- NULL
topologies_graphs[["phylonet_levelk_h1"]] <- NULL

#fit these graphs all at once
edges_to_igraph(topologies_graphs$phylonet_level1_h0$edges)


#optimize branch lengths of best networks and bootstrap scores
graphs <- lapply(topologies_graphs, function(x) edges_to_igraph(x$edges))
fits <- lapply(graphs, function(x) qpgraph(f2_blocks, x))
fits_bs <- qpgraph_resample_multi(f2_blocks, graphs, nboot = 100)


#save this info into a working tibble
library(tidyr)
source("2_hybridization/central_andes/scripts/Phylogenomics/admixtools/find_level1_networks.R")

phylo_as_AG <-tibble(
  graph=graphs,
  edges_qpgraph = lapply(fits, function(x) x$edges ),
  score_qpgraph = unlist(lapply(fits, function(x) x$score)),
  score_qpgraph_bs = lapply(fits_bs, function(x) x$score ),
  score_test_qpgraph_bs = lapply(fits_bs, function(x) x$score_test),
  is_level1_network = sapply(graphs, is_level1_network),
  method = names(topologies_graphs)
)

save(phylo_as_AG, file = paste0(fpath, "Phylogenies_as_graph.RData"))


