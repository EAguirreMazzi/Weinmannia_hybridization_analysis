rm(list = ls())
library(ape)
library(igraph)
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")
outpath<- paste0(fpath,"automated_graph_as_newick/")


source("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/scripts/Phylogenomics/admixtools/find_level1_networks.R")
#make a table wiith graph info
automated_graph_info<- load("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/admixtools/automated_level1/best_admixtools_nets_BSfit.RData")
#Plot best graphs
for(i in 1:nrow(best_inferred_networks)) {
   graph <- best_inferred_networks$graph[[i]]
   edges_df<- best_inferred_networks$edges_qpgraph[[i]]
   backbone <- get_major_tree(edges_df = edges_df, graph= graph)
   write.table(backbone$newick_string, col.names = F, row.names = F, quote = F,
   file= paste0(outpath,"admixtools_",ifelse(best_inferred_networks$is_level1_network[i], "level1_", "levelk_"), best_inferred_networks$maxadmix[i],".majortree"))
}


#The approach above works well to a certain point, but in the last 3 levelk networks (index 8:9) there is a error: invalid vertex names
#need more time to figure this out.

#for now will just visually extract the backbone tree of the best network from the figure and manually create the newick string 


#Find other graphs letting admixtools find the graphs
best_index<-which.min(best_inferred_networks$score_qpgraph)
svg(paste0(outpath,"best_admixtools_full.svg"))
plot_graph(best_inferred_networks$edges_qpgraph[[best_index]], hide_weights = TRUE)
dev.off()
# use this plot to carefully extract the major tree

CLADE1A <- "(((crassifolia,yungasensis),bangii),reticulata)"
CLADE1B <- "((lecheriana,ovata),subsessiliflora)"
CLADE2 <- "((sorbifolia,fagaroides),hirtella)"

backbone_nwk <- paste0("(((", CLADE1A, ",", CLADE1B, "),", CLADE2, "),trichosperma);")



plot.phylo(read.tree(text = backbone_nwk))

 write.table(backbone_nwk, col.names = F, row.names = F, quote = F,
   file= paste0(outpath,"admixtools_",ifelse(best_inferred_networks$is_level1_network[best_index], "level1_", "levelk_"), best_inferred_networks$maxadmix[best_index],".majortree"))


