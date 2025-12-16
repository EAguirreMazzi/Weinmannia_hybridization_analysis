rm(list = ls())
library(tanggle)
library(phangorn)
library(ape)
library(igraph)
library(admixtools)
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
source("2_hybridization/central_andes/scripts/Phylogenomics/admixtools/useful_functions.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")

outpath <- paste0(fpath, "automated_level1/")
#LOAD GENOTYPE DATA

genotype_data <- paste0(fpath, "All_and_trich")
#
f2_blocks <- f2_from_geno(pref=genotype_data, format = "plink",
  maxmiss = 1, minmaf = 0, maxmaf = 1, blgsize = 100)
pops <- dimnames(f2_blocks)[[1]]
#Find other graphs letting admixtools find the graphs
outpath <- paste0(fpath, "automated_level1/")

source("2_hybridization/central_andes/scripts/Phylogenomics/admixtools/find_level1_networks.R")
# Replace your original search with:

# In-search constraints (steering toward level-1)
# We use admix_constraints so that each population can be in at most one admixture event.
# This is not identical to the formal “level-1” definition, but it’s a strong proxy — 
# because overlapping cycles almost always come from nodes with multiple reticulations affecting 
# them or their ancestors.

# Each pop can only be in at most one admixture event
# admix_constraints <- do.call(rbind, lapply(pops, function(pop) {
#   data.frame(pop = pop, min=0, max=ifelse(pop=="trichosperma",0,1))}))

load(file = paste0(outpath, "all_graphs.RData"))

# for(h in 1:5){
#    # Search for level-1 graphs sequentially
#     if(h==0){
#     all_graphs <- find_graphs(
#       data = f2_blocks,
#       outpop = "trichosperma",
#       numadmix = h,
#       initgraph =NULL,
#       numgraphs = 200,
#       reject_f4z = 4)  
#     all_graphs$maxadmix <- h
#     all_graphs$numadmix <- unlist(lapply(all_graphs$graph, numadmix))
#     all_graphs$is_level1_network <- unlist(lapply(all_graphs$graph, is_level1_network))
#    }
#   if(h > 0){
#     initgraph <- all_graphs %>% filter(numadmix >= h - 1) %>% filter(is_level1_network) %>% filter(row_number() ==  which.min(score))
#     if(nrow(initgraph) == 0){
#       initgraph <- all_graphs %>% filter(numadmix >= h - 2) %>% filter(is_level1_network) %>% filter(row_number() ==  which.min(score))
#       if(nrow(initgraph) == 0){
#         initgraph <- all_graphs %>% filter(numadmix >= h - 3) %>% filter(is_level1_network) %>% filter(row_number() ==  which.min(score))
#       }
#     }
#     tmp <- find_graphs(
#       data = f2_blocks,
#       outpop = "trichosperma",
#       admix_constraints = admix_constraints,
#       max_admix = h,
#       initgraph = initgraph$graph[[1]],
#       numgraphs = 200,
#       reject_f4z = 4)  
#     tmp$maxadmix <- h
#     tmp$numadmix <- unlist(lapply(tmp$graph, numadmix))
#     tmp$is_level1_network <- unlist(lapply(tmp$graph, is_level1_network))
#     all_graphs <- rbind(all_graphs, tmp)
#    }
# }



#extract best inferred networks for each max_admix
best_inferred_networks <- all_graphs %>% filter(maxadmix == 0) %>% filter(is_level1_network) %>% filter(row_number() == which.min(score))
for(h in 1:5){
  best_inferred_networks <- rbind(best_inferred_networks,
  all_graphs %>% filter(maxadmix == h) %>% filter(is_level1_network) %>% filter(row_number() == which.min(score)))
}
#optimize branch lengths of best networks and bootstrap scores
fits <- lapply(best_inferred_networks$graph, function(x){qpgraph(f2_blocks, x)})
fits_bs <- qpgraph_resample_multi(f2_blocks, best_inferred_networks$graph, nboot = 100)
#save this info in the working tibble
best_inferred_networks$edges_qpgraph <- lapply(fits, function(x){x$edges})
best_inferred_networks$score_qpgraph <- unlist(lapply(fits, function(x){x$score}))
best_inferred_networks$score_qpgraph_bs <- lapply(fits_bs, function(x){x$score})
best_inferred_networks$score_test_qpgraph_bs <- lapply(fits_bs, function(x){x$score_test})


#Now lets get the level K graphs using the same approach
best_levelk_inferred_networks <- all_graphs %>% filter(maxadmix == 2) %>% filter(row_number() == which.min(score))
for(h in 3:5){
  best_levelk_inferred_networks <- rbind(best_levelk_inferred_networks,
  all_graphs %>% filter(maxadmix == h) %>% filter(row_number() == which.min(score)))
}
#optimize branch lengths of best networks and bootstrap scores
fits_lk <- lapply(best_levelk_inferred_networks$graph, function(x){qpgraph(f2_blocks, x)})
fits_bs_lk <- qpgraph_resample_multi(f2_blocks, best_levelk_inferred_networks$graph, nboot = 100)
#save this info in the working tibble
best_levelk_inferred_networks$edges_qpgraph <- lapply(fits_lk, function(x){x$edges})
best_levelk_inferred_networks$score_qpgraph <- unlist(lapply(fits_lk, function(x){x$score}))
best_levelk_inferred_networks$score_qpgraph_bs <- lapply(fits_bs_lk, function(x){x$score})
best_levelk_inferred_networks$score_test_qpgraph_bs <- lapply(fits_bs_lk, function(x){x$score_test})



#convert graph to extended newick using optimized weights (bls) only for level <2 because those are the ones we can fit in SNaQ
source("2_hybridization/central_andes/scripts/Phylogenomics/admixtools/find_level1_networks.R")
best_inferred_networks$major_tree_topology <- apply(best_inferred_networks, MARGIN=1, function(x){get_major_tree(x$edges_qpgraph,x$graph)$newick_string})

for(i in 1:nrow(best_inferred_networks)){
  write.table(best_inferred_networks$major_tree_topology[i],
    file = paste0(outpath,"admixtools_max",best_inferred_networks$maxadmix[i],"_h",best_inferred_networks$numadmix[i],"_majtree.nwk"),
    quote = F, row.names = F, col.names = F)
}

best_inferred_networks <- rbind(best_inferred_networks[names(best_levelk_inferred_networks)],best_levelk_inferred_networks)

save(best_inferred_networks,file = paste0(outpath, "best_admixtools_nets_BSfit.RData"))




pdf(paste0(outpath,"best_level1.pdf"))
apply(best_inferred_networks,MARGIN=1, function(x){
  plot_graph(x$edges,
  title = paste0("max",x$maxadmix,"_h",x$numadmix))
})
dev.off()




