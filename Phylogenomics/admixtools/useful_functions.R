#Simple function to read graphs from table
read.graph<- function(x){read.table(x, header = T) %>% admixtools::edges_to_igraph()}

#function to convert phylo object to graph using edges
phylo2graph <- function(file=phylo){
    if(is.rooted(phylo)){
        if(class(phylo) == "phylo"){
            edges <-data.frame(phylo$edge)
        }else if(sum(class(phylo) == c("evonet", "phylo")) == 2){
            edges <-data.frame(rbind(phylo$edge, phylo$reticulation))
        } else {
            print("Failed: Input has to be class phylo and/or evonet")
        }
        edges<-edges[order(edges$X2),]
        edges$X2[1:Ntip(phylo)]<- phylo$tip.label
        edges <- as.matrix(edges)
    }else{
        print("Network has to be rooted")
    }
    graph <- igraph::graph_from_edgelist(edges)
    return(graph)
}


library(igraph)
library(igraph)

is_level1 <- function(edge_df) {
  # Ensure columns are named correctly
  if (!all(c("from", "to") %in% names(edge_df))) {
    stop("edge_df must have columns named 'from' and 'to'")
  }
  
  g <- graph_from_data_frame(edge_df, directed = TRUE)

  # Identify reticulations (indegree > 1)
  indeg <- degree(g, mode = "in")
  retics <- names(indeg[indeg > 1])

  # Helper: get edges in all cycles containing a node
  edges_in_cycles_for_node <- function(node) {
    cycles <- all_simple_cycles(as.undirected(g, mode = "collapse"))
    cycle_edges <- list()
    for (cyc in cycles) {
      if (node %in% cyc) {
        cyc_edges <- as_ids(E(g, path = cyc))
        cycle_edges <- c(cycle_edges, list(cyc_edges))
      }
    }
    unique(unlist(cycle_edges))
  }

  # Step 1: collect edges per reticulation cycle
  retic_cycles <- lapply(retics, edges_in_cycles_for_node)

  # Step 2: check overlap in edge sets (level-1 violation)
  violates_level1 <- FALSE
  overlapping_pairs <- list()
  if (length(retic_cycles) > 1) {
    for (i in seq_along(retic_cycles)) {
      for (j in seq_along(retic_cycles)) {
        if (i < j) {
          if (length(intersect(retic_cycles[[i]], retic_cycles[[j]])) > 0) {
            violates_level1 <- TRUE
            overlapping_pairs <- c(overlapping_pairs,
                                   list(c(retics[i], retics[j])))
          }
        }
      }
    }
  }

  # Step 3: detect branches with multiple admixture edges attached
  # Admixture edges = edges whose head is a reticulation node
  admix_edges <- E(g)[.to(V(g)[name %in% retics])]
  branch_tails <- ends(g, admix_edges)[, 1] # source nodes
  branch_counts <- table(branch_tails)
  multi_admix_branches <- names(branch_counts[branch_counts > 1])

  # Step 4: return results
  list(
    is_level1 = !violates_level1,
    overlapping_retics = overlapping_pairs,
    multi_admix_branches = multi_admix_branches
  )
}
