library(igraph)
library(dplyr)

# Function to detect if a network is level-1
is_level1_network <- function(g) {
  # Find reticulation nodes (nodes with in-degree > 1)
  in_degrees <- igraph::degree(g, mode = "in")
  reticulation_nodes <- V(g)[in_degrees > 1]
  if (length(reticulation_nodes) <= 1) {
    print(paste0("Detected ",length(reticulation_nodes)," reticulation = always level-1"))
    return(TRUE)
  }
  # For each reticulation node, find all nodes in its cycle
  reticulation_cycles <- list()
 

  for (i in seq_along(reticulation_nodes)) {
    retic_node <- reticulation_nodes[i]
      # Find the cycle containing this reticulation
    cycle_nodes <- find_reticulation_cycle(g, retic_node)
    reticulation_cycles[[i]] <- cycle_nodes
  }
  # Check if any two cycles share nodes (overlap)
  for (i in 1:(length(reticulation_cycles) - 1)) {
    for (j in (i + 1):length(reticulation_cycles)) {
      cycle1 <- reticulation_cycles[[i]]
      cycle2 <- reticulation_cycles[[j]]
      
      if (length(intersect(cycle1, cycle2)) > 0) {
        # Cycles overlap - not level-1
        return(FALSE)
      }
    }
  }
  return(TRUE)
}

# Helper function to find nodes in a reticulation cycle
find_reticulation_cycle <- function(g, retic_node) {
  # Get the two parent nodes of the reticulation
  parents <- neighbors(g, retic_node, mode = "in")
  
  if (length(parents) != 2) {
    warning("Reticulation node doesn't have exactly 2 parents")
    return(c(retic_node))
  }
  
  # Find paths from each parent back to their common ancestor
  # This is a simplified approach - more sophisticated cycle detection may be needed
  
  # Get all ancestors of the reticulation node
  ancestors_retic <- subcomponent(g, retic_node, mode = "in")
  
  # Find ancestors of each parent
  ancestors_p1 <- subcomponent(g, parents[1], mode = "in")
  ancestors_p2 <- subcomponent(g, parents[2], mode = "in")
  
  # Common ancestors (potential cycle root)
  common_ancestors <- intersect(ancestors_p1, ancestors_p2)
  
  # The cycle includes: reticulation node, its parents, and nodes on paths
  # to the most recent common ancestor
  if (length(common_ancestors) > 0) {
    # Find the most recent common ancestor (closest to reticulation)
    mrca <- find_mrca(g, parents[1], parents[2], common_ancestors)
    
    # Get all nodes on paths from MRCA to reticulation through both parents
    path1 <- get_path_nodes(g, mrca, retic_node, through = parents[1])
    path2 <- get_path_nodes(g, mrca, retic_node, through = parents[2])
    
    cycle_nodes <- unique(c(path1, path2))
  } else {
    # Fallback: just include reticulation and its parents
    cycle_nodes <- c(retic_node, parents)
  }
  
  return(cycle_nodes)
}

# Helper function to find most recent common ancestor
find_mrca <- function(g, node1, node2, candidates) {
  # Simple heuristic: find candidate with maximum distance to both nodes
  # In a phylogenetic context, this should be the most recent
  
  if (length(candidates) == 1) {
    return(candidates[1])
  }
  
  distances <- sapply(candidates, function(anc) {
    d1 <- distances(g, anc, node1, mode = "out")
    d2 <- distances(g, anc, node2, mode = "out")
    min(d1, d2, na.rm = TRUE) # Most recent = minimum distance
  })
  
  return(candidates[which.min(distances)])
}

# Helper function to get nodes on a path
get_path_nodes <- function(g, from, to, through = NULL) {
  # Get shortest path
  if (is.null(through)) {
    path <- shortest_paths(g, from, to, mode = "out")$vpath[[1]]
  } else {
    # Path that goes through specific node
    path1 <- shortest_paths(g, from, through, mode = "out")$vpath[[1]]
    path2 <- shortest_paths(g, through, to, mode = "out")$vpath[[1]]
    path <- unique(c(path1, path2))
  }
  
  return(as.numeric(path))
}



# keep only level-one networks that have the maximum numadmix for this max_admix value
keep_level1 <- function(graph_tbl_df){
  level1_logical <- unlist(lapply(graph_tbl_df$graph, is_level1_network))
  return(graph_tbl_df[which(level1_logical),])
}

keep_maxadmix<- function(graph_tbl_df,max_admix){
    num_admix <- unlist(lapply(graph_tbl_df$graph, numadmix))
  return(graph_tbl_df[which(num_admix == max_admix),])
}


library(ape)
library(admixtools)


get_major_tree <- function(edges_df,graph){
# edges_df <- best_inferred_networks$edges[[2]]
# graph <- best_inferred_networks$graph[[2]]

tip_names <- get_leafnames(graph)
outgroup <- get_outpop(graph)
rootname <- get_rootname(graph)
descendants <- data.frame(summarize_descendants(graph))

#get hybridization node edges (major and minor) and its gamma (inheritance proportion)
admix_edges<-edges_df[edges_df$type == "admix",]
major_hnodes<-list()
minor_hnodes<-list()
connecting_hnodes<-list()
backbone_graph<-graph

for(admix_node in unique(admix_edges$to)){
  tmp<-admix_edges[admix_edges$to %in% admix_node,]
  major_hnodes[[admix_node]]<- tmp[which.max(tmp$weight),]
  minor_hnodes[[admix_node]]<- tmp[which.min(tmp$weight),]
  connecting_hnodes[[admix_node]] <- edges_df[edges_df$from %in% admix_node,]
  #remove minor nodes and simplyfy intermediate nodes
  backbone_graph<-simplify_graph(
    delete.edges(backbone_graph,edges = paste0(minor_hnodes[[admix_node]][c("from","to")], collapse = "|"))
    )
}




#get internal nodes of the major tree or backbone topology
plot_graph(backbone_graph)
backbone_edges <- igraph::as_data_frame(backbone_graph)
node_numbers<-rbind.data.frame(
  cbind.data.frame(node=tip_names, number=seq_along(tip_names)),
  cbind.data.frame(node=rootname, number=length(tip_names)+1),
  cbind.data.frame(node=unique(backbone_edges[,1])[!unique(backbone_edges[,1]) %in% rootname], number=seq_along(unique(backbone_edges[,1])[!unique(backbone_edges[,1]) %in% rootname])+length(tip_names)+1)
)

  branch_lengths0 <- merge(backbone_edges, edges_df[,c("from","to", "weight")])
  missing_bl <-backbone_edges[!is.element(paste(backbone_edges$from, backbone_edges$to),paste(branch_lengths0$from, branch_lengths0$to)),]
  missing_bl$weight <- edges_df$weight[match(missing_bl$to,edges_df$to)]
  branch_lengths <- rbind.data.frame(branch_lengths0,missing_bl)
  branch_lengths$from_number <- node_numbers$number[match(branch_lengths$from,node_numbers$node)]
  branch_lengths$to_number <- node_numbers$number[match(branch_lengths$to,node_numbers$node)]
#create a template tree and modify with backbone tree info
template_tree<- ape::rtree(n=length(tip_names),br = NULL)
template_tree$tip.label<- tip_names
template_tree$edge[,1]<- branch_lengths$from_number
template_tree$edge[,2]<- branch_lengths$to_number
template_tree$edge.length <- branch_lengths$weight
template_tree <- ladderize(template_tree)
plot(template_tree)

backbone_nwk <- write.tree(template_tree)
result<- list()
result$newick_string<- backbone_nwk
result$node_numbers <- node_numbers
result$phylo <- template_tree
result$major_hnodes <- major_hnodes
result$minor_hnodes <- minor_hnodes
result$connecting_hnodes <- connecting_hnodes
return(result)
}



##attempt to extract the full net in newick but not there yet::

# library(dplyr)
# library(igraph)

# convert_admixtools_to_newick <- function(edges_df, root_name, tips, outgroup = NULL) {
  
#   # Clean the data
#   edges_clean <- edges_df %>%
#     select(from, to, weight) %>%
#     filter(!is.na(from), !is.na(to))
  
#   # Identify admixture nodes (nodes with multiple parents)
#   parent_counts <- edges_clean %>%
#     count(to, name = "n_parents")
  
#   admixture_nodes <- parent_counts %>%
#     filter(n_parents > 1) %>%
#     pull(to)
  
#   cat("Root:", root_name, "\n")
#   cat("Tips:", paste(tips, collapse = ", "), "\n")
#   cat("Admixture nodes:", paste(admixture_nodes, collapse = ", "), "\n\n")
  
#   # Create hybrid node labels
#   if (length(admixture_nodes) > 0) {
#     hybrid_map <- setNames(paste0("#H", seq_along(admixture_nodes)), admixture_nodes)
#   } else {
#     hybrid_map <- character()
#   }
  
#   # Function to recursively build newick string
#   build_newick_recursive <- function(node, visited_hybrids = character()) {
    
#     # If this is a tip, return the tip name
#     if (node %in% tips) {
#       return(node)
#     }
    
#     # Get children of current node
#     children_edges <- edges_clean %>% filter(from == node)
    
#     if (nrow(children_edges) == 0) {
#       # Shouldn't happen if tips are correctly specified
#       warning(paste("Node", node, "has no children but is not in tips"))
#       return(node)
#     }
    
#     child_strings <- character()
    
#     for (i in 1:nrow(children_edges)) {
#       child <- children_edges$to[i]
#       weight <- children_edges$weight[i]
      
#       # Check if this child is an admixture node
#       if (child %in% admixture_nodes) {
#         hybrid_label <- hybrid_map[child]
        
#         if (child %in% visited_hybrids) {
#           # This is a reticulation reference - use gamma (admixture proportion)
#           child_str <- paste0(hybrid_label, ":::", format(weight, digits = 4))
#         } else {
#           # First time seeing this hybrid - define it
#           visited_hybrids <- c(visited_hybrids, child)
#           child_content <- build_newick_recursive(child, visited_hybrids)
          
#           # For the defining occurrence, we need the complement of gamma
#           # The weight here should be 1-gamma for the major parent
#           child_str <- paste0("(", child_content, ")", hybrid_label, 
#                              ":::", format(1 - weight, digits = 4))
#         }
#       } else {
#         # Regular node - weight is branch length
#         child_content <- build_newick_recursive(child, visited_hybrids)
#         child_str <- paste0(child_content, ":", format(weight, digits = 4))
#       }
      
#       child_strings <- c(child_strings, child_str)
#     }
    
#     # Combine children
#     if (length(child_strings) > 1) {
#       return(paste0("(", paste(child_strings, collapse = ","), ")"))
#     } else {
#       return(child_strings[1])
#     }
#   }
  
#   # Build the newick string starting from root
#   newick_string <- build_newick_recursive(root_name)
  
#   # Add final semicolon
#   extended_newick <- paste0("(", newick_string, ");")
  
#   return(extended_newick)
# }

# # Helper function to validate the conversion
# validate_newick <- function(newick_string, tips, admixture_nodes) {
#   cat("Generated Extended Newick:\n")
#   cat(newick_string, "\n\n")
  
#   cat("Validation:\n")
#   # Check if all tips are present
#   missing_tips <- tips[!sapply(tips, function(tip) grepl(tip, newick_string, fixed = TRUE))]
#   if (length(missing_tips) > 0) {
#     cat("WARNING: Missing tips:", paste(missing_tips, collapse = ", "), "\n")
#   } else {
#     cat("✓ All tips present\n")
#   }
  
#   # Check hybrid nodes
#   if (length(admixture_nodes) > 0) {
#     hybrid_count <- length(gregexpr("#H\\d+", newick_string)[[1]])
#     if (hybrid_count > 0) {
#       cat("✓ Found", hybrid_count, "hybrid node references\n")
#     }
#   }
  
#   # Basic syntax check
#   open_parens <- length(gregexpr("\\(", newick_string)[[1]])
#   close_parens <- length(gregexpr("\\)", newick_string)[[1]])
  
#   if (open_parens == close_parens) {
#     cat("✓ Balanced parentheses\n")
#   } else {
#     cat("WARNING: Unbalanced parentheses\n")
#   }
# }

# # Example usage:
# # Assuming your edges_df is called 'edges' and you know your populations
# # root_name <- "R"  # or whatever your root node is called
# # tips <- c("pop1", "pop2", "pop3", "outgroup_pop")
# # 
# # extended_newick <- convert_admixtools_to_newick(edges, root_name, tips)
# # validate_newick(extended_newick, tips, admixture_nodes_found)