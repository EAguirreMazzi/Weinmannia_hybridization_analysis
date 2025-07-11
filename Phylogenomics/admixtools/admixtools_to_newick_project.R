library(dplyr)
library(tidyr)

convert_admixtools_to_newick <- function(graph) {
  edges <- graph$edges
  
  # Identify nodes with multiple parents (admixture nodes)
  parent_counts <- edges %>%
    group_by(to) %>%
    summarise(n_parents = n(), .groups = 'drop')
  
  admix_nodes <- parent_counts %>% 
    filter(n_parents > 1) %>% 
    pull(to)
  
  cat("Admixture nodes found:", paste(admix_nodes, collapse = ", "), "\n")
  
  # Get all leaf nodes (nodes that are not parents of any other node)
  leaf_nodes <- setdiff(edges$to, edges$from)
  cat("Leaf nodes:", paste(leaf_nodes, collapse = ", "), "\n")
  
  # Get root node (node that is not a child of any other node)
  root_nodes <- setdiff(edges$from, edges$to)
  cat("Root nodes:", paste(root_nodes, collapse = ", "), "\n")
  
  # For complex admixture graphs, we need a different approach
  # Let's create a simplified representation first
  
  # Calculate inheritance probabilities for admixture nodes
  admix_probs <- edges %>%
    filter(to %in% admix_nodes) %>%
    group_by(to) %>%
    mutate(
      total_weight = sum(weight),
      inheritance_prob = weight / total_weight
    ) %>%
    select(from, to, inheritance_prob) %>%
    ungroup()
  
  cat("\nAdmixture probabilities:\n")
  print(admix_probs)
  
  # Build a simplified tree by treating admixture nodes as regular nodes first
  # Then add reticulation information
  
  # Create a mapping of hybrid nodes
  hybrid_counter <- 1
  hybrid_map <- setNames(paste0("H", seq_along(admix_nodes)), admix_nodes)
  
  cat("\nHybrid node mapping:\n")
  print(hybrid_map)
  
  # Simple tree building approach
  build_simple_tree <- function(node, visited = character()) {
    if (node %in% visited) {
      return(paste0("#", hybrid_map[node]))
    }
    
    if (node %in% leaf_nodes) {
      return(node)
    }
    
    # Get children
    children <- edges %>% filter(from == node) %>% pull(to)
    
    if (length(children) == 0) {
      return(node)
    }
    
    if (node %in% admix_nodes) {
      visited <- c(visited, node)
    }
    
    if (length(children) == 1) {
      child_str <- build_simple_tree(children[1], visited)
      if (node %in% admix_nodes) {
        return(paste0(child_str, "#", hybrid_map[node]))
      } else {
        return(child_str)
      }
    } else {
      child_strs <- sapply(children, function(x) build_simple_tree(x, visited))
      result <- paste0("(", paste(child_strs, collapse = ","), ")")
      if (node %in% admix_nodes) {
        return(paste0(result, "#", hybrid_map[node]))
      } else {
        return(result)
      }
    }
  }
  
  # Alternative approach: Create a simplified network representation
  # Focus on the basic tree structure first
  
  cat("\n=== Attempting simplified conversion ===\n")
  
  # Let's try a different strategy: create a basic tree by ignoring some admixture
  # and then document the admixture events separately
  
  # Find the primary tree structure (one parent per node)
  primary_edges <- edges %>%
    group_by(to) %>%
    arrange(desc(weight)) %>%  # Take the strongest connection as primary
    slice(1) %>%
    ungroup()
  
  cat("Primary tree edges (strongest connections):\n")
  print(primary_edges %>% select(from, to, weight))
  
  # Build adjacency list for primary tree
  adj_df <- primary_edges %>%
    group_by(from) %>%
    summarise(children = list(to), .groups = 'drop')
  
  adj_list <- setNames(adj_df$children, adj_df$from)
  
  # Simple recursive tree builder for primary structure
  build_primary_tree <- function(node) {
    if (node %in% leaf_nodes) {
      return(node)
    }
    
    children <- adj_list[[node]]
    if (is.null(children) || length(children) == 0) {
      return(node)
    }
    
    if (length(children) == 1) {
      return(build_primary_tree(children[1]))
    } else {
      child_strs <- sapply(children, build_primary_tree)
      return(paste0("(", paste(child_strs, collapse = ","), ")"))
    }
  }
  
  if (length(root_nodes) == 1) {
    primary_tree <- build_primary_tree(root_nodes[1])
    primary_newick <- paste0(primary_tree, ";")
  } else {
    stop("Multiple or no root nodes found.")
  }
  
  cat("\nPrimary tree structure:\n")
  cat(primary_newick, "\n")
  
  # Document admixture events
  secondary_edges <- edges %>%
    anti_join(primary_edges, by = c("from", "to"))
  
  cat("\nSecondary/Admixture edges:\n")
  print(secondary_edges %>% select(from, to, weight))
  
  # Return both the primary tree and admixture information
  result <- list(
    primary_tree = primary_newick,
    admixture_edges = secondary_edges,
    admixture_probs = admix_probs,
    note = "Complex admixture graph simplified to primary tree structure. Consider manual network construction."
  )
  
  return(result)
}

# Alternative function for manual network construction
create_network_info <- function(graph) {
  edges <- graph$edges
  
  cat("=== Network Construction Information ===\n")
  cat("For manual PhyloNetworks construction, you have:\n\n")
  
  # Identify components
  parent_counts <- edges %>%
    group_by(to) %>%
    summarise(n_parents = n(), .groups = 'drop')
  
  admix_nodes <- parent_counts %>% filter(n_parents > 1)
  
  cat("Admixture nodes (reticulations):\n")
  for (i in 1:nrow(admix_nodes)) {
    node <- admix_nodes$to[i]
    parents <- edges %>% filter(to == node)
    cat(sprintf("  %s <- %s\n", node, paste(parents$from, collapse = " + ")))
    
    # Calculate probabilities
    total_weight <- sum(parents$weight)
    probs <- parents$weight / total_weight
    for (j in 1:nrow(parents)) {
      cat(sprintf("    from %s: %.3f\n", parents$from[j], probs[j]))
    }
  }
  
  cat("\nLeaf nodes:", paste(setdiff(edges$to, edges$from), collapse = ", "), "\n")
  cat("Root node:", paste(setdiff(edges$from, edges$to), collapse = ", "), "\n")
  
  return(invisible(list(edges = edges, admix_nodes = admix_nodes)))
}

# Usage:
graph<- all_graphs$PhyloNetworks_best_network
result <- convert_admixtools_to_newick(graph)
network_info$edges <- create_network_info(graph)

tree<-read.tree(text =result$primary_tree)
plot(tree)
