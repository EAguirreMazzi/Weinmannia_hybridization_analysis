

#THIS SHOULD WORK WITH ANY NUMBER OF TREES AS LONG AS THEY ARE IN A LIST WITH NAMED ELEMENTS

pairs<-t(combn(names(trees),2))
common_splits<- list()
clades <- list()
tree_names<-names(trees)

for(pair in 1:nrow(pairs)){
  it1<-pairs[pair,1]
  it2<-pairs[pair,2]
  matched_descedants<-attr(RobinsonFoulds(trees[[it1]], trees[[it2]], reportMatching = TRUE),"matchedSplits")
  matched_descedants<-unlist(lapply(strsplit(matched_descedants, " \\| "), function(x){ x[[1]]}))
  tree1_MRCA <- c()
  tree2_MRCA <- c()
  clades_pair<-list()
    for(i in seq_along(matched_descedants)){
    clades_pair[[i]] <- unlist(strsplit(matched_descedants[i]," "))
    tree1_MRCA<- c(tree1_MRCA, getMRCA(trees[[it1]], clades_pair[[i]]))
    tree2_MRCA<- c(tree2_MRCA, getMRCA(trees[[it2]], clades_pair[[i]]))
    }
  clades[[paste0(it1,"_",it2)]] <- clades_pair
  common_splits[[paste0(it1,"_",it2)]] <- setNames(list(tree1_MRCA, tree2_MRCA), c(it1, it2))
}

clade_names_list<-lapply(clades, function(x){lapply(lapply(x, sort),paste0, collapse = ",")})
common_splits_df <- data.frame(clade=unique((unlist(clade_names_list)))[order(nchar(unique((unlist(clade_names_list)))))],
                  name=paste0("clade_", length(unique((unlist(clade_names_list)))):1))

#now compile this info into a dataframe
common_splits_df$tree_set<- ""
common_splits_df[tree_names]<- ""

for(pair in 1:nrow(pairs)){
  it1<-pairs[pair,1] #it= index of tree
  it2<-pairs[pair,2]
  comp<-paste0(it1,"_",it2)
  for(i in seq_along(clade_names_list[[comp]])){
  clade<-clade_names_list[[comp]][[i]]
  mrca1<-common_splits[[comp]][[it1]][[i]]
  mrca2<-common_splits[[comp]][[it2]][[i]]
  common_splits_df[common_splits_df$clade == clade, it1]<-mrca1  
  common_splits_df[common_splits_df$clade == clade, it2]<-mrca2
  }  
}

i<-1
for(i in 1:nrow(common_splits_df)){
  tmp<-common_splits_df[i,tree_names]
  common_splits_df$tree_set[i]<-paste0(names(trees)[!tmp==""], collapse = "+")
}

#now after the above loop inferno lets plot the trees

common_splits_df$tree_set<-gsub("raxml", "RAxML",common_splits_df$tree_set)
common_splits_df$tree_set<-gsub("svdq", "SVDQuartets",common_splits_df$tree_set)
common_splits_df$tree_set<-gsub("snaqma\\+snaqmi", "SNaQ (h=1) major and minor trees",common_splits_df$tree_set)
common_splits_df$tree_set<-gsub("snaqma", "SNaQ (h=1) major tree",common_splits_df$tree_set)
common_splits_df$tree_set<-gsub("snaqmi", "SNaQ (h=1) minor tree",common_splits_df$tree_set)
common_splits_df$tree_set<-gsub("\\+", "\\ + ",common_splits_df$tree_set)



tree_names2<-gsub("raxml", "RAxML",tree_names)
tree_names2<-gsub("svdq", "SVDQuartets",tree_names2)
tree_names2<-gsub("snaqma", "SNaQ (h=1) major tree",tree_names2)
tree_names2<-gsub("snaqmi", "SNaQ (h=1) minor tree",tree_names2)


i<-1
tree_p<-list()
for(i in seq_along(trees)){
  tmp_p<- ggtree(trees[[i]], branch.length = "none")
  tmp_d<-data.frame(tmp_p$data)
  rango<-range(tmp_d$x); rango[2]<- rango[2]+2
  tmp_n<-common_splits_df[,c("tree_set",tree_names[i])]; names(tmp_n)[2]<-"node"
  tmp_d<-merge(tmp_d, tmp_n, by="node")
  

tree_p[[i]] <- tmp_p + 
  geom_tiplab(size = 5, align = TRUE, linesize = 0.5) +  # Added alignment parameters
  geom_point(data = tmp_d, 
             aes(x = x, y = y, color = tree_set), 
             size = 10, shape = 16, alpha = 0.6) +
  scale_color_manual(values = setNames(
    RColorBrewer::brewer.pal(length(unique(common_splits_df$tree_set)), "Dark2"),
    unique(common_splits_df$tree_set))) +
  labs(title = tree_names2[i]) +
  xlim(rango) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, size = 12),  # Center the title
    plot.margin = margin(1, 3, 1, 1, "cm")  # Adjust margins (top, right, bottom, left)
  ) +
  coord_cartesian(clip = "off")  # Allow labels to extend beyond plot area
}
#make the legend
library(ggpubr)
legend<-ggplot(data= cbind.data.frame(Phylogeny=common_splits_df$tree_set, x=1:length(common_splits_df$tree_set), y=1:length(common_splits_df$tree_set)))+
geom_point(aes(x=x,y=y, color=Phylogeny), shape=16, size=10,alpha=0.6)+
scale_color_manual(values = setNames(
    RColorBrewer::brewer.pal(length(unique(common_splits_df$tree_set)), "Dark2"),
    unique(common_splits_df$tree_set)))+
    theme(legend.position = "bottom")



svg(paste0(figures,"compare_topologies.svg"), width = 14, height = 7)
ggarrange(plotlist = tree_p, ncol = 4, nrow = 1, labels = LETTERS[1:4],legend="bottom", legend.grob = get_legend(legend))  
dev.off()





