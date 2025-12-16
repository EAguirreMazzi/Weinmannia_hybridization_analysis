rm(list = ls())
library(tanggle)
library(phangorn)
library(ape)
library(igraph)
library(admixtools)
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")
#LOAD GENOTYPE DATA
genotype_data <- paste0(fpath, "All_and_trich")
#
f2_blocks <- f2_from_geno(pref=genotype_data, format = "plink",
  maxmiss = 1, minmaf = 0, maxmaf = 1, blgsize = 100)
pops <- dimnames(f2_blocks)[[1]]
#Load assumed topology (SVDQ), make it a network with different hypothesis
tree<-read.tree(text = "(crassifolia,((((subsessiliflora,lechleriana),ovata),(reticulata,yungasensis)),(((trichosperma),sorbifolia),(fagaroides,hirtella))),bangii);")
tree<-root.phylo(tree, "trichosperma")
tree$tip.label[1]<- "Outgroup"
#Find other graphs letting admixtools find the graphs
outpath <- paste0(fpath, "automated_search_graphs/")


# In-search constraints (steering toward level-1)
# We use admix_constraints so that each population can be in at most one admixture event.
# This is not identical to the formal “level-1” definition, but it’s a strong proxy — 
# because overlapping cycles almost always come from nodes with multiple reticulations affecting 
# them or their ancestors.

# Each pop can only be in at most one admixture event
admix_constraints <- do.call(rbind, lapply(pops, function(pop) {
  data.frame(pop = pop, type = "max", value = 1)}))



# Step 1: Search for H=0
res_h0 <- find_graphs(
  data = f2_blocks,
  outpop = "trichosperma",
  numadmix = 0,
  numgraphs = 1,   # Keep just the best
  reject_f4z = 4)  

# Run with constraints
res <- find_graphs(
  data = my_fstats,
  pops = pops,
  numadmix = 2,
  admix_constraints = admix_constraints,
  mutfuns = c("random_swap", "add_admix", "remove_admix") # avoid too many cycles
)
pops


dir.create(outpath)
for(max_admix in 0:10){
   for(i in 1:10){
   admixture_graphs = find_graphs(f2_blocks, max_admix =max_admix, outpop = "trichosperma",reject_f4z=4)
  winner = admixture_graphs %>% dplyr::slice_min(score)
    readr::write_tsv(winner$edges[[1]],
       file = paste0(outpath, "edges_numadmix_",max_admix,"_",i,'.tsv'))
   }
}


#compare fits of these graphs using the resample_multibootstrap approach
read.graph<- function(x){read.table(x, header = T) %>% edges_to_igraph()}

list.files(outpath)

#make a table wiith graph info
graph_paths<-data.frame(index=1:110,path=paste0(outpath,list.files(outpath)))
automated_graph_info<-cbind(graph_paths,do.call(rbind.data.frame,lapply(graph_paths$path, function(x){unlist(strsplit(gsub(".tsv","",strsplit(x, "numadmix_")[[1]][2]), "_"))})))
names(automated_graph_info)<- c("index", "file","max_admix", "rep")

#read fitted graphs
winners <- lapply(paste0(outpath,list.files(outpath)), read.graph)
# #fit graphs with bootstrap (takes several hours for 110 graphs ~10 hours)
fits = qpgraph_resample_multi(f2_blocks, winners, nboot = 100)
#save(fits,automated_graph_info, file = paste0(fpath,"automated_graph_bootstrap_fits.Rdata"))
#(the image is 32 gb so i will just collect the innfo i need in a table and forget about it)

for(n in 1:10)

fits[1]



#get mean scores
automated_graph_info$mean_scores <- unlist(lapply(fits, function(x){ mean(x$score) }))
automated_graph_info$median_scores <- unlist(lapply(fits, function(x){ median(x$score) }))
compare.fits.all<- list()
for(max_admix in 0:10){
   index_ori<-which(automated_graph_info$max_admix == max_admix)
   #within these graphs select the best based on median
   best_graph_median <- index_ori[which.min(automated_graph_info$median_scores[index_ori])]
   other_graphs <- index_ori[!index_ori ==best_graph_median]
   #compare the fits of the rest with the best
   compare.fits<- list()
   for(i in other_graphs){
    compare.fits[[i]]<- unlist(compare_fits(fits[[best_graph_median]]$score,fits[[i]]$score))
   }; compare.fits<- data.frame(do.call(rbind,compare.fits))
   compare.fits<-cbind(data.frame(max_admix=max_admix,index_best_each_numadmix=best_graph_median, index_other=other_graphs), compare.fits)
   compare.fits.all[[max_admix+1]] <- compare.fits
};compare.fits.all<- do.call(rbind, compare.fits.all)
dim(compare.fits.all)
#just check: none should be better, because we compared with the best based on median
compare.fits.all$p_emp <= 0.05 & compare.fits.all$diff > 0 #all should be false

#now lets get thos whose fit is not statistically worst than the better based onn median
no_different_than_best<-compare.fits.all$index_other[compare.fits.all$p_emp <= 0.05]

selected_graphs_index <- c(unique(compare.fits.all$index_best_each_numadmix), no_different_than_best)
selected_graphs_index[order(selected_graphs_index)]
selected_graphs_info<-automated_graph_info[automated_graph_info$index %in% selected_graphs_index,]
all_scores<-do.call(cbind,lapply(fits, function(x){ x$score }))

#USING ALL GRAPHS
sequential_comparision<- list()
ci_scores_df<- data.frame(matrix(nrow=11, ncol=4)); names(ci_scores_df)<- c("max_admix","mean_score", "ci_low", "ci_high")
all_scores_within_max_admix<-list()
for(max_admix in 0:9){
   max_admix1<-automated_graph_info$index[automated_graph_info$max_admix == max_admix]
   max_admix2<-automated_graph_info$index[automated_graph_info$max_admix == max_admix + 1]
   sequential_comparision[[max_admix+1]]<-c(max_admix1=max_admix, max_admix2=max_admix +1,
      unlist(compare_fits(c(all_scores[,max_admix1]),c(all_scores[,max_admix2]))))
   #extract confidence intervals and mean of each max_admix
  ci_scores<- t.test(c(all_scores[,max_admix1]))
  ci_scores_df[max_admix+1,]<-unname(c(max_admix, ci_scores$estimate, ci_scores$conf.int[1:2]))
  all_scores_within_max_admix[[max_admix+1]]<- c(all_scores[,max_admix1])
  if(max_admix == 9){
   ci_scores<- t.test(c(all_scores[,max_admix2]))
  ci_scores_df[max_admix+2,]<-unname(c(max_admix+1,ci_scores$estimate, ci_scores$conf.int[1:2]))
  all_scores_within_max_admix[[max_admix+2]]<- c(all_scores[,max_admix2])
  }
};sequential_comparision <- data.frame(do.call(rbind, sequential_comparision))

#make a boxplot with all score fits and the score fits of best graph each numadmix
all_scores_within_max_admix<-do.call(cbind.data.frame,all_scores_within_max_admix);names(all_scores_within_max_admix)<- 0:10
index_best_graphs<-c(); for(h in 0:10){index_best_graphs<-c(index_best_graphs,best_graph_info$index[best_graph_info$max_admix==h])}
best_scores_each_max_admix<-data.frame(all_scores[,index_best_graphs]);names(best_scores_each_max_admix)<- 0:10

scores_boxplot<-rbind(reshape2::melt(best_scores_each_max_admix),reshape2::melt(all_scores_within_max_admix))
scores_boxplot$graphs<-c(rep("Best graph",1100),rep("All graphs",11000))


boxplot_scores<-ggplot(scores_boxplot)+
   geom_boxplot(aes(x=variable, y=value, fill=graphs))+
   scale_fill_manual(values=c("white","gray"))+
   labs(fill="Graphs per each MAE")+
   xlab("Maximum Admixture Events (MAE)")+ ylab("Bootstrap Scores (BS)")+
   theme_classic()+ theme(legend.position = "bottom")


#USING BEST GRAPHS (NO DIFFERENCE BETWEEN BEST BASED ON MEDIAN SCORE AND STATISTIC COMPARISION USING BOOTSTRAP SCORES)
# sequential_comparision<- list()
# for(max_admix in 0:9){
#    max_admix1<-selected_graphs_info$index[selected_graphs_info$max_admix == max_admix]
#    max_admix2<-selected_graphs_info$index[selected_graphs_info$max_admix == max_admix + 1]
#    sequential_comparision[[max_admix+1]]<-c(max_admix1=max_admix, max_admix2=max_admix +1,
#       unlist(compare_fits(rowMeans(all_scores[,max_admix1]),rowMeans(all_scores[,max_admix2]))))
# };sequential_comparision <- data.frame(do.call(rbind, sequential_comparision))

#USING ONLY BEST GRAPHS BASED ON MEDIAN SCORE
# best_graph_info<-selected_graphs_info[selected_graphs_info$index %in% unique(compare.fits.all$index_best_each_numadmix),]
# max_admix<-0
# sequential_comparision<- list()
# for(max_admix in 0:9){
#    max_admix1<-best_graph_info$index[best_graph_info$max_admix == max_admix]
#    max_admix2<-best_graph_info$index[best_graph_info$max_admix == max_admix + 1]
#    sequential_comparision[[max_admix+1]]<-c(max_admix1=max_admix, max_admix2=max_admix +1,
#       unlist(compare_fits(all_scores[,max_admix1],all_scores[,max_admix2])))
# }; sequential_comparision <- data.frame(do.call(rbind, sequential_comparision))
#We decided to use all graphs because in all cases drops down at 4 but when using only best fit graphs
# it goes up again, This is likely reflecting the increased variance in scores when increasing admixture events

sequential_comparision$significant_increase <- ifelse(sequential_comparision$p_emp<=0.05, "p-value < 0.05","p-value > 0.05") 
sequential_comparision$max_admix2 <- factor(sequential_comparision$max_admix2, levels = 1:10)
delta_scores <- ggplot(sequential_comparision)+
   geom_point(aes(x=max_admix2, y=diff,color=significant_increase), size=3)+
   geom_line(aes(x=max_admix2, y=1:10), linetype=2, alpha=0.8)+
   geom_segment(aes(x=max_admix2,xend=max_admix2, y=ci_low,yend=ci_high,color=significant_increase))+
   xlab("Maximum Admixture Events (MAE)")+ylab("Difference in BS (MAE - [MAE-1])")+
   labs(color="Difference significance")+
   scale_color_manual(values=c("tomato","darkgray"))+
   theme_classic()+
   theme(legend.position ="bottom")
#
library(ggpubr)
svg(paste0(fpath, "automated_graph_fits.svg"), height = 8.5, width = 8.5)
ggarrange(boxplot_scores,delta_scores, nrow=2, labels = c("A","B"))
dev.off()

write.table(automated_graph_info, row.names = F, quote = F, sep="\t")
write.table(round(all_scores,3), row.names = F, quote = F, sep="\t")
automated_graph_info$numadmix <- unlist(lapply(winners,numadmix))
automated_graph_info$fit_interpretation <- "lesser_fit_within_max_admix"
automated_graph_info$fit_interpretation[automated_graph_info$file %in% selected_graphs_info$file] <- "no_significant_difference_with_best_max_admix"
automated_graph_info$fit_interpretation[automated_graph_info$file %in% best_graph_info$file] <- "Best_graph_each_max_admix_based_on_median"

write.table(automated_graph_info, quote = F, row.names = F,col.names = T, 
file = paste0(fpath, "automated_graph_info.txt")
)
#Plot best graphs
admixgraphs_automated <- list()
for(i in 0:10){
index_graph <- best_graph_info$index[best_graph_info$max_admix == i]
index_table <- which(best_graph_info$max_admix == i)
graph_i <- qpgraph(f2_blocks,read.graph(best_graph_info$file[index_table]))
admixgraphs_automated[[i+1]] <- plot_graph(graph_i$edges,
        highlight_unidentifiable=TRUE,color = FALSE,textsize = 2.5, 
        title = paste0("Max. Admixture Events = ",best_graph_info$max_admix[index_table],"\n(score=",round(best_graph_info$median_scores[index_table],2),")"))
}
pdf(paste0(fpath, "Best_automated_admixture_graphs.pdf"),width = 11.5, height = 7)
admixgraphs_automated
dev.off()

save(all_scores, file=paste0(fpath, "automated_search_bootstraped_scores.RDS"))


