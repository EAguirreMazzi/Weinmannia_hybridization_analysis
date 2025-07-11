rm(list = ls())
library(vcfR)
library(admixtools)
library(tidyverse)
#admixtools::run_shiny_admixtools()

wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
prefix <- "phy10X"
fpath  <- paste0(wd,"admixtools/",prefix,"/")
#
genotype_data <- paste0(fpath, prefix)
# get F2 blocks
f2_blocks <- f2_from_geno(pref=genotype_data, format = "plink",
  maxmiss = 1,  minmaf = 0, maxmaf = 1, blgsize = 100)
pops <- dimnames(f2_blocks)[[1]]

#LOAD ALL GRAPHS
all_graphs <- lapply(paste0(fpath, "qpgraph_search_2_edges_",1:10,'.tsv'), function(x){
    read_table(x) %>% edges_to_igraph()
})
#load all found graph original scores
scores<-do.call(rbind,lapply(paste0(fpath,"qpgraph_",0:10,'_score2.tsv'),read.table));scores$V1<-0:10;names(scores)<-c("numadmix","search_score")
#compute score with qgraph using the out-of-sample approach
nblocks = dim(example_f2_blocks)[3]
train = sample(1:nblocks, round(nblocks/2))
scores$fit<-rep(NA, 11)
scores$fair_fit<-rep(NA, 11)

zscores<- list()

for(i in seq_along(all_graphs)){
graph = all_graphs[[i]]
qpg_results = qpgraph(data=f2_blocks[,,train], 
                      graph,
                      f2_blocks_test = f2_blocks[,,-train])
scores$fit[i] <- qpg_results$score
scores$fair_fit[i] <- qpg_results$score_test
zscores[[i]]<- data.frame(qpg_results$f3)$z
}

zscores<- t(do.call(rbind, zscores));
scores$f3_zscore_mean <- colMeans(zscores)
zscores<-data.frame(zscores);colnames(zscores)<- paste0("numadmix", 0:10);zscores<-reshape2::melt(zscores)
library(ggplot2)

ggplot(zscores) + geom_boxplot(aes(y=value,group=variable)) + geom_hline(yintercept = 4)
#





#now lets use a similar approach but with bootstrap
fits = qpgraph_resample_multi(f2_blocks, all_graphs, nboot = 100)
pairs<-t(combn(1:11,2))
compare_all_fits<- list()
for(i in 1:nrow(pairs)){
   compare_all_fits[[i]]<- unlist(compare_fits(fits[[pairs[i,1]]]$score_test,fits[[pairs[i,2]]]$score_test))
}
pairs<-data.frame(t(combn(0:10,2))); colnames(pairs) <- c("numadmix1","numadmix2")
compare_all_fits<-do.call(rbind,compare_all_fits)
compare_all_fits<- cbind(pairs, compare_all_fits)
compare_all_fits[compare_all_fits$numadmix1 == 5 &
                 compare_all_fits$numadmix2 == 6,]


compare_all_fits[compare_all_fits$numadmix1 == 5,]


admixgraphs<-list()
for(i in seq_along(all_graphs)){
admixgraphs[[i]] <- plot_graph(qpgraph(f2_blocks, all_graphs[[i]])$edge,
        highlight_unidentifiable=TRUE, 
        title = paste0("numadmix=", c(0:10)[i]))
}

pdf(paste0(fpath, "all_admixture_graphs.pdf"),width = 10, height = 10)
admixgraphs
par(mfrow=c(3,2))

plot(scores$numadmix, scores$search_score,col="blue", cex=2, type="b",main="search_scores")
plot(diff(scores$search_score)*-1, col="blue", cex=2, type="b",main="delta_search_scores");abline(h = 0, col="red")

plot(scores$numadmix, scores$fair_fit,col="blue", cex=2, type="b",main="Out-of-sample_(fair)_score")
plot(diff(scores$fair_fit)*-1, col="blue", cex=2, type="b",main="delta_fair_score");abline(h = 0, col="red")

plot(scores$numadmix, scores$fit,col="blue", cex=2, type="b",main="fit_score")
plot(scores$numadmix, scores$f3_zscore_mean, type="b",main="mean_z.score(f3)")

dev.off()






#Based on this it seem numadmix 5 shows relatively higher improvement in relation to the previous

