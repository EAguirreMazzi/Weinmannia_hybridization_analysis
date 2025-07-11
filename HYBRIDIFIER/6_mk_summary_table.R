rm(list = ls())
library(ape)
library(ggplot2)
library(ggpubr)
library(igraph)
library(reshape2)
#
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"hybridifier/", sep="")

#load summary
specimen_table <- read.table(paste0(figures, "Appendix_1_Specimen_table_min80.txt"), header = TRUE, sep="\t")
db$Inferred.hybrid.generation<-specimen_table$Inferred.hybrid.generation[match(db$Project_ID,specimen_table$Specimen.Number)]
#get test info
test_info <- read.table("2_hybridization/central_andes/v6/gghybrid/empirical_test_info_min80.txt", header = T)
#load results from hy_MLC (with curated assignmets for those that had distinc assignment in different tests (category column))
df <- readRDS(paste0(fpath, "Hy-MLC_curated_classification.RDS"))
#merge final classification one assignment per specimen
final_class<-aggregate(df$category, by=list(df$INDLABEL), FUN=unique)
names(final_class)<-c("Sequence_ID","Hybrid_generation")
#load hybridifier data (rm duplicated sample_analysis that were run twice when doing batches)
db$Inferred.hybrid.generation[match(final_class$Sequence_ID, db$Sequence_ID)] == final_class$Hybrid_generation #just checking it correct on the summary df



## FIRST CREATE A SUMMARY OF ALL TESTS
test_summary <- matrix(0, ncol = 4, nrow = nrow(test_info))
colnames(test_summary)<- c("Pure", "F1_F2", "BX0", "BX1")
for(i in seq_along(test_info$test)){
    tmp<-df[df$analysis == test_info$test[i],]
    tmp_sum<-aggregate(tmp$INDLABEL, by=list(category=tmp$category), FUN=length)
    test_summary[i,"Pure"]<- tmp_sum[tmp_sum$category=="Pure","x"]
    #test_summary[i,"Pure_0"]<- tmp_sum[tmp_sum$category=="Pure_0","x"]
    #test_summary[i,"Pure_1"]<- tmp_sum[tmp_sum$category=="Pure_1","x"]
    test_summary[i,"F1_F2"]<- ifelse(length(tmp_sum[tmp_sum$category=="F1_F2","x"])==0, 0, tmp_sum[tmp_sum$category=="F1_F2","x"])
    test_summary[i,"BX0"]<- ifelse(length(tmp_sum[tmp_sum$category=="BX0","x"])==0, 0, tmp_sum[tmp_sum$category=="BX0","x"])
    test_summary[i,"BX1"]<- ifelse(length(tmp_sum[tmp_sum$category=="BX1","x"])==0, 0, tmp_sum[tmp_sum$category=="BX1","x"])
}
test_summary<- cbind(test_info, test_summary)
#rowSums(test_summary[,c("Pure", "F1_F2", "BX0", "BX1")])== test_summary$Nindiv #Two test dont match because of some individuals per group that were not_evaluated, see appendix1
test_summary$Nindiv <- rowSums(test_summary[,c("Pure", "F1_F2", "BX0", "BX1")])
#Do a bermoulli test to estimate the proportion of hybrids
prop_test_hybrids<- list()

for(i in seq_along(test_info$test)){
btest<-binom.test(sum(test_summary[i,c("F1_F2", "BX0", "BX1")]), test_summary$Nindiv[i], p=0.01, alternative = "greater")
prop_test_hybrids[[i]]<-cbind(
                              total_indiv=test_summary$Nindiv[i],
                              total_hybrids=sum(test_summary[i,c("F1_F2", "BX0", "BX1")]),
                              estimate_proportion=round(btest$estimate,3),
                              low_interval_of_prop = round(btest$conf.int[1],3),
                              high_interval_of_prop = round(btest$conf.int[2],3),
                              p_val=btest$p.value)
}; prop_test_hybrids<- as.data.frame(do.call(rbind, prop_test_hybrids))

range(prop_test_hybrids$estimate_proportion)
mean(prop_test_hybrids$estimate_proportion)

range(prop_test_hybrids$total_hybrids)
mean(prop_test_hybrids$total_hybrids)

sum(prop_test_hybrids$p_val <=0.05)
#Do a bermoulli test to estimate the proportion of f1f2
prop_test_F12<- list()
for(i in seq_along(test_info$test)){
btest<-binom.test(sum(test_summary[i,c("F1_F2")]), test_summary$Nindiv[i], p=0.01, alternative = "greater")
prop_test_F12[[i]]<-cbind(estimate_proportion=round(btest$estimate,3),low_interval_of_prop = round(btest$conf.int[1],3),high_interval_of_prop = round(btest$conf.int[2],3),p_val=btest$p.value)
}; prop_test_F12<- as.data.frame(do.call(rbind, prop_test_F12))

dim(prop_test_F12[!prop_test_F12$estimate_proportion <=0,])
range(prop_test_F12[!prop_test_F12$estimate_proportion <=0,"estimate_proportion"])
mean(prop_test_F12[!prop_test_F12$estimate_proportion <=0,"estimate_proportion"])


#Do a bermoulli test to estimate the proportion of BX
prop_test_BX<- list()
for(i in seq_along(test_info$test)){
btest<-binom.test(sum(test_summary[i,c("BX0", "BX1")]), test_summary$Nindiv[i], p=0.01, alternative = "greater")
prop_test_BX[[i]]<-cbind(estimate_proportion=round(btest$estimate,3),low_interval_of_prop = round(btest$conf.int[1],3),high_interval_of_prop = round(btest$conf.int[2],3),p_val=btest$p.value)
}; prop_test_BX<- as.data.frame(do.call(rbind, prop_test_BX))

dim(prop_test_BX[!prop_test_BX$estimate_proportion <=0,])
range(prop_test_BX[!prop_test_BX$estimate_proportion <=0,"estimate_proportion"])
mean(prop_test_BX[!prop_test_BX$estimate_proportion <=0,"estimate_proportion"])

write.table(test_summary,file = paste0(fpath, "Hybrid_summary_table.txt"), quote = F)
write.table(prop_test_hybrids,file = paste0(fpath, "proportion_test_allhybrids.txt"), quote = F)
write.table(prop_test_F12,file = paste0(fpath, "proportion_test_f12.txt"), quote = F)
write.table(prop_test_BX,file = paste0(fpath, "proportion_test_bx.txt"), quote = F)












####
#FOLLOWING CODE IS EXPERIMENTAL: TRYING TO SUMMARIZE PATTERNS OF HYBRIDIZATION USING NETWORK GRAPHS
#now make them graphs I will use the edgelist format because is easier to built from my df and tree
links_F12 <- test_summary[prop_test_F12$p_val <= 0.05 ,c("source0", "source1","F1_F2" )]
#for BX duplicate and reverse source0 and source1 to get other source target combinaion
links_BX <- test_summary[prop_test_BX$p_val <= 0.05 ,c("source0", "source1","BX0","BX1" )]
links_BX2 <- links_BX; names(links_BX2)<-c( "target", "source", "BX", "BX1")
links_BX$BX0<- NULL; names(links_BX) <- c("source", "target", "BX")
links_BX2$BX1<-NULL; links_BX2 <- links_BX2[, names(links_BX)]
links_BX <- rbind(links_BX, links_BX2)
links_BX<- links_BX[!links_BX$BX == 0,]

#read phylogeny and turn edges into a graph basic structure reflecting topology
edges<-data.frame(MLtree$edge)
edges$X2[match(1:13,edges$X2)]<- MLtree$tip.label
lo<- layout_as_tree(graph_from_edgelist(as.matrix(edges)))
#F1 and F2
names(edges)<- c("source0","source1")
edges_F12<- as.matrix(rbind(edges, links_F12[,1:2]))
graph_F12<-graph_from_edgelist(edges_F12, directed = T)
dim(edges_F12)

#Edge properties
E(graph_F12)$curve <-  c(rep(0, 24),rep(0.1, 8))
E(graph_F12)$color <-  c(rep("gray", 24),rep("blue", 8))
E(graph_F12)$width <-  c(rep(1, 24), prop_test_F12$estimate_proportion[prop_test_F12$p_val<=0.05]*5)
# vertices properties
V(graph_F12)$size <- ifelse(V(graph_F12)$name %in% MLtree$tip.label, 20, 0)
V(graph_F12)$name[-match(MLtree$tip.label,V(graph_F12)$name)] <- ""
V(graph_F12)$color<- "grey"
V(graph_F12)$color[match(MLtree$tip.label,V(graph_F12)$name)] <- na.exclude(group_species$color[match(V(graph_F12)$name, group_species$species)])
#
##BACKCROSSES
names(edges)<- names(links_BX)[1:2]
edges_BX<- as.matrix(rbind(edges, links_BX[,1:2]))
graph_BX<-graph_from_edgelist(edges_BX, directed = T)
dim(edges_BX)
52-24
#Edge properties
E(graph_BX)$curve <-  c(rep(0, 24),rep(0, 28))
E(graph_BX)$color <-  c(rep("gray", 24),rep("red", 28))
E(graph_BX)$width <-  c(rep(1, 24),rep(prop_test_BX$estimate_proportion[prop_test_BX$p_val<=0.05],2)*5)
E(graph_BX)$arrow <-  c(rep(0, 24),rep(10, 28))

# vertices properties
V(graph_BX)$size <- ifelse(V(graph_BX)$name %in% MLtree$tip.label, 20, 0)
V(graph_BX)$name[-match(MLtree$tip.label,V(graph_BX)$name)] <- ""
V(graph_BX)$color<- "grey"
V(graph_BX)$color[match(MLtree$tip.label,V(graph_BX)$name)] <- na.exclude(group_species$color[match(V(graph_BX)$name, group_species$species)])
#
svg(paste0(figures,"networks.svg"), width=14, height=14)
par(mfrow=c(1,2), oma= c(0,0,0,0))
plot.igraph(graph_F12,
    layout=lo,
    #
    edge.arrow.size=0,
    edge.curved= E(graph_F12)$curve,
    edge.color= E(graph_F12)$color,
    edge.width = E(graph_F12)$width,
        #
    vertex.size = V(graph_F12)$size,
    vertex.color=V(graph_F12)$color, horiz=FALSE)

plot.igraph(graph_BX,
    layout=lo,
    #
#    edge.arrow.size=E(graph_BX)$arrow,
#   edge.arrow.width=E(graph_BX)$arrow,
    edge.curved= E(graph_BX)$curve,
    edge.color= E(graph_BX)$color,
    edge.width = E(graph_BX)$width,
        #
    vertex.size = V(graph_BX)$size,
    vertex.color=V(graph_BX)$color, horiz=FALSE)
dev.off()



# svg(paste0(fpath,"hibridization_network.svg"), width = 20, height = 20)
# par(mfrow=c(2,2))
# #plot F1/F2 no color codes
# plot(networkF12, 
# vertex.size=V(networkF12)$x,
# edge.width=E(networkF12)$x,
# #vertex.color=my_color,
# layout=node_layout,
# main="F1 or F2 hybrids")

# #plot BX idegree of in color coded
# degree_in<-degree(networkBX, mode = "in")
# min_di<-min(degree_in)
# max_di<-max(degree_in)
# color_in<- rgb(degree_in,max_di-degree_in,0,maxColorValue=max_di)

# plot(networkBX, 
# vertex.size=V(networkBX)$x,
# #vertex.size=degree(networkBX, mode = "in"),
# edge.width=E(networkBX)$x,
# edge.arrow.size=E(networkBX)$x*1, 
# vertex.color=color_in,
# edge.arrow.width=E(networkBX)$x*2,
# edge.curved=0.1,
# layout=node_layout,
# main="Backcross hybrids (#Inward links colored)")
# legend("bottom", legend=sort(unique(degree_in)),
# col = rgb(sort(unique(degree_in)),max_di-sort(unique(degree_in)),0,maxColorValue=max_di),
# bty = "n", pch=20 , pt.cex = 3, cex = 1.5,
# horiz = TRUE)

# #plot BX out degree of in color coded
# degree_out<-degree(networkBX, mode = "out")
# min_do<-min(degree_out)
# max_do<-max(degree_out)
# color_out<- rgb(degree_out,max_do-degree_out,0,maxColorValue=max_do)

# plot(networkBX, 
# vertex.size=V(networkBX)$x,
# #vertex.size=degree(networkBX, mode = "in"),
# edge.width=E(networkBX)$x,
# edge.arrow.size=E(networkBX)$x*1, 
# vertex.color=color_out,
# edge.arrow.width=E(networkBX)$x*2,
# edge.curved=0.1,
# layout=node_layout,
# main="Backcross hybrids(#Outward links colored)")
# legend("bottom", legend=sort(unique(degree_out)),
# col = rgb(sort(unique(degree_out)),max_do-sort(unique(degree_out)),0,maxColorValue=max_do),
# bty = "n", pch=20 , pt.cex = 3, cex = 1.5,
# horiz = TRUE)


# #plot BX out degree of in color coded
# degree_all<-degree(networkBX, mode = "all")
# min_da<-min(degree_all)
# max_da<-max(degree_all)
# color_all<- rgb(degree_all,max_da-degree_all,0,maxColorValue=max_da)

# plot(networkBX, 
# vertex.size=V(networkBX)$x,
# #vertex.size=degree(networkBX, mode = "in"),
# edge.width=E(networkBX)$x,
# edge.arrow.size=E(networkBX)$x*1, 
# vertex.color=color_all,
# edge.arrow.width=E(networkBX)$x*2,
# edge.curved=0.1,
# layout=node_layout,
# main="Backcross hybrids(#All links colored)")
# legend("bottom", legend=sort(unique(degree_all)),
# col = rgb(sort(unique(degree_all)),max_da-sort(unique(degree_all)),0,maxColorValue=max_da),
# bty = "n", pch=20 , pt.cex = 3, cex = 1.5,
# horiz = TRUE)
# dev.off()

# }