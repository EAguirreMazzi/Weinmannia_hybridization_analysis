rm(list = ls())
library(ape)
library(ggplot2)
library(ggpubr)
library(reshape2)
library(ggtree)

#
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
source("2_hybridization/central_andes/scripts/GLMM/custom_functions.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"GLMM/", sep="")

#load data and tree
df_lm<-read.table( file=paste0(fpath, "Ready_data_frame.txt"),sep="\t", header = TRUE)
df_lm$KSD<- round(df_lm$KSD, 2) #round for visualization
df_lm$geo_dist <- round(df_lm$geo_dist_mean/1000) #round and make them KM

SNAQtree<-read.tree("2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/SNaQ_h2_major_tree_bestnet.nw")

#rename variables to avoid changing downstream script
names(df_lm)[names(df_lm)%in% c("geo_dist_mean","phylo_dist_min")] <- c("geo_dist","phylo_dist")

#FIRST subset data correpondin with data from only the upper or lower triangle

names(df_lm)

fixeff_to_plot<- cbind.data.frame(variable=c("FST", "phylo_dist","TCPD_net", "geo_dist","KSD"), 
    name= c("Fixation index\n(FST)", "Phylogenetic distance\n(substitutions/site)",
    "Phylogenetic distance\n(TCPD)", "Mean geographic\ndistance (Km)", "Altitudinal distribution\ndissimilarity (KSD)"))
fixeff_heatmaps <- list(); fixeff_matrices <- list()
for(i in seq_along(fixeff_to_plot$variable)){
    # First, ensure you have unique pairs (remove duplicates if needed)
    df_unique <- unique(df_lm[, c("source0", "source1", fixeff_to_plot$variable[i])])
    #initialize matrix(use template)
    m<- matrix(0, nrow = 10, ncol=10, dimnames = list(SNAQtree$tip.label[-1],SNAQtree$tip.label[-1]))
    # Fill the lower triangle
    m[cbind(df_unique$source0, df_unique$source1)] <- df_unique[,fixeff_to_plot$variable[i]]
    # Fill the upper triangle with NA (make symmetric)
    m[cbind(df_unique$source1, df_unique$source0)] <- df_unique[,fixeff_to_plot$variable[i]]
    # order matrix as in tree
    m <- m[SNAQtree$tip.label[-1],SNAQtree$tip.label[-1]]
    #save the matrices, set diagonal to 0 (this will be used to explore corr between vars) 
    diag(m) <- 0
    fixeff_matrices[[fixeff_to_plot$variable[i]]]<- m
    #keep lower tri and NA diagonal
    m[lower.tri(m)]<-NA;diag(m) <- NA
    melt_m<- melt(m)
    #plot the heatmaps
    hm <- ggplot(data=melt_m,
    aes(x=Var1, y=Var2, fill=value))+
    geom_tile()+
    geom_text(aes(label = round(value,3)),size=2)+
    scale_fill_distiller(palette = "Spectral", direction=-1,na.value = "white")+
    scale_x_discrete(position = "top") +
    labs(fill=fixeff_to_plot$name[i])+
    theme_minimal()+
    theme(panel.grid = element_blank(),
        legend.position = c(0.8,0.2),
        legend.text = element_text(size=5),   # Reduce legend text size
        legend.title = element_text(size=5),  # Reduce legend title size
        legend.key.size = unit(0.5, "cm"),    # Reduce legend key size (scale)
        axis.title = element_blank(), 
        axis.text.x = element_text(angle=90, vjust = 0.5),
        axis.text.y= element_blank())
    fixeff_heatmaps[[fixeff_to_plot$variable[i]]]<- hm
}


#plot response variables (proportion/count hybrids + pval)
response_to_plot<- cbind.data.frame(variable_sufix = c("_all", "_F12", "_BX"),
                    names   =  c("(BX + F1|F2)","(F1|F2)","(BX)"),
                    title= c("All hybrids", "1st or 2nd generation hybrids", "Backcross hybrids"))
df_lm$count_all<- rowSums(df_lm[,c("F1_F2","BX0","BX1")])
df_lm$count_F12<- df_lm[,c("F1_F2")]
df_lm$count_BX<- rowSums(df_lm[,c("BX0","BX1")])

response_heatmaps<- list()
report_hybridization<- list()

for(i in 1:nrow(response_to_plot)){
    hybrid_variables <- names(df_lm)[grep(response_to_plot$variable_sufix[i],names(df_lm))]
    # First, ensure you have unique pairs (remove duplicates if needed)
    df_unique <- unique(df_lm[, c("source0", "source1", hybrid_variables)])
    melt_vars<-list()
    for(j in seq_along(hybrid_variables)){    
        # initialize matrix(use template)
        m<- matrix(0, nrow = 10, ncol=10, dimnames = list(SNAQtree$tip.label[-1],SNAQtree$tip.label[-1]))
        # Fill the lower triangle
        m[cbind(df_unique$source0, df_unique$source1)] <- df_unique[,hybrid_variables[j]]
        # Fill the upper triangle with NA (make symmetric)
        m[cbind(df_unique$source1, df_unique$source0)] <- df_unique[,hybrid_variables[j]]
        #order matrix as in tree
        m <- m[SNAQtree$tip.label[-1],SNAQtree$tip.label[-1]]
  #      #save the matrices, set diagonal to 0 (this will be used to explore corr between vars) 
 #       diag(m) <- 0
#        fixeff_matrices[[fixeff_to_plot$variable[i]]]<- m
        #keep lower tri and NA diagonal
        report_hybridization[[response_to_plot$title[i]]]<-colSums(!m==0, na.rm = T)
        m[lower.tri(m)]<-NA;diag(m) <- NA
        melt_vars[[j]] <- melt(m, value.name = hybrid_variables[j])
    }
    melt_ms<-merge(merge(melt_vars[[1]], melt_vars[[2]],by=c("Var1","Var2")), melt_vars[[3]],by=c("Var1","Var2"))
    names(melt_ms)<- c("source0", "source1", "Proportion","p_val", "count")
    melt_ms$significance_code <- ifelse(melt_ms$p_val <= 0.05 & !melt_ms$count==0, "*", "") #given that all test had pval < 0.05 this simplyfies the code


    response_heatmap <- ggplot(data=melt_ms,
    aes(x=source0, y=source1, fill=Proportion))+
    geom_tile()+
    geom_text(aes(label = significance_code ), nudge_y = 0.2, size=5, color="black")+
    geom_text(aes(label = count),size=2)+
    scale_fill_distiller(palette = "Spectral", direction=-1,na.value = "white")+
    scale_x_discrete(position = "top") +
    labs(fill="Proportion")+
    theme_minimal()+
    theme(panel.grid = element_blank(),
        legend.position = c(0.7,0.3),
#      legend.position = "bottom", legend.direction = "horizontal",
      legend.title.align=0.5,
      legend.text = element_text(size=10),   # Reduce legend text size
        legend.title = element_text(size=10),  # Reduce legend title size
        legend.key.size = unit(0.5, "cm"),    # Reduce legend key size (scale)
        axis.title = element_blank(), 
        axis.text.x = element_text(angle=90, vjust = 0.5),
        axis.text.y = element_blank())
        response_heatmap
    response_heatmaps[[response_to_plot$variable_sufix[i]]]<-response_heatmap
}
#prepare tree to include in figure
#SNAQtree$node.label <- round(as.numeric(SNAQtree$node.label),2)*100
#SNAQtree$node.label[is.na(SNAQtree$node.label)]<- ""
SNAQtree_ingroup<- drop.tip(SNAQtree, "trichosperma")


#Plot tree vertical and horizontal
tree_plot<-ggtree(SNAQtree_ingroup,branch.length = "none",ladderize = F)+
    theme(plot.margin=margin(t=70))+geom_tiplab(size=3)+
    #geom_tiplab(size=3,align=TRUE, linesize=0.5, linetype="dotted",hjust = 0,offset=0.4)+
    xlim(c(0,10))



tree_plot_h<-ggtree(SNAQtree_ingroup, layout = "dendrogram", branch.length = "none", ladderize = F)
    #theme(plot.margin=margin(l=70))

tree_all <- tree_plot_h + labs(title = paste0(response_to_plot$title[1],"\n", response_to_plot$names[1] ) )+theme(plot.title = element_text(hjust = 0.5))
tree_f1f2 <- tree_plot_h + labs(title = paste0(response_to_plot$title[2],"\n", response_to_plot$names[2] ) )+theme(plot.title = element_text(hjust = 0.5))
tree_bx <- tree_plot_h + labs(title = paste0(response_to_plot$title[3],"\n", response_to_plot$names[3] ) )+theme(plot.title = element_text(hjust = 0.5))


#Plot pairwise hybridization matrix
hybrid_heatmaps_p<-ggarrange(
    ggarrange(ggplot()+theme_void(),tree_all,tree_f1f2,tree_bx , ncol=4,widths = c(0.20,0.26,0.26,0.26), labels=c("","A","B","C")),
    
    ggarrange(tree_plot,ggarrange(plotlist = response_heatmaps, ncol=3), widths = c(0.2,0.8)),
    nrow = 2, heights = c(0.2,0.8), align = "hv")

svg(paste0(fpath, "hybrid_heatmaps.svg" ), width=10, height = 5)
hybrid_heatmaps_p
dev.off()


#OR use:
add_topology_to_heatmap <- function(heatmap, tree_vertical=tree_plot, tree_horizontal=tree_plot_h){
 ggarrange(
    ggarrange(ggplot()+theme_void(), tree_horizontal, ncol=2,widths = c(0.20,0.8)),
    ggarrange(tree_vertical,heatmap, ncol=2, widths = c(0.2,0.8)),
    nrow = 2, heights = c(0.2,0.8), align = "hv")
}
# then
# hybrid_heatmaps<- list()
# hybrid_heatmaps[[1]] <- add_topology_to_heatmap(response_heatmaps[[1]])
# hybrid_heatmaps[[2]] <- add_topology_to_heatmap(response_heatmaps[[2]])
# hybrid_heatmaps[[3]] <- add_topology_to_heatmap(response_heatmaps[[3]])
# hybrid_heatmaps_p <- ggarrange(plotlist = hybrid_heatmaps, ncol=3, nrow=1, labels = LETTERS[1:3])


#Plot genetic distance matrix

tree_fst <- tree_plot_h + labs(title = paste0("Genetic differentiation" ,"\n","(FST [Fixation Index])"))+ theme(plot.title = element_text(hjust = 0.5))
tree_phy <- tree_plot_h + labs(title = paste0("Phylogenetic distance","\n","(under GTRGAMMA+I)"))+ theme(plot.title = element_text(hjust = 0.5))
tree_TCPD <- tree_plot_h + labs(title = paste0("Tree/Network-based Coalescent","\n","Phylogenetic Distance"))+ theme(plot.title = element_text(hjust = 0.5))


gendist_heatmaps_p<- ggarrange(
    ggarrange(ggplot()+theme_void(),tree_fst,tree_phy,tree_TCPD, ncol=4,widths = c(0.1,0.3,0.3,0.3), labels=c("","A","B","C")),
    ggarrange(tree_plot,
                fixeff_heatmaps[[1]]+labs(fill="FST"), 
                fixeff_heatmaps[[2]]+labs(fill="Substitutions/Site"),
                fixeff_heatmaps[[3]]+labs(fill="TCPD"),
                ncol=4, widths = c(0.1,0.3,0.3,0.3)),
    nrow = 2, heights = c(0.1,0.3), align = "hv")

svg(paste0(fpath, "gendist_heatmaps.svg" ), width=10, height = 5)
gendist_heatmaps_p
dev.off()


#OR use
# gendist_heatmaps<- list()
# gendist_heatmaps[[1]] <- add_topology_to_heatmap(fixeff_heatmaps[[1]])
# gendist_heatmaps[[2]] <- add_topology_to_heatmap(fixeff_heatmaps[[2]])
# gendist_heatmaps_p <- ggarrange(plotlist = gendist_heatmaps, ncol=2, nrow=1, labels = LETTERS[1:2])

#Plot Geographic-altitudinal distance matrix
db_spa <- read.table(paste0(figures, "Appendix_1_Specimen_table_min80.txt"), header = TRUE, sep="\t")
db_spa <- db_spa[db_spa$NGSAdmixture.category == "pure" & db_spa$Inferred.hybrid.generation =="Pure",]
enviro_data<- read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_Environmental_data_30s.csv", header = TRUE)
db_spa$ElevationDisplay<-enviro_data$ElevationDisplay[match(db_spa$Specimen.Number, enviro_data$Project_ID)]
db_spa$g1 <- factor(db_spa$g1, levels = rev(SNAQtree_ingroup$tip.label))

elevation_distr <- ggplot( db_spa)+
    geom_density(aes(x=ElevationDisplay, fill=g1,y=after_stat(count)*100), alpha=0.7)+
    geom_histogram(aes(x=ElevationDisplay, fill=g1),color="black", alpha=0.7, bins=100)+
    scale_fill_manual(values= species_colors)+
    ylab("Count/Density")+xlab("Elevation (m)")+#labs(fill="Species")+
    #geom_vline(xintercept = c(2000, 3000), linetype=2, alpha=0.6, color="blue")+
    facet_grid(vars(g1), scales = "free_y")+
    theme_classic()+ #theme(legend.position = "bottom")
    theme(
        legend.position = "none",  # Remove legend
    #   strip.text = element_text(color = "white", face = "bold", size = 12), # Label text color
    #   strip.background = element_rect(fill = c("red", "blue")) # Background fill
    )

tree_geo <- tree_plot_h + labs(title = paste0("Mean geographic distance"))+ theme(plot.title = element_text(hjust = 0.5))
tree_alt <- tree_plot_h + labs(title = paste0("Altitudinal distribution dissimilarity"))+ theme(plot.title = element_text(hjust = 0.5))

geo_heatmaps<- ggarrange(
    ggarrange(ggplot()+theme_void(),tree_geo,tree_alt , ncol=3,widths = c(0.20,0.4,0.4), labels=c("","A","B")),
    ggarrange(tree_plot,fixeff_heatmaps[[3]]+labs(fill="Kilometers (Km)"), fixeff_heatmaps[[4]]+labs(fill="Kolmogorov-Smirnov\ndistance (KSD)"),ncol=3, widths = c(0.2,0.4,0.4)),
    nrow = 2, heights = c(0.2,0.8), align = "hv")

# geo_heatmaps<- list()
# geo_heatmaps[[1]] <- add_topology_to_heatmap(fixeff_heatmaps[[3]])
# geo_heatmaps[[2]] <- add_topology_to_heatmap(fixeff_heatmaps[[4]])
# geo_heatmaps[[3]] <- elevation_distr

geo_heatmaps_p <- ggarrange(geo_heatmaps, elevation_distr, ncol=2, nrow=1,widths = c(0.66,0.33), labels=c("","C"))


svg(paste0(fpath, "geo_alt_dist_heatmaps.svg" ), width=20, height = 8)
geo_heatmaps_p
dev.off()



sink(file=paste0(fpath, "hybrid_pairs_report.txt"))
print("Species pairs forming hybrids (ALL):")
(nrow(df_lm)-sum(df_lm$estimate_proportion_all == 0))/2
print("Number of other species with each species hybridize:")
report_hybridization$`All hybrids`
print("summary of this")
summary(report_hybridization$`All hybrids`)
print("\n-----------------\n")

print("Species pairs forming hybrids (BX):")
(nrow(df_lm)-sum(df_lm$estimate_proportion_BX == 0))/2
print("Number of other species with each species hybridize:")
report_hybridization$`Backcross hybrids`
print("summary of this")
summary(report_hybridization$`Backcross hybrids`)
print("\n-----------------\n")

print("Species pairs forming hybrids (F1 or F2):")
(nrow(df_lm)-sum(df_lm$estimate_proportion_F12 == 0))/2
print("Number of other species with each species hybridize:")
report_hybridization$`1st or 2nd generation hybrids`
print("summary of this")
summary(report_hybridization$`1st or 2nd generation hybrids`)
print("\n-----------------\n")
sink()



df_lm$count_all<-paste0(df_lm$count_F12, ":", df_lm$count_BX)

# Make a plot for poster summary

i<-1
    hybrid_variables <- names(df_lm)[grep(response_to_plot$variable_sufix[i],names(df_lm))]
    # First, ensure you have unique pairs (remove duplicates if needed)
    df_unique <- unique(df_lm[, c("source0", "source1", hybrid_variables)])
    melt_vars<-list()
    for(j in seq_along(hybrid_variables)){    
        # initialize matrix(use template)
        m<- matrix(0, nrow = 10, ncol=10, dimnames = list(SNAQtree$tip.label[-1],SNAQtree$tip.label[-1]))
        # Fill the lower triangle
        m[cbind(df_unique$source0, df_unique$source1)] <- df_unique[,hybrid_variables[j]]
        # Fill the upper triangle with NA (make symmetric)
        m[cbind(df_unique$source1, df_unique$source0)] <- df_unique[,hybrid_variables[j]]
        #order matrix as in tree
        m <- m[SNAQtree$tip.label[-1],SNAQtree$tip.label[-1]]
  #      #save the matrices, set diagonal to 0 (this will be used to explore corr between vars) 
 #       diag(m) <- 0
#        fixeff_matrices[[fixeff_to_plot$variable[i]]]<- m
        #keep lower tri and NA diagonal
        report_hybridization[[response_to_plot$title[i]]]<-colSums(!m==0, na.rm = T)
        diag(m) <- NA
        melt_vars[[j]] <- melt(m, value.name = hybrid_variables[j])
    }
    melt_ms<-merge(merge(melt_vars[[1]], melt_vars[[2]],by=c("Var1","Var2")), melt_vars[[3]],by=c("Var1","Var2"))
    names(melt_ms)<- c("source0", "source1", "Proportion","p_val", "count")
    melt_ms$significance_code <- ifelse(melt_ms$p_val <= 0.05 & !melt_ms$count==0, "*", "") #given that all test had pval < 0.05 this simplyfies the code




    reduced_response_heatmap <- ggplot(data=melt_ms,
    aes(x=source0, y=source1, fill=Proportion))+
    geom_tile()+
#   geom_text(aes(label = significance_code ), nudge_y = 0.2, size=5, color="black")+
    geom_text(aes(label = count),size=5)+
    scale_fill_distiller(palette = "Spectral", direction=-1,na.value = "white")+
    scale_x_discrete(position = "top") +
    labs(fill="All hybrid proportions", 
    #title = "Hybrids between all species pairs",
    caption = "Numbers = Early generation (F1 or F2) : Backcross")+
    theme_minimal()+
    theme(panel.grid = element_blank(),
      legend.position = "bottom", legend.direction = "horizontal",
      #legend.title.align=0.5,
      text = element_text(size=20),   # Reduce legend text size
     #   legend.title = element_text(size=20),  # Reduce legend title size
     #   legend.key.size = unit(0.5, "cm"),    # Reduce legend key size (scale)
        axis.title = element_blank(), 
        axis.text.x = element_text(angle=45),
        axis.text.y = element_text(angle=45),
        plot.title = element_text(hjust = 0.5),
        plot.caption = element_text(hjust = 0.5))


svg(paste0(figures,"presentation/allhybrid_heatmap.svg"))
reduced_response_heatmap
dev.off()

df_lm[df_lm$source1 == "reticulata" & df_lm$source0 == "ovata",]
