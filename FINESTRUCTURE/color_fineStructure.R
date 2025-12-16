rm(list=ls())
library(ape)

NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
source("2_hybridization/central_andes/scripts/Phylogenomics/phylogeny/make_figtree_nexus_with_colors.R")

#
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/FINESTRUCTURE/"
fpath<- wd
list.files(fpath)
#
db$species <- db$g1 
db$species[db$admix_category=="hybrid"]<- "hybrid"

finestr<-read.tree(paste0(fpath,"finestructure_finestructure_tree.nw"))
write.figtree.nexus(tree=finestr,
    tip_labels= finestr$tip.label,
    colors= species_colors[match(db$species[match(finestr$tip.label, db$Sequence_ID)], names(species_colors))],
    outfile = paste0(fpath,"finestr.enex") )
#
#rename tips before plotting
index<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", header = T, sep="\t")
index<- index[match(finestr$tip.label,index$Sequence_ID),]
index$Sequence_ID == finestr$tip.label
finestr$tip.label<- index$index

#load matrix and also rename so it matches with tree

matrix_pure <- read.table(paste0(fpath,"finestructure_radpainter_matrix.txt"))
index$Sequence_ID[match(colnames(matrix_pure), index$Sequence_ID)] ==colnames(matrix_pure)

matrix_pure$rownames<-colnames(matrix_pure)<-index$index[match(colnames(matrix_pure), index$Sequence_ID)]


matrix_pure_long<-reshape2::melt(matrix_pure)
matrix_pure_long$rownames <- factor(matrix_pure_long$rownames, levels=(finestr$tip.label))
matrix_pure_long$variable <- factor(matrix_pure_long$variable, levels=(finestr$tip.label))
#add species
col_sp<-index$species[match(matrix_pure_long$variable, index$index)]
row_sp<-index$species[match(matrix_pure_long$rownames, index$index)]
matrix_pure_long$value[matrix_pure_long$rownames==matrix_pure_long$variable]<-NA


summary(matrix_pure_long$value)
boxplot(matrix_pure_long$value)

matrix_pure_long$value_capped<- ifelse(matrix_pure_long$value>30, 30,matrix_pure_long$value)
#matrix_pure_long$value_capped<- ifelse(matrix_pure_long$value_capped<15, 15,matrix_pure_long$value_capped)
matrix_pure_long$gt30lt62<- ifelse(matrix_pure_long$value>30, "*","")


#
finestr$node.label <- round(as.numeric(finestr$node.label)*100)
finestr$node.label[is.na(finestr$node.label)]<-""

library(ggtree)
library(ggplot2)
library(ggpubr)

#FOR HMap make custom pallete(capped like) so i dont need to use capped values
# Define a palette that blends Spectral (0–30) with Blues (30–62)
spectral_colors <- rev(RColorBrewer::brewer.pal(11, "Spectral"))  # reversed to go from red to blue
greys_colors <- RColorBrewer::brewer.pal(9, "Greys")[6:9]
custom_palette <- colorRampPalette(c(spectral_colors, greys_colors))(100)

species_colors <- aggregate(group_species$color, by=list(group_species$species), unique)
species_colors <- setNames(species_colors$x, species_colors$Group.1)


#plot trees an HM


tree<-ggtree(finestr,ladderize = FALSE)+
geom_nodelab(vjust=-0.5, hjust=1.5, size=1)+
geom_tiplab(color=index$color, size=0.8)+
 theme(axis.text.y = element_blank(),  # Hide y-axis ticks on the tree plot
        axis.title.y = element_blank(),  # Hide y-axis title on the tree plot
        plot.margin = margin(0, 0, 16, 0))


heatmap<- ggplot(data=matrix_pure_long,
    aes(x=rownames, y=variable, fill=value))+
    geom_tile()+
    #geom_point(aes(x=rownames, y=-1, color=row_sp),shape=15,size=1)+
    #geom_point(aes(y=variable, x=-1, color=col_sp),shape=15, size=1)+
    #scale_color_manual(values = species_colors)+
    
    scale_fill_gradientn(colours = custom_palette,na.value="white",
    values = scales::rescale(c(min(matrix_pure_long$value, na.rm = T), 17, max(matrix_pure_long$value, na.rm = T))),  # 0 maps to start of Spectral, 30 transitions to Blues, 62 is end
    limits = c(min(matrix_pure_long$value, na.rm = T), max(matrix_pure_long$value, na.rm = T)))+
    #scale_x_discrete(position = "top") +
    xlab("")+ylab("")+
    labs(fill="Co-ancestry")+
    theme_minimal()+
    theme(axis.text = element_blank(),
    axis.ticks = element_line(color = index$color ),axis.ticks.length = unit(0.5,"cm"),
    plot.margin = margin(0, 0, 0, 0))
heatmap



library(patchwork)

# Combine plots side by side
combined_plot <- tree + heatmap + 
  plot_layout(widths = c(1, 2))  # Adjust widths (tree:heatmap ratio)

# Save or display
print(combined_plot)
# ggsave("combined_plot.png", combined_plot, width = 10, height = 8, dpi = 300)
#combined_plot <- ggarrange(tree, heatmap, ncol = 2, widths = c(0.25, 0.75), align = "v")

svg(paste0(fpath, "FINERAD_noHybrids.svg"), width = 10)
combined_plot
dev.off()




png(paste0(fpath, "FINERAD_noHybrids.png"), width = 10, height = 7, units="in", res=300)
combined_plot
dev.off()
colnames(matrix_pure)

