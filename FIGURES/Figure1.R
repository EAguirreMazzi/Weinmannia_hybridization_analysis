



rm(list= ls())
library(ggplot2)
library(ggpubr)
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")

#structure plot K=12
load(file = paste0(figures,"FIGURE_1A_min80.Rdata"))
structure_horiz <- structure_horiz + labs( subtitle = paste0("      *= Putative hybrids","      ","K = 10"))
structure_horiz$layers[[4]]$mapping$y <- structure_horiz$layers[[4]]$mapping$y+0.02


structure_verti <- structure_verti + labs(caption = "*= putative hybrids" , subtitle = "K = 10")
structure_verti$layers[[4]]$mapping$x <- structure_verti$layers[[4]]$mapping$x+0.02

#pcoa get the first plot of each analysis and rename
load(file = paste0(figures, "pcoa_plots_all_min80.Rdata"))
pcoa_all <-pcoa_plots[[1]]
load(file = paste0(figures, "pcoa_plots_groupA_min80.Rdata"))
pcoa_gA <-pcoa_plots[[1]]
load(file = paste0(figures, "pcoa_plots_groupB_min80.Rdata"))
pcoa_gB <-pcoa_plots[[1]]

# change point size and so on (also could run the plots again in original script but its 
# 4 scripts!, not practical) 


for(plot_i in c("pcoa_all", "pcoa_gA","pcoa_gB")){
modified_plot <- get(plot_i)
#add line to convex-hulls
#modified_plot$layers[[3]]$aes_params$linetype <- "dashed"
#modified_plot$layers[[3]]$aes_params$linewidth <- 10
#for non-hibrid points
modified_plot$layers[[4]]$aes_params$size <- 0.4
modified_plot$layers[[4]]$aes_params$shape <- 20
modified_plot$layers[[4]]$aes_params$alpha <- 0.7
#for hibrid points
modified_plot$layers[[5]]$aes_params$size <- 0.4
#modified_plot$layers[[5]]$aes_params$shape <- 8
modified_plot$layers[[5]]$aes_params$alpha <- 0.75
#for species labels
modified_plot$layers[[6]]$aes_params$size <- 4 #text
#modify other parameters
modified_plot <- modified_plot +
 theme(axis.title = element_text(size = 10),axis.text = element_text(size = 6), text = element_text(size=20))
assign(plot_i, modified_plot)
}


#MAKE legend for figure2
group_species$dummy_x <- 1:15
group_species$dummy_y <- 1:15
group_species$Admixture_category <- c(rep("Pure",10),rep("Putative hybrid", 5))
legend_dummy<- ggplot(group_species[1:11,])+
    geom_bar(aes(y=dummy_y, fill=species))+
    geom_point(aes(x=dummy_x, y=dummy_y, shape=Admixture_category))+
    scale_fill_manual(values = setNames(group_species$color[1:11],gsub("hybrid","Putative hybrid", group_species$species[1:11])))+
    scale_shape_manual(values = setNames(c(20, 3), c("Pure", "Putative hybrid")) )+
    theme(legend.position = "bottom")

legend_grob<-get_legend(legend_dummy)



PCA2x2<-ggarrange(pcoa_all, pcoa_gA, pcoa_gB, nrow = 1, ncol=3, labels = c("AB","C","D"), font.label = list(size=8))
#PCA2x2<-ggarrange(PCA2x2, legend_grob, widths = c(1.8, 0.2), legend.grob = legend_grob)


#vert<- ggarrange(structure_verti, PCA2x2, ncol = 2, widths = c(0.5, 2.5))
horiz<- ggarrange(structure_facet, PCA2x2, nrow = 2, heights = c(0.4, 0.6),
legend.grob = legend_grob, legend = "bottom")

svg(paste0(figures, "Figure_2.svg"), width = 9, height = 6 )
horiz
dev.off()




figs<-"2_hybridization/central_andes/v6/FIGURES/presentation/"
#make animated plot for presentations
pcoa_all1<-pcoa_all;pcoa_all1$layers[5]<-NULL
pcoa_gA1<-pcoa_gA;pcoa_gA1$layers[5]<-NULL
pcoa_gB1<-pcoa_gB;pcoa_gB1$layers[5]<-NULL

svg(paste0(figs,"PCoA_1.svg"), width = 7,height = 4.5)
ggarrange(pcoa_all1,ggarrange(pcoa_gA1,pcoa_gB1,nrow = 2), ncol = 2, nrow=1, widths = c(1,0.5))
dev.off()

svg(paste0(figs,"PCoA_2.svg"), width = 7,height = 4.5)
ggarrange(pcoa_all,ggarrange(pcoa_gA,pcoa_gB,nrow = 2), ncol = 2, nrow=1, widths = c(1,0.5))
dev.off()



