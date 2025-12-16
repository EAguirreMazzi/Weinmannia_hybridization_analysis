
library(ggplot2)
library(reshape2)
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")

prefix<-"WCA470_min80"
dataset<-"minInd235"#c("minInd0","minInd140","minInd210")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/"
#fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
fpath<- paste(wd,prefix,"/", sep = "") 
bestreps <- read.table(paste0(fpath, "best_reps_list.txt"), header=T)
pop<-colnames(read.table(paste(wd,prefix,"/",prefix,".BEAGLE.PL", sep = ""), header = T))[-(1:3)]
pop<- pop[seq(1, length(pop), 3)]

i<-10

qmatrix <- read.table(bestreps$path[i]); colnames(qmatrix)<- paste0("group", 1:i); rownames(qmatrix) <- pop
order<-hclust(dist(as.matrix(qmatrix)))$order
qmatrix <- cbind(Sequence_ID=pop, qmatrix)
qmat_long <- melt(qmatrix, value.name = "probability",variable.name="group")
qmat_long$Sequence_ID<-  factor(qmat_long$Sequence_ID, levels= qmat_long$Sequence_ID[order]) 

library(ggplot2)
#replace the group names by the identified species_group
for(g in i:1){
qmat_long$group <- gsub(paste0("group",g), group_species$species[group_species$group==paste0("group",g)],qmat_long$group)
}
#now lets use our species for plots

qmat_long$admix_category<-db$admix_category[match(qmat_long$Sequence_ID, db$Sequence_ID)]
species_colors<- setNames(group_species$color[1:10],group_species$species[1:10])
structure_horiz <- ggplot(qmat_long, aes(fill = group, y = probability, x = Sequence_ID)) +
     geom_bar(position = "fill", stat = "identity") +
     scale_fill_manual(values = species_colors) +
     geom_hline(aes(yintercept = 0.795), linetype="dashed",linewidth=0.4) +
     geom_hline(aes(yintercept = (1 - 0.795)), linetype="dashed",linewidth=0.4) +
     geom_point(aes(x=Sequence_ID, y= 1, shape=admix_category), size=1, color="black")+
     scale_shape_manual(values=setNames(c(42, 42), c("hybrid", "exclude")))+

#unique(qmat_long$admix_category)
    #labs(caption = paste0("Likelihood = ", round(bestreps$likelihood[i])))+
    theme_void() +
    
    theme(axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          legend.position = "none")


#lets try vertical 
structure_verti <- ggplot(qmat_long, aes(fill = group, x = probability, y = Sequence_ID)) +
     geom_bar(position = "fill", stat = "identity") +
     scale_fill_manual(values = species_colors) +
     geom_vline(aes(xintercept = 0.795), linetype="dashed", linewidth=0.1) +
     geom_vline(aes(xintercept = (1 - 0.795)), linetype="dashed", linewidth=0.1) +
     geom_point(aes(y=Sequence_ID, x= 1, shape=admix_category), size=1, color="black")+
     scale_shape_manual(values=setNames(c(42, 42), c("hybrid", "exclude")))+

#unique(qmat_long$admix_category)
    #labs(caption = paste0("Likelihood = ", round(bestreps$likelihood[i])))+
    theme_void() +
    
    theme(axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          legend.position = "none")
structure_verti 

#svg(paste0(figures,"FIGURE_1A.svg"), height = 3.5 ,width = 21)






#rename admix cats
qmat_long$admix_category <- ifelse(qmat_long$admix_category == "pure","Non-admixed",
ifelse(qmat_long$admix_category == "hybrid","Two-way hybrids","Complex\nadmixture"))

qmat_long$admix_category <- factor(qmat_long$admix_category, levels =c("Non-admixed","Two-way hybrids","Complex\nadmixture"))

structure_facet <- ggplot(qmat_long, aes(fill = group, y = probability, x = Sequence_ID)) +
     geom_bar(position = "fill", stat = "identity") +
     scale_fill_manual(values = species_colors) +
     geom_hline(aes(yintercept = 0.8), linetype="dashed",linewidth=0.4) +
     geom_hline(aes(yintercept = (1 - 0.8)), linetype="dashed",linewidth=0.4) +
    #facet_grid(cols= vars(admix_category), scales="free_y", space="free_y")+
    facet_wrap(~ admix_category, scales = "free_x", nrow = 1) +
#unique(qmat_long$admix_category)
    #labs(caption = paste0("Likelihood = ", round(bestreps$likelihood[i])))+
    theme_void() +
    
    theme(axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          legend.position = "none")



figs<-"2_hybridization/central_andes/v6/FIGURES/presentation/"
svg(paste0(figs,"faceted_structure.svg"), width = 14, height = 4)
structure_facet
dev.off()






qmat_long$admix_category


###
structure_facet <- ggplot(qmat_long, aes(fill = group, y = probability, 
                       x = interaction(Sequence_ID, admix_category))) +
     geom_bar(position = "fill", stat = "identity", width = 1) +
     scale_fill_manual(values = species_colors) +
     geom_hline(aes(yintercept = 0.8), linetype="dashed", linewidth=0.4) +
     geom_hline(aes(yintercept = (1 - 0.8)), linetype="dashed", linewidth=0.4) +
     facet_grid(cols = vars(admix_category), scales = "free_x", space = "free_x") +
     theme_void() +
     theme(axis.text.x = element_blank(),
           axis.text.y = element_blank(),
           axis.title.x = element_blank(),
           axis.title.y = element_blank(),
           legend.position = "none")



save(structure_horiz, structure_verti, structure_facet, file = paste0(figures,"FIGURE_1A_min80.Rdata"))

