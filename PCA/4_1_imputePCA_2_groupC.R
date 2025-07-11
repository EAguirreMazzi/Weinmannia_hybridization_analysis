rm(list = ls())
library(ggplot2)
library(missMDA)
library(ggpubr)
library(adegenet)
library(dartR)
# Function to compute convex hull for each species
compute_hull <- function(df, name_axis1="", name_axis2="") {
  df[chull(df[[name_axis1]], df[[name_axis2]]), ]  # Get convex hull points
}
#load db and color pallete
source("2_hybridization/central_andes/scripts/common_info.R")
#set file system
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
prefix<- "WCA470"
fpath<- paste(wd,"/PCA/",prefix, sep="")

#load genetic data
glR<-gl.read.vcf(path_to_usnps_vcf)
glR<-gl.compliance.check(glR)
#this filter was not applied glR<-gl.filter.callrate(glR, threshold = 0.4, mono.rm = TRUE, recalc = TRUE)

## do the analysis for some of the groups
#GROUP C
gC <-c("ovata", "subsessiliflora")
species_all <- gC
gC_pure <- db$Sequence_ID[db$admix_category == "pure" & db$g1 %in% gC]
gC_hybrids <- db$Sequence_ID[db$admix_category == "hybrid" & db$g1 %in% gC & db$g2 %in% gC]
gl_gC<- gl.keep.ind(glR, ind.list = c(gC_pure, gC_hybrids),recalc = TRUE, mono.rm = TRUE)
genind_gC <- gl2gi(gl_gC)
#get the species for seqs
species_gC <- db$g1[db$Sequence_ID %in% indNames(genind_gC)]
cat_gC <- db$admix_category[db$Sequence_ID %in% indNames(genind_gC)]
ind_gC <- db$Sequence_ID[db$Sequence_ID %in% indNames(genind_gC)] # to chyeck order of species
species_gC[cat_gC == "hybrid"] <- "hybrid"
ind_gC == indNames(genind_gC)
genind_gC$pop <- as.factor(species_gC)
#impute data using missMDA
allelic_data_gC<-tab(genind_gC,freq=TRUE, NA.method="asis")
(maf_cutoff_gC <- dim(allelic_data_gC)[1]*0.6) # filter alleles that are not present in at least 40% (100-60) of individuals
#OR use quantile(colSums(is.na(allelic_data)), prob=1/2)) #filter all alleles that have more that are below the 0.10 quantile in presence(numbre of indi)
hist(colSums(is.na(allelic_data_gC))); abline(v=maf_cutoff_gC) # Count infinite values
boxplot(colSums(is.na(allelic_data_gC)))
alleles_to_drop_gC<-which(colSums(is.na(allelic_data_gC))>= maf_cutoff_gC ) 
allelic_data_gC<- allelic_data_gC[,-alleles_to_drop_gC]
hist(colSums(is.na(allelic_data_gC))); abline(v=maf_cutoff_gC) # Count infinite values
loci_kept_gC <-unique(unlist(lapply(colnames(allelic_data_gC), function(x){return(strsplit(x, split=":")[[1]][1])})))
(length(loci_kept_gC))
dim(allelic_data_gC)
#we need to remove columns (loci) that have only one value and NA because imputePCA needs all continuous variables
values<-apply(allelic_data_gC, MARGIN = 2, unique)
values[names(values)[unlist(lapply(values, function(x){length(x)==2}))]]
loci_to_drop<- names(values)[unlist(lapply(values, function(x){length(x)==2}))]
allelic_data_gC <- allelic_data_gC[,!colnames(allelic_data_gC) %in% loci_to_drop]
#start_time<-Sys.time()
#npc<- estim_ncpPCA(allelic_data_gC, scale = TRUE) # Four was selected as well
#end_time_npc<-Sys.time()
#resPC_gC<- imputePCA(allelic_data_gC, ncp=npc$ncp,scale = TRUE, row.w = ifelse(species_gC=="hybrid",0.001, 1))
#save(resPC_gC, file=paste0(fpath,"imputePCA_allelic_data_groupC.R"))
load(file = paste0(fpath,"imputePCA_allelic_data_groupB.R"))
#subset color pallete/species guide:
group_species<-group_species[group_species$species %in% c(gC, "hybrid"),]
resPC<-resPC_gC
#PCA

pca_all <- dudi.pca(resPC$completeObs, center=T, scale=T, nf = 5, scannf = FALSE)
pca_axis<- pca_all$li
pca_axis$Sequence_ID <- rownames(pca_axis)
pca_axis$Sequence_ID == gl_gC$ind.names
pca_axis$species <- genind_gC$pop
variance_explained<-pca_all$eig/sum(pca_all$eig)*100
##
# Compute convex hulls for all species
hull_pca<-list()
axis_pairs<- matrix(paste0("Axis", combn(1:5,2)), nrow = 2, ncol=10)
for(i in 1:ncol(combn(1:5,2))){
  hull_pca[[paste(axis_pairs[,i], collapse = "_")]] <-pca_axis[!pca_axis$species=="hybrid",] %>%
  group_by(species) %>%
  group_split() %>%
  lapply(compute_hull, name_axis1=axis_pairs[1,i], name_axis2=axis_pairs[2,i]) %>%
  bind_rows()
}
# Define hybrid and non-hybrid separately for plotting
hybrid_data <- pca_axis %>% filter(species == "hybrid")
non_hybrid_data <- pca_axis %>% filter(species != "hybrid")
#mean axis for each species to add text
meanAxis_species <-aggregate(non_hybrid_data[c("Axis1","Axis2", "Axis3","Axis4", "Axis5")], by=list(species=non_hybrid_data$species), FUN=mean)
# Plot PCA with species-specific convex hulls
pca_plots<- list()
for(i in 1:ncol(combn(1:5,2))){
pca_plots[[paste(axis_pairs[,i], collapse = "_")]] <- ggplot() +
  geom_hline(yintercept = 0, linetype="dashed")+geom_vline(xintercept = 0,linetype="dashed")+
  geom_polygon(data = hull_pca[[paste(axis_pairs[,i], collapse = "_")]], aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], fill = "species"), alpha = 0.2) +  # Shaded polygons
  geom_point(data=non_hybrid_data,aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], color = "species"), shape = 1, size = 3) +
  geom_point(data=hybrid_data,aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], color = "species"), shape = 3, size = 3, alpha = 0.6) + 
  scale_color_manual(values = species_colors[is.element(names(species_colors), unique(species_all))]) + 
  scale_fill_manual(values = species_colors[is.element(names(species_colors), unique(species_all))]) +  # Match fill colors
  xlab(paste0(axis_pairs[1,i]," (",round(variance_explained[combn(1:5,2)[1,i]],2),"%)"))+
  ylab(paste0(axis_pairs[2,i]," (",round(variance_explained[combn(1:5,2)[2,i]],2),"%)"))+
  geom_text(data= meanAxis_species, aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], color = "species", label="species"),size = 3, fontface = "bold")+
  theme_bw()+
  theme(legend.position="none")
}
svg(paste0(fpath, "/pca_groupC_axis.svg"), width = 7*2, height = 7*5)
  ggarrange(plotlist = pca_plots, nrow = 5, ncol=2)
dev.off()


#lets give it a shot with pcoa
d<-dist(resPC$completeObs)
pcoa_full <- gl.pcoa(d)
pcoa_axis<- data.frame(pcoa_full$scores)
sum(rownames(pcoa_axis) == indNames(genind_gC))
pcoa_axis$species <- genind_gC$pop
pcoa_axis$Sequence_ID <- rownames(pcoa_axis)
variance_explained<-(pcoa_full$eig/sum(pcoa_full$eig))*100

str(pcoa_axis)
# Function to compute convex hull for each species
hull_pcoa<-list()
axis_pairs<- matrix(paste0("Axis.", combn(1:5,2)), nrow = 2, ncol=10)
for(i in 1:ncol(combn(1:5,2))){
  hull_pcoa[[paste(axis_pairs[,i], collapse = "_")]] <-pcoa_axis[!pcoa_axis$species=="hybrid",] %>%
  group_by(species) %>%
  group_split() %>%
  lapply(compute_hull, name_axis1=axis_pairs[1,i], name_axis2=axis_pairs[2,i]) %>%
  bind_rows()
}
# Define hybrid and non-hybrid separately for plotting
hybrid_data <- pcoa_axis %>% filter(species == "hybrid")
non_hybrid_data <- pcoa_axis %>% filter(species != "hybrid")
#mean axis for each species to add text
meanAxis_species <-aggregate(non_hybrid_data[paste0("Axis.",1:5)], by=list(species=non_hybrid_data$species), FUN=mean)
# Plot PCoA with species-specific convex hulls
pcoa_plots<- list()
for(i in 1:ncol(combn(1:5,2))){
pcoa_plots[[paste(axis_pairs[,i], collapse = "_")]] <- ggplot() +
  geom_hline(yintercept = 0, linetype="dashed")+geom_vline(xintercept = 0,linetype="dashed")+
  geom_polygon(data = hull_pcoa[[paste(axis_pairs[,i], collapse = "_")]], aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], fill = "species"), alpha = 0.2) +  # Shaded polygons
  geom_point(data=non_hybrid_data,aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], color = "species"), shape = 1, size = 3) +
  geom_point(data=hybrid_data,aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], color = "species"), shape = 3, size = 3, alpha = 0.6) + 
  scale_color_manual(values = species_colors[is.element(names(species_colors), unique(species_all))]) + 
  scale_fill_manual(values = species_colors[is.element(names(species_colors), unique(species_all))]) +  # Match fill colors
  xlab(paste0(axis_pairs[1,i]," (",round(variance_explained[combn(1:5,2)[1,i]],2),"%)"))+
  ylab(paste0(axis_pairs[2,i]," (",round(variance_explained[combn(1:5,2)[2,i]],2),"%)"))+
  geom_text(data= meanAxis_species, aes_string(x = axis_pairs[1,i], y = axis_pairs[2,i], color = "species", label="species"),size = 3, fontface = "bold")+
  theme_bw()+
  theme(legend.position="none")
}
svg(paste0(fpath, "/pcoa_groupC_axis.svg"), width = 7*2, height = 7*5)
  ggarrange(plotlist = pcoa_plots, nrow = 5, ncol=2)
dev.off()

save(pcoa_plots, file = paste0(figures, "pcoa_plots_groupC.Rdata"))
