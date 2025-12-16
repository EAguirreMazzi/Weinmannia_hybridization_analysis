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
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")

#set file system
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
prefix<- "WCA470"
fpath<- paste(wd,"/PCA/",prefix, sep="")


#load genetic data
glR<-gl.read.vcf(path_to_usnps_vcf)
glR<-gl.compliance.check(glR)
#this filter was not applied glR<-gl.filter.callrate(glR, threshold = 0.4, mono.rm = TRUE, recalc = TRUE)
genind <- gl2gi(glR)

#get the species for seqs
species_all <- db$g1[db$Sequence_ID %in% indNames(genind)]
species_all[!db$admix_category == "pure"] <- "hybrid"
#assign species to pop in the genind object
db$Sequence_ID[db$Sequence_ID %in% indNames(genind)] == indNames(genind)
genind$pop <- as.factor(species_all)
#impute data using missMDA
allelic_data<-tab(genind,freq=TRUE, NA.method="asis")
(maf_cutoff <- dim(allelic_data)[1]*0.5) # filter alleles that are not present in at least 50% of individuals
#OR use quantile(colSums(is.na(allelic_data)), prob=1/2)) #filter all alleles that have more that are below the 0.10 quantile in presence(numbre of indi)
hist(colSums(is.na(allelic_data))); abline(v=maf_cutoff) # Count infinite values
boxplot(colSums(is.na(allelic_data)))
alleles_to_drop<-which(colSums(is.na(allelic_data))>= maf_cutoff ) 
allelic_data<- allelic_data[,-alleles_to_drop]
hist(colSums(is.na(allelic_data))); abline(v=maf_cutoff) # Count infinite values
loci_kept <-unique(unlist(lapply(colnames(allelic_data), function(x){return(strsplit(x, split=":")[[1]][1])})))
(length(loci_kept))
dim(allelic_data)
#start_time<-Sys.time()
#npc<- estim_ncpPCA(allelic_data, scale = TRUE) # Five was selected
#end_time_npc<-Sys.time()
#resPC<- imputePCA(allelic_data, ncp=5, scale = TRUE, row.w = ifelse(species_all=="hybrid",0.001, 1))
#save(resPC,npc, file = paste0(fpath,"imputePCA_allelic_data_min80.R"))

load(file = paste0(fpath,"imputePCA_allelic_data_min80.R"))

#Do the PCA and plot it
pca_all <- dudi.pca(resPC$completeObs, center=T, scale=T, nf = 5, scannf = FALSE)
pca_axis<- pca_all$li


pca_axis$species <- factor(species_all, levels = group_species$species[1:11])
pca_axis$Sequence_ID <- rownames(pca_axis)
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
svg(paste0(fpath, "/pca_all_axis_min80.svg"), width = 7*2, height = 7*5)
ggarrange(plotlist = pca_plots, nrow = 5, ncol=2)
dev.off()



#lets give it a shot with pcoa
d<-dist(resPC$completeObs)
pcoa_full <- gl.pcoa(d)
pcoa_axis<- data.frame(pcoa_full$scores)
sum(rownames(pcoa_axis) == db$Sequence_ID)
pcoa_axis$species <- factor(species_all, levels = unique(species_all))
pcoa_axis$Sequence_ID <- rownames(pcoa_axis)
variance_explained<-(pcoa_full$eig/sum(pcoa_full$eig))*100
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
species_colors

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
svg(paste0(fpath, "/pcoa_all_axis_min80.svg"), width = 7*2, height = 7*5)
ggarrange(plotlist = pcoa_plots, nrow = 5, ncol=2)
dev.off()

save(pcoa_plots, file = paste0(figures, "pcoa_plots_All_min80.Rdata"))
