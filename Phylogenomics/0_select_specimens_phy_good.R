
rm(list = ls())
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")


prefix<- "phylo_v6"
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/"
#fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
fpath<- paste(wd, sep = "") 
#dir.create(fpath)
##
appendix1<-read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/FIGURES/Appendix_1_Specimen_table_min80.txt",header = TRUE, sep="\t")
names(appendix1)
#SELECT SAMPLE FOR PHYLOGENOMIC ANALYSIS
pure_specimes<-appendix1$Specimen.Number[appendix1$NGSAdmixture.category =="pure" & appendix1$Inferred.hybrid.generation== "Pure"]
pure_specimes_db<- db[db$Project_ID %in% pure_specimes,]
missingness<-read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/WCA470/WCA470.imiss", header = T)
names(missingness)[1]<- "Sequence_ID"
pure_specimes_db <- merge(pure_specimes_db, missingness, by="Sequence_ID")

#ADD OUTGROUPS
outgroup <- data.frame(Sequence_ID=c("fuen_22001_1","fuen_22003_1",
              "sego_1_2","sego_2_1","sego_3_1","sego_4_1","sego_5_1",
              "rhum_157_1","gori_159_1",
              "rhum_158_1","rhum_160_1","rhum_161_1","rhum_165_1","rhum_168_1"),
              g1= c(rep("boliviensis",2),
                 rep("trichosperma",5),
                 rep("mauritiana",2),
                 rep("tinctoria",5)))

popmap_phy <- rbind(pure_specimes_db[,c("Sequence_ID","g1")], outgroup); names(popmap_phy)[2] <- "species"
popmap_phy$index<-paste0("W", stringr::str_pad(seq_along(popmap_phy$Sequence_ID),3,pad = "0"))
popmap_phy<-merge(popmap_phy, group_species, by="species")
#subset even more for phylogeny (might be hard to build phylogeny with 300+ tips)
species<-unique(popmap_phy$species)

subset_specimens<- c()
for(i in seq_along(species)){
     if(!species[i] %in% outgroup$g1){
          tmp<- popmap_phy[popmap_phy$species %in% species[i],]
          tmp<-pure_specimes_db[pure_specimes_db$Sequence_ID %in% tmp$Sequence_ID,]
          subset_specimens<- c(subset_specimens,
          tmp$Sequence_ID[order(tmp$F_MISS,decreasing = F)][1:12])
     }
}
subset_specimens <- c(subset_specimens,outgroup$Sequence_ID)

subset_popmap_phy<- popmap_phy[popmap_phy$Sequence_ID %in% subset_specimens,]

#a guide file for coloring naming etc:
write.table(popmap_phy, file = paste0(fpath,prefix,"_sample_index.txt"), 
quote = F, row.names = F, col.names=T, sep = "\t")
popmap_phy



#for species tree 12X RAXML
write.table(subset_popmap_phy[,c("Sequence_ID", "index")], file = paste0(fpath,prefix,"_indiv_12X_popmap.txt"), 
quote = F, row.names = F, col.names=F, sep = "\t")
#for specimen tree 12X RAXML
write.table(subset_popmap_phy[,c("Sequence_ID", "abbreviation")], file = paste0(fpath,prefix,"_species_tree_12X_popmap.txt"), 
quote = F, row.names = F, col.names=F, sep = "\t")

#for species tree 12X RAXML
write.table(popmap_phy[,c("Sequence_ID", "index")], file = paste0(fpath,prefix,"_indiv_ALL_popmap.txt"), 
quote = F, row.names = F, col.names=F, sep = "\t")

#BSUB command to create new assembly(PHYLIP) for specimen tree
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=16GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M phylo_v6_indiv_12X_popmap.txt -O indiv_12X/ -R 0.40 --min-maf 0.01 --vcf -t8"
#BSUB command to create new assembly(PHYLYP) for species tree use --phylip-var-all for phylip and --vcf for vcf
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=16GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M phylo_v6_species_tree_12X_popmap.txt -O species_tree_12X/ -R 0.40 --min-maf 0.01 --vcf -t8"
#BSUB command to create new assembly (VCF) for Dsuite svdQuartets ETC 
bsub -G compute-christine.e.edwards -q general -R "rusage[mem=16GB]" \
     -a "docker(gcc:12.2.0)" /bin/bash -c \
     "/storage1/fs1/christine.e.edwards/Active/aguirre/stacks/stacks-2.68/populations -P /storage1/fs1/christine.e.edwards/Active/weinmannia/stacks/ustacks_all -M phylo_v6_indiv_ALL_popmap.txt -O indiv_ALL/ -R 0.40 --min-maf 0.01 --vcf -t8"

